"""Dominio para la convección de Rayleigh-Bénard-Darcy, con refinamiento estático que depende de Ra.

Rectángulo de largo 2H y alto H, con z hacia arriba:
    abajo  (z = 0): w = 0, T = T_h   ->  etiqueta 1
    arriba (z = H): w = 0, T = T_c   ->  etiqueta 2
    izquierda y derecha: u = 0, dT/dx = 0  ->  etiquetas 3 y 4

El refinamiento es estático: los tamaños se fijan antes de resolver y no cambian con la solución
(no es una malla adaptativa). Hay tres zonas:
    h    en las capas límite térmicas de arriba y abajo, de espesor delta ~ 1/Ra
    h'   = alpha h, una zona de transición
    h''  en el interior, donde están las megaplumas

Primero lo manual: `malla(cortes, tamanos)` construye la malla con las alturas y los tamaños que se
le den, sin saber nada de Ra. `sugerencia(Ra)` propone esas alturas y tamaños desde las escalas de
la literatura, y `crear_dominio(Ra, ...)` junta las dos: lo que se dé a mano se respeta y lo que
falte se toma de la sugerencia.

Uso (requiere dolfinx 0.10 o posterior):
    from dominio import crear_dominio, malla, sugerencia
    msh, bordes, tam = malla(cortes=(0.05, 0.15, 0.30), tamanos={"h": 0.005, "h1": 0.01, "h2": 0.05})
    msh, bordes, tam = crear_dominio(300, cortes=(0.05, 0.15, 0.30))   # tamaños sugeridos para Ra
"""
import gmsh
import numpy as np
from dolfinx.io import gmsh as gmshio
from mpi4py import MPI

ABAJO, ARRIBA, IZQUIERDA, DERECHA, FLUIDO = 1, 2, 3, 4, 5

# Escalas de la convección de Darcy en 2D (Hewitt, Neufeld y Lister 2012, PRL 108, 224503):
# Nu ~ 0.0069 Ra + 2.75 y número de onda dominante de las megaplumas k ~ 0.48 Ra^0.4. El enunciado
# pide Ra entre unos 50 y 1300; la convección parte en Ra = 4 pi^2 ~ 40.
NU_PENDIENTE, NU_CONSTANTE = 0.0069, 2.75
K_PLUMAS, EXP_PLUMAS = 0.48, 0.4


def sugerencia(Ra, H=1.0, n_capa=8, alpha=2.0, m_pluma=10, ancho_transicion=2.0):
    """Alturas y tamaños sugeridos para un Ra. Devuelve un dict con delta, h, h1 (h'), h2 (h'') y
    cortes (z1, z2, z3), todo en las unidades de H. Es solo una propuesta: las escalas vienen de
    simulaciones con Ra > 1300, así que en el rango del laboratorio conviene mirarla y corregirla.

    delta: espesor de cada capa límite. El calor que cruza la capa es Nu = H/(2 delta) en unidades
        de conducción, y Nu ~ 0.0069 Ra + 2.75, así que delta = H/(2 Nu); a Ra alto, ~ 72 H/Ra. Cerca
        del umbral la capa ocupa casi todo el dominio, así que se limita a H/4.
    h: n_capa celdas a lo ancho de cada capa límite.
    h1 = alpha h: la transición, para que el tamaño no salte de golpe.
    h2: el interior resuelve el ancho de una megapluma, medio periodo 2 pi/(2k), con m_pluma
        celdas. Se fuerza h1 <= h2 <= H/10.
    """
    delta = min(H / (2.0 * (NU_PENDIENTE * Ra + NU_CONSTANTE)), H / 4.0)
    h = delta / n_capa
    h1 = alpha * h
    k = K_PLUMAS * Ra**EXP_PLUMAS / H
    h2 = min(max(np.pi / k / m_pluma, h1), H / 10.0)
    z1 = delta
    z2 = delta + ancho_transicion * delta
    z3 = min(z2 + 0.15 * H, 0.5 * H)
    return {"delta": delta, "h": h, "h1": h1, "h2": h2, "cortes": (z1, z2, z3)}


def malla(cortes, tamanos, H=1.0, archivo=None, comm=MPI.COMM_WORLD):
    """Malla del rectángulo [0, 2H] x [0, H] con las alturas y los tamaños dados a mano.

    cortes: (z1, z2, z3), distancias a cada pared (arriba y abajo por igual) donde cambia el tamaño:
        de 0 a z1 el tamaño es h; de z1 a z2 crece hasta h'; de z2 a z3 crece hasta h''; y más allá
        queda en h''. Hace falta 0 < z1 < z2 <= z3 <= H/2.
    tamanos: dict con "h", "h1" (h') y "h2" (h''), con h <= h' <= h''.

    Devuelve (msh, bordes, tam): la malla de DOLFINx, las etiquetas de los bordes (ABAJO, ARRIBA,
    IZQUIERDA, DERECHA) y un dict con los tamaños y cortes usados. Si se da `archivo`, guarda también
    el .msh de gmsh.
    """
    tam = {"h": tamanos["h"], "h1": tamanos["h1"], "h2": tamanos["h2"], "cortes": tuple(cortes)}
    z1, z2, z3 = tam["cortes"]
    if not 0.0 < z1 < z2 <= z3 <= 0.5 * H:
        raise ValueError(f"cortes = {tam['cortes']}: hace falta 0 < z1 < z2 <= z3 <= H/2")
    if not tam["h"] <= tam["h1"] <= tam["h2"]:
        raise ValueError("hace falta h <= h' <= h''")

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("darcy")
    rect = gmsh.model.occ.addRectangle(0.0, 0.0, 0.0, 2.0 * H, H)
    gmsh.model.occ.synchronize()

    # Bordes por posicion: abajo, arriba, izquierda, derecha.
    bordes_id = {}
    for _, c in gmsh.model.getBoundary([(2, rect)], oriented=False):
        x, z, _ = gmsh.model.occ.getCenterOfMass(1, c)
        if np.isclose(z, 0.0):
            bordes_id[ABAJO] = c
        elif np.isclose(z, H):
            bordes_id[ARRIBA] = c
        elif np.isclose(x, 0.0):
            bordes_id[IZQUIERDA] = c
        else:
            bordes_id[DERECHA] = c
    for etiqueta, c in bordes_id.items():
        gmsh.model.addPhysicalGroup(1, [c], etiqueta)
    gmsh.model.addPhysicalGroup(2, [rect], FLUIDO)

    # Tamaño según la distancia a las paredes calientes y frías.
    dist = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(dist, "CurvesList", [bordes_id[ABAJO], bordes_id[ARRIBA]])
    gmsh.model.mesh.field.setNumber(dist, "Sampling", 400)
    # capa limite: h hasta z1, y crece hasta h' en z2
    capa = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(capa, "InField", dist)
    gmsh.model.mesh.field.setNumber(capa, "SizeMin", tam["h"])
    gmsh.model.mesh.field.setNumber(capa, "SizeMax", tam["h1"])
    gmsh.model.mesh.field.setNumber(capa, "DistMin", z1)
    gmsh.model.mesh.field.setNumber(capa, "DistMax", z2)
    # fuera de su zona este campo no impone nada; si no, dejaria h' en todo el interior
    gmsh.model.mesh.field.setNumber(capa, "StopAtDistMax", 1)
    # interior: h' en z2, y crece hasta h'' en z3
    interior = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(interior, "InField", dist)
    gmsh.model.mesh.field.setNumber(interior, "SizeMin", tam["h1"])
    gmsh.model.mesh.field.setNumber(interior, "SizeMax", tam["h2"])
    gmsh.model.mesh.field.setNumber(interior, "DistMin", z2)
    gmsh.model.mesh.field.setNumber(interior, "DistMax", z3)
    total = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(total, "FieldsList", [capa, interior])
    gmsh.model.mesh.field.setAsBackgroundMesh(total)
    for opcion in ("MeshSizeExtendFromBoundary", "MeshSizeFromPoints", "MeshSizeFromCurvature"):
        gmsh.option.setNumber(f"Mesh.{opcion}", 0)

    gmsh.model.mesh.generate(2)
    if archivo is not None:
        gmsh.write(str(archivo))
    datos = gmshio.model_to_mesh(gmsh.model, comm, 0, gdim=2)
    gmsh.finalize()
    return datos.mesh, datos.facet_tags, tam


def crear_dominio(Ra, cortes=None, tamanos=None, H=1.0, archivo=None, comm=MPI.COMM_WORLD,
                  **opciones):
    """Malla para un Ra dado. Lo que se dé a mano (cortes, o algunas llaves de tamanos) se respeta;
    lo que falte sale de sugerencia(Ra, H, **opciones). El dict devuelto lleva además "Ra",
    "sugerencia" y "a_mano" (qué se fijó a mano), para dejar registro de dónde salió cada número."""
    sug = sugerencia(Ra, H, **opciones)
    tam_usados = {k: sug[k] for k in ("h", "h1", "h2")}
    a_mano = []
    if tamanos:
        tam_usados.update(tamanos)
        a_mano += sorted(tamanos)
    if cortes is None:
        cortes = sug["cortes"]
    else:
        a_mano.append("cortes")
    msh, bordes, tam = malla(cortes, tam_usados, H, archivo, comm)
    tam.update(Ra=Ra, delta=sug["delta"], sugerencia=sug, a_mano=a_mano)
    return msh, bordes, tam


def dibujar(casos, archivo=None):
    """Figura del refinamiento: una fila por Ra con la malla, un acercamiento a la pared de abajo y
    el tamano de los triangulos segun la altura z."""
    from pathlib import Path

    import matplotlib.pyplot as plt
    from dolfinx.mesh import compute_midpoints

    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
    colores = plt.colormaps["inferno"](np.linspace(0.15, 0.75, 3))   # h, h', h''
    fig, ejes = plt.subplots(len(casos), 3, figsize=(13, 3.2 * len(casos)),
                             gridspec_kw={"width_ratios": [2.2, 1, 1.3]}, constrained_layout=True)
    for fila, (titulo, msh, tam) in zip(np.atleast_2d(ejes), casos):
        x = msh.geometry.x
        tri = msh.geometry.dofmaps[0]
        n = msh.topology.index_map(2).size_local
        celdas = np.arange(n, dtype=np.int32)
        z_celda = compute_midpoints(msh, 2, celdas)[:, 1]
        h_celda = msh.h(2, celdas)
        cortes = tam["cortes"]
        nombres_cortes = ("$z_1$", "$z_2$", "$z_3$")

        # malla completa, con los tres cortes medidos desde cada pared
        m, a, p = fila
        m.triplot(x[:, 0], x[:, 1], tri, lw=0.15, color="0.2")
        for z, color in zip(cortes, colores):
            for altura in (z, 1.0 - z):
                m.axhline(altura, color=color, ls="--", lw=1.5)
        m.set(aspect="equal", xlim=(0, 2), ylim=(0, 1), xlabel="$x/H$", ylabel="$z/H$",
              title=f"{titulo}: {n} triángulos")

        # acercamiento a la esquina de abajo
        a.triplot(x[:, 0], x[:, 1], tri, lw=0.3, color="0.2")
        for z, nombre, color in zip(cortes, nombres_cortes, colores):
            a.axhline(z, color=color, ls="--", lw=1.5, label=f"{nombre} = {z:.3f}")
        lado = min(1.2 * cortes[1], 0.5)
        a.set(aspect="equal", xlim=(0, lado), ylim=(0, lado), xlabel="$x/H$",
              title="acercamiento, pared caliente")
        a.legend(loc="upper right", frameon=False, fontsize=9)

        # tamano de los triangulos segun z
        p.scatter(h_celda, z_celda, s=1, color="0.6", alpha=0.3, rasterized=True)
        for valor, nombre, color in zip((tam["h"], tam["h1"], tam["h2"]),
                                        ("$h$", "$h'$", "$h''$"), colores):
            p.axvline(valor, color=color, lw=2, label=f"{nombre} = {valor:.4f}")
        for z, color in zip(cortes, colores):
            for altura in (z, 1.0 - z):
                p.axhline(altura, color=color, ls="--", lw=1)
        p.set(xscale="log", ylim=(0, 1), xlabel="tamaño del triángulo (arista mayor)",
              ylabel="$z/H$", title="tamaño según la altura")
        p.xaxis.set_minor_formatter(plt.NullFormatter())
        p.legend(loc="center right", frameon=False, fontsize=9)
    if archivo is not None:
        Path(archivo).parent.mkdir(exist_ok=True)
        fig.savefig(archivo, dpi=150)
    plt.show()


if __name__ == "__main__":
    casos = []
    for Ra in (50, 300, 1300):
        msh, bordes, tam = crear_dominio(Ra)              # todo desde la sugerencia
        casos.append((f"Ra = {Ra:g}", msh, tam))
    # los tamanos sugeridos para Ra = 1300, pero con los cortes elegidos a mano
    msh, bordes, tam = crear_dominio(1300, cortes=(0.10, 0.20, 0.35))
    casos.append(("Ra = 1300, cortes a mano", msh, tam))
    # todo a mano, sin Ra
    msh, bordes, tam = malla(cortes=(0.05, 0.15, 0.30), tamanos={"h": 0.005, "h1": 0.01, "h2": 0.05})
    casos.append(("todo a mano", msh, tam))
    for titulo, msh, tam in casos:
        z1, z2, z3 = tam["cortes"]
        print(f"{titulo}: h = {tam['h']:.5f}, h' = {tam['h1']:.5f}, h'' = {tam['h2']:.4f}; "
              f"cortes {z1:.3f}, {z2:.3f}, {z3:.3f}; {msh.topology.index_map(2).size_global} triangulos")
    dibujar(casos, archivo="figuras/dominio_refinamiento.png")
