"""Lab 04: el modelo, o sea los Pasos 2 a 5 del notebook en forma importable.

Existe para que el script de la corrida (que se lanza con mpirun y por lo tanto
no puede ser un notebook) use EXACTAMENTE el mismo codigo ya verificado, sin
copiarlo.
"""

import numpy as np

from mpi4py import MPI

import gmsh
from dolfinx import fem
from dolfinx.io import gmsh as dgmsh

# OJO: en dolfinx 0.11 el modulo es dolfinx.io.gmsh, no dolfinx.io.gmshio.

# ==================== Paso 2: G, theta, u
PERFIL = "NACA 0012"
ESPESOR = 0.12
CUERDA = 1.0
ALFA = 12.0
ALTURA = 0.6
X_REF = 0.0
N_CONTORNO = 200

RHO = 1.0
U_ENT = 1.0

X_ENT, X_SAL = -5.0, 20.0
H_CANAL = 8.0

# ==================== Paso 3: Re y nu
RE = 500.0
NU = 1.0 / RE

# ==================== Paso 4: resolucion
LC_ALA = 0.010
LC_ESTELA = 0.040
LC_LEJOS = 0.50
CAJA_ESTELA = (-1.0, 12.0, ALTURA - 1.5, ALTURA + 1.5)

U_MAX = 1.5          # cota para el CFL; medido |u|max = 1.46, o sea la cota sirve

# CFL = 0.2 y no 0.5, y esto se MIDIO, no se supuso. Barrido en la malla gruesa
# a 400 pasos, con y sin reimponer los bordes en la proyeccion:
#
#     CFL 0.50: explota en el paso 260, con bordes y sin bordes
#     CFL 0.20: estable, |u|max -> 1.456
#     CFL 0.10: estable, |u|max -> 1.445
#     CFL 0.05: estable, |u|max -> 1.456
#
# Reimponer los bordes en el paso 3 no cambio nada, asi que la deriva del no
# deslizamiento de Chorin (medida en 0.31) NO era la causa. El limite es del
# CFL, y con conveccion explicita y matriz de masa consistente en P2 es mas
# estricto que el CFL = 1 ingenuo.
CFL = 0.2


# OJO con los argumentos por omision. En Python, "def f(a=ALFA)" fija el valor
# de ALFA en el momento en que se DEFINE la funcion, no cuando se la llama. Por
# eso todos los parametros de abajo van con None y se resuelven adentro: asi
# cambiar mod.ALFA desde otro script SI cambia la geometria. Con la version
# anterior, pedir --alfa 20 construia igual el perfil a 12 grados, y las
# corridas "a 20 grados" del 10-sep fueron en realidad a 12.


def naca4_simetrico(espesor=None, n=None, te_cerrado=True):
    """Contorno cerrado de un NACA 00XX de cuerda 1, empezando en el borde de fuga."""
    espesor = ESPESOR if espesor is None else espesor
    n = N_CONTORNO if n is None else n
    a4 = 0.1036 if te_cerrado else 0.1015
    theta = np.linspace(0.0, np.pi, n + 1)
    xs = (1.0 - np.cos(theta)) / 2.0
    yt = 5.0 * espesor * (0.2969 * np.sqrt(xs) - 0.1260 * xs - 0.3516 * xs**2
                          + 0.2843 * xs**3 - a4 * xs**4)
    x = np.concatenate([xs[::-1], xs[1:-1]])
    y = np.concatenate([yt[::-1], -yt[1:-1]])
    return x, y


def colocar(x, y, cuerda=None, alfa_grados=None, x_ref=None, altura=None,
            x_pivote=0.25):
    """Escala, rota en -alfa (nariz arriba) e instala el perfil a la altura dada."""
    cuerda = CUERDA if cuerda is None else cuerda
    alfa_grados = ALFA if alfa_grados is None else alfa_grados
    x_ref = X_REF if x_ref is None else x_ref
    altura = ALTURA if altura is None else altura
    a = np.radians(alfa_grados)
    xc, yc = x * cuerda, y * cuerda
    px = x_pivote * cuerda
    dx, dy = xc - px, yc
    xr = dx * np.cos(a) + dy * np.sin(a)
    yr = -dx * np.sin(a) + dy * np.cos(a)
    return xr + x_ref, yr + altura


def construir_malla(lc_ala=None, lc_estela=None, lc_lejos=None, n=None,
                    alfa=None, altura=None, comm=MPI.COMM_WORLD):
    """El canal con el perfil como agujero. Devuelve el MeshData de dolfinx.

    gmsh corre solo en el rango 0 y model_to_mesh reparte la malla.
    """
    lc_ala = LC_ALA if lc_ala is None else lc_ala
    lc_estela = LC_ESTELA if lc_estela is None else lc_estela
    lc_lejos = LC_LEJOS if lc_lejos is None else lc_lejos
    n = N_CONTORNO if n is None else n          # se usa mas abajo para ubicar el borde de ataque
    xc, yc = colocar(*naca4_simetrico(n=n), alfa_grados=alfa, altura=altura)

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("naca")
    geo = gmsh.model.geo

    pts = [geo.addPoint(float(a), float(b), 0.0) for a, b in zip(xc, yc)]

    # Dos splines, extrados e intrados, para conservar la punta del borde de
    # fuga. Splines y no segmentos rectos para que el espaciamiento coseno no
    # fuerce celdas de 6e-4 c junto al borde de ataque.
    i_le = n
    c_ext = geo.addSpline([pts[i] for i in range(0, i_le + 1)])
    c_int = geo.addSpline([pts[i] for i in [i_le] + list(range(i_le + 1, len(xc))) + [0]])
    curvas_ala = [c_ext, c_int]
    loop_ala = geo.addCurveLoop(curvas_ala)

    yb, yt = -H_CANAL / 2, H_CANAL / 2
    q = [geo.addPoint(X_ENT, yb, 0.0), geo.addPoint(X_SAL, yb, 0.0),
         geo.addPoint(X_SAL, yt, 0.0), geo.addPoint(X_ENT, yt, 0.0)]
    l_inf, l_sal = geo.addLine(q[0], q[1]), geo.addLine(q[1], q[2])
    l_sup, l_ent = geo.addLine(q[2], q[3]), geo.addLine(q[3], q[0])
    loop_dom = geo.addCurveLoop([l_inf, l_sal, l_sup, l_ent])

    superficie = geo.addPlaneSurface([loop_dom, loop_ala])
    geo.synchronize()

    gmsh.model.addPhysicalGroup(2, [superficie], name="fluido")
    gmsh.model.addPhysicalGroup(1, [l_ent], name="entrada")
    gmsh.model.addPhysicalGroup(1, [l_sal], name="salida")
    gmsh.model.addPhysicalGroup(1, [l_inf, l_sup], name="pared")
    gmsh.model.addPhysicalGroup(1, curvas_ala, name="ala")

    for op in ("MeshSizeFromPoints", "MeshSizeFromCurvature",
               "MeshSizeExtendFromBoundary"):
        gmsh.option.setNumber(f"Mesh.{op}", 0)

    f_dist = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(f_dist, "CurvesList", curvas_ala)
    gmsh.model.mesh.field.setNumber(f_dist, "Sampling", 400)

    f_umb = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(f_umb, "InField", f_dist)
    gmsh.model.mesh.field.setNumber(f_umb, "SizeMin", lc_ala)
    gmsh.model.mesh.field.setNumber(f_umb, "SizeMax", lc_lejos)
    gmsh.model.mesh.field.setNumber(f_umb, "DistMin", 0.06)
    gmsh.model.mesh.field.setNumber(f_umb, "DistMax", 2.5)

    f_caja = gmsh.model.mesh.field.add("Box")
    gmsh.model.mesh.field.setNumber(f_caja, "VIn", lc_estela)
    gmsh.model.mesh.field.setNumber(f_caja, "VOut", lc_lejos)
    for nom, val in zip(("XMin", "XMax", "YMin", "YMax"), CAJA_ESTELA):
        gmsh.model.mesh.field.setNumber(f_caja, nom, val)
    gmsh.model.mesh.field.setNumber(f_caja, "Thickness", 1.0)

    f_min = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(f_min, "FieldsList", [f_umb, f_caja])
    gmsh.model.mesh.field.setAsBackgroundMesh(f_min)

    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.optimize("Netgen")

    md = dgmsh.model_to_mesh(gmsh.model, comm, 0, gdim=2)
    gmsh.finalize()
    return md


def medir_geometria(malla, tags, grupos, comm=MPI.COMM_WORLD):
    """Angulo y cuarto de cuerda REALES del ala, medidos en la malla.

    No usa colocar(): mira los nodos que la malla tiene sobre el borde
    etiquetado "ala". Es un chequeo independiente de como se construyo la
    geometria, que es justo lo que falto para detectar el error del --alfa.

    La cuerda se toma como el par de nodos mas alejados entre si (el diametro
    del contorno), que en un perfil delgado es borde de ataque a borde de fuga.
    El borde de ataque es el de menor x de ese par.
    """
    from dolfinx.mesh import entities_to_geometry

    fdim = malla.topology.dim - 1
    malla.topology.create_connectivity(fdim, malla.topology.dim)
    facetas = tags.find(grupos["ala"].tag)
    geo = entities_to_geometry(malla, fdim, facetas)
    xy_loc = malla.geometry.x[np.unique(np.asarray(geo).ravel()), :2]
    xy = np.vstack(comm.allgather(xy_loc))

    d2 = ((xy[:, None, :] - xy[None, :, :]) ** 2).sum(axis=2)
    i, j = np.unravel_index(np.argmax(d2), d2.shape)
    le, te = (xy[i], xy[j]) if xy[i, 0] < xy[j, 0] else (xy[j], xy[i])

    alfa = -np.degrees(np.arctan2(te[1] - le[1], te[0] - le[0]))
    cuarto = le + 0.25 * (te - le)
    return float(alfa), cuarto, float(np.hypot(*(te - le)))


def espacios(malla, grado_u=2, grado_p=1):
    """Taylor-Hood por omision: velocidad P2, presion P1."""
    V = fem.functionspace(malla, ("Lagrange", grado_u, (malla.geometry.dim,)))
    Q = fem.functionspace(malla, ("Lagrange", grado_p))
    return V, Q


def condiciones(malla, tags, grupos, V, Q):
    """Paso 5. Devuelve (bcs_u, bcs_p, dofs_ala).

    Paredes con u = (U,0) y no con no deslizamiento: asi no generan capas limite
    parasitas y las esquinas con la entrada quedan consistentes.

    La presion se fija SOLO en la salida. Sin eso el Poisson es singular.
    """
    fdim = malla.topology.dim - 1

    def facetas(nombre):
        return tags.find(grupos[nombre].tag)

    u_inf = fem.Constant(malla, np.array([U_ENT, 0.0]))
    u_nulo = fem.Constant(malla, np.array([0.0, 0.0]))

    dofs_ent = fem.locate_dofs_topological(V, fdim, facetas("entrada"))
    dofs_par = fem.locate_dofs_topological(V, fdim, facetas("pared"))
    dofs_ala = fem.locate_dofs_topological(V, fdim, facetas("ala"))
    dofs_sal = fem.locate_dofs_topological(Q, fdim, facetas("salida"))

    bcs_u = [fem.dirichletbc(u_inf, dofs_ent, V),
             fem.dirichletbc(u_inf, dofs_par, V),
             fem.dirichletbc(u_nulo, dofs_ala, V)]
    bcs_p = [fem.dirichletbc(fem.Constant(malla, 0.0), dofs_sal, Q)]
    return bcs_u, bcs_p, dofs_ala


def inicial(V, Q):
    """u = (U,0) uniforme, que es divergencia libre, y p = 0."""
    u_n = fem.Function(V, name="u")
    u_n.interpolate(lambda x: np.vstack([np.full(x.shape[1], U_ENT),
                                         np.zeros(x.shape[1])]))
    p_n = fem.Function(Q, name="p")
    return u_n, p_n
