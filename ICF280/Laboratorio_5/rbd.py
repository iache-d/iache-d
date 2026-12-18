"""Convección de Rayleigh-Bénard-Darcy alrededor del estado base, con elementos P1 continuos.

Estado base: v = 0, theta_s(z) = 1 - z. Perturbación: v = (u, w), theta = theta_s + Theta.
Ecuaciones (adimensionales, con u_c = K alpha_c g DeltaT / mu y tiempo H/u_c):
    v = -grad p + Theta z,      div v = 0
    dTheta/dt - w + v . grad Theta = (1/Ra) lap Theta
Bordes: arriba y abajo w = 0 y Theta = 0; costados u = 0 y dTheta/dx = 0.

Presión: de div v = 0 sale int grad p . grad q = int Theta dq/dz para toda q. La forma débil impone
sola v . n = 0 en las cuatro paredes (es la condición natural). p queda definida salvo una
constante, que se quita con el espacio nulo.
Temperatura: Euler implícito en la difusión y en el transporte de Theta, con la velocidad del paso
anterior, y SUPG para que P1 no oscile cuando domina el transporte (Ra alto).

Diagnósticos (en analizar):
    Nu volumétrico = 1 + Ra <w Theta>, promedio en el dominio
    Nu de pared = -d(theta promedio)/dz en la pared, abajo y arriba
    delta_Nu = 1/(2 Nu): el salto de 1/2 entre pared e interior ocurre a través de la capa
    delta_tan: donde la tangente del perfil en la pared corta el valor de theta en z = 1/2
    z95: altura donde el perfil ya recorrió el 95 % del salto entre la pared y z = 1/2

Uso (en esta carpeta; requiere dolfinx 0.10 o posterior):  python rbd.py
"""
import time

import numpy as np
import ufl
from dolfinx import default_scalar_type, fem
from dolfinx.fem import petsc as fpetsc
from mpi4py import MPI
from petsc4py import PETSc

from dominio import ABAJO, ARRIBA, crear_dominio

LARGO = 2.0   # largo del dominio, en unidades de H


def tasa_lineal(Ra, k=np.pi):
    """Tasa de crecimiento del modo sin(pi z) cos(k x) linealizado: k^2/(k^2+pi^2) - (k^2+pi^2)/Ra."""
    return k**2 / (k**2 + np.pi**2) - (k**2 + np.pi**2) / Ra


def ruido_inicial(amplitud, semilla, n_modos=24):
    """Solo ruido: n_modos cos(n pi x/2) con amplitudes al azar y la misma energía total, sin
    preferir ninguno. El sistema elige solo cuántas plumas forma. También es suave y no depende
    de la malla."""
    a = np.random.default_rng(semilla).standard_normal(n_modos) / np.sqrt(n_modos)

    def f(X):
        return amplitud * np.sin(np.pi * X[1]) * sum(
            a[n - 1] * np.cos(n * np.pi * X[0] / 2) for n in range(1, n_modos + 1))
    return f


def condicion_inicial(amplitud, semilla, n_modos=6):
    """Modo k = pi más un 10 % de modos cos(n pi x/2) con amplitudes al azar. Es una función suave
    fijada por la semilla, así que es la misma en cualquier malla. (Antes el ruido era por nodo y
    cambiaba con la malla, y eso hacía incomparables dos corridas del estudio de malla.)"""
    a = np.random.default_rng(semilla).standard_normal(n_modos) / np.sqrt(n_modos)

    def f(X):
        ruido = sum(a[n - 1] * np.cos(n * np.pi * X[0] / 2) for n in range(1, n_modos + 1))
        return amplitud * np.sin(np.pi * X[1]) * (np.cos(np.pi * X[0]) + 0.1 * ruido)
    return f


def interpolar_desde(destino, origen):
    """Pasa el campo `origen` (de otra malla) a `destino`. Sirve para la continuación en Ra: cada Ra
    tiene su propia malla y parte del estado final del anterior."""
    msh = destino.function_space.mesh
    celdas = np.arange(msh.topology.index_map(2).size_local, dtype=np.int32)
    datos = fem.create_interpolation_data(destino.function_space, origen.function_space, celdas,
                                          padding=1e-10)
    destino.interpolate_nonmatching(origen, celdas, datos)
    destino.x.scatter_forward()


def simular(Ra, t_final=60.0, cfl=0.5, dt_max=0.1, amplitud=1e-3, supg=True, cortes=None,
            tamanos=None, semilla=0, cada=5, parar_estacionario=False, tol_estacionario=1e-5,
            ventana=5.0, t_promedio=None, cada_foto=None, al_fotografiar=None, inicial="modo",
            ruido_extra=0.0):
    """Integra la perturbación desde un modo pequeño. cortes y tamanos van a crear_dominio (lo que
    no se dé sale de la sugerencia para Ra).

    dt = cfl * min(h_celda / |v_celda|), con tope dt_max: el número de Courant se mide celda por
    celda.
    parar_estacionario: corta cuando ||Theta|| y Nu cambian menos que tol_estacionario (relativo)
        durante la última `ventana` de tiempo.
    t_promedio: si se da, promedia Theta en el tiempo desde ahí (para flujos que oscilan).
    cada_foto, al_fotografiar: si se dan, llama al_fotografiar(t, Theta, p) cada cada_foto
        unidades de tiempo (para guardar campos y armar animaciones).

    Devuelve un dict con la malla, los campos, la serie (filas t, ||Theta||, Nu) y el costo.
    """
    reloj, reloj_cpu = time.perf_counter(), time.process_time()
    msh, bordes, tam = crear_dominio(Ra, cortes=cortes, tamanos=tamanos)
    V = fem.functionspace(msh, ("Lagrange", 1))
    zhat = ufl.as_vector((0.0, 1.0))
    eps = 1.0 / Ra

    Th = fem.Function(V, name="Theta")
    Th_n = fem.Function(V)
    p = fem.Function(V, name="p")
    # inicial = "modo": el modo k = pi más 10 % de ruido; "ruido": solo ruido en muchos modos;
    # o un Theta de una corrida anterior (continuación en Ra), que se interpola a esta malla
    if isinstance(inicial, fem.Function):
        interpolar_desde(Th_n, inicial)
        if ruido_extra > 0:   # continuación con ruido: se suma ruido al estado heredado
            extra = fem.Function(V)
            extra.interpolate(ruido_inicial(ruido_extra, semilla))
            Th_n.x.array[:] += extra.x.array
    else:
        elegir = {"modo": condicion_inicial, "ruido": ruido_inicial}[inicial]
        Th_n.interpolate(elegir(amplitud, semilla))

    facetas = np.concatenate([bordes.find(ABAJO), bordes.find(ARRIBA)])
    bc = fem.dirichletbc(default_scalar_type(0.0), fem.locate_dofs_topological(V, 1, facetas), V)

    # ---- presion: matriz constante, se arma una vez; CG con multigrilla y espacio nulo
    pt, q = ufl.TrialFunction(V), ufl.TestFunction(V)
    A_p = fpetsc.assemble_matrix(fem.form(ufl.inner(ufl.grad(pt), ufl.grad(q)) * ufl.dx))
    A_p.assemble()
    nulo = PETSc.NullSpace().create(constant=True, comm=msh.comm)
    A_p.setNullSpace(nulo)
    L_p = fem.form(Th_n * q.dx(1) * ufl.dx)
    b_p = fpetsc.create_vector(V)
    ksp_p = PETSc.KSP().create(msh.comm)
    ksp_p.setOperators(A_p)
    ksp_p.setType("cg")
    ksp_p.getPC().setType("gamg")
    ksp_p.setTolerances(rtol=1e-10)

    def resolver_presion():
        with b_p.localForm() as loc:
            loc.set(0.0)
        fpetsc.assemble_vector(b_p, L_p)
        b_p.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        nulo.remove(b_p)
        ksp_p.solve(b_p, p.x.petsc_vec)
        p.x.scatter_forward()

    # ---- temperatura
    v = -ufl.grad(p) + Th_n * zhat
    w = v[1]
    dt_c = fem.Constant(msh, default_scalar_type(dt_max))
    T, phi = ufl.TrialFunction(V), ufl.TestFunction(V)
    F = ((T - Th_n) / dt_c * phi + ufl.dot(v, ufl.grad(T)) * phi - w * phi
         + eps * ufl.dot(ufl.grad(T), ufl.grad(phi))) * ufl.dx
    if supg:
        h = ufl.CellDiameter(msh)
        rapidez = ufl.sqrt(ufl.dot(v, v) + 1e-14)
        tau = ((2.0 / dt_c)**2 + (2.0 * rapidez / h)**2 + 9.0 * (4.0 * eps / h**2)**2)**-0.5
        residuo = (T - Th_n) / dt_c + ufl.dot(v, ufl.grad(T)) - w   # el laplaciano de P1 es 0 en cada celda
        F += tau * ufl.dot(v, ufl.grad(phi)) * residuo * ufl.dx
    a_T, L_T = fem.form(ufl.lhs(F)), fem.form(ufl.rhs(F))
    b_T = fpetsc.create_vector(V)
    ksp_T = PETSc.KSP().create(msh.comm)
    ksp_T.setType("preonly")
    ksp_T.getPC().setType("lu")

    # ---- diagnosticos durante la corrida: norma de Theta y Nu = 1 + Ra <w Theta>
    area = LARGO * 1.0
    norma = fem.form(Th_n**2 * ufl.dx)
    flujo = fem.form(w * Th_n * ufl.dx)

    def suma(forma):
        return msh.comm.allreduce(fem.assemble_scalar(forma), op=MPI.SUM)

    # ---- Courant celda por celda: velocidad constante por celda (DG0) y tamano de cada celda
    Vdg = fem.functionspace(msh, ("DG", 0, (2,)))
    vel = fem.Function(Vdg)
    expr_v = fem.Expression(v, Vdg.element.interpolation_points)
    n_loc = msh.topology.index_map(2).size_local
    h_celda = msh.h(2, np.arange(n_loc, dtype=np.int32))
    dofs_dg = Vdg.dofmap.list[:n_loc, 0]

    Th_prom = fem.Function(V, name="Theta_prom")
    peso = 0.0
    t, paso, serie, estacionario = 0.0, 0, [], False
    proxima_foto = 0.0
    while True:
        resolver_presion()
        if al_fotografiar is not None and t >= proxima_foto - 1e-12:
            al_fotografiar(t, Th_n, p)
            proxima_foto += cada_foto
        if paso % cada == 0 or t >= t_final - 1e-12:
            serie.append((t, np.sqrt(suma(norma)), 1.0 + Ra * suma(flujo) / area))
            if parar_estacionario and t > ventana + 1.0:
                s = np.array(serie)
                reciente = s[s[:, 0] >= t - ventana]
                cambio = max(np.ptp(reciente[:, 1]) / reciente[:, 1].mean(),
                             np.ptp(reciente[:, 2]) / reciente[:, 2].mean())
                if len(reciente) > 3 and cambio < tol_estacionario:
                    estacionario = True
                    break
        if t >= t_final - 1e-12:
            break
        vel.interpolate(expr_v)
        rapidez_celda = np.linalg.norm(vel.x.array.reshape(-1, 2)[dofs_dg], axis=1)
        dt_loc = (cfl * h_celda / np.maximum(rapidez_celda, 1e-12)).min()
        dt = min(dt_max, msh.comm.allreduce(dt_loc, op=MPI.MIN), t_final - t)
        dt_c.value = dt

        A_T = fpetsc.assemble_matrix(a_T, bcs=[bc])
        A_T.assemble()
        ksp_T.setOperators(A_T)
        with b_T.localForm() as loc:
            loc.set(0.0)
        fpetsc.assemble_vector(b_T, L_T)
        fpetsc.apply_lifting(b_T, [a_T], [[bc]])
        b_T.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        fpetsc.set_bc(b_T, [bc])
        ksp_T.solve(b_T, Th.x.petsc_vec)
        Th.x.scatter_forward()
        A_T.destroy()
        Th_n.x.array[:] = Th.x.array
        t += dt
        paso += 1
        if t_promedio is not None and t >= t_promedio:
            Th_prom.x.array[:] += dt * Th_n.x.array
            peso += dt

    if peso > 0:
        Th_prom.x.array[:] /= peso
    else:
        Th_prom.x.array[:] = Th_n.x.array
    triangulos = msh.topology.index_map(2).size_global
    return {"Ra": Ra, "msh": msh, "bordes": bordes, "tam": tam, "Theta": Th_n, "Theta_prom": Th_prom,
            "p": p, "serie": np.array(serie), "pasos": paso, "triangulos": triangulos,
            "trabajo": triangulos * paso, "tiempo": time.perf_counter() - reloj,
            "cpu": time.process_time() - reloj_cpu,
            "estacionario": estacionario, "t_promedio": t_promedio if peso > 0 else None}


def perfil(Th, nz=401, nx=801):
    """Perfil promedio horizontal de theta = 1 - z + Theta, en nz alturas de 0 a 1. Interpola en
    los triangulos de P1, lo que es exacto para un campo P1. Solo en serie."""
    import matplotlib.tri as mtri

    V = Th.function_space
    x = V.tabulate_dof_coordinates()
    tri = mtri.Triangulation(x[:, 0], x[:, 1], V.dofmap.list.reshape(-1, 3))
    interp = mtri.LinearTriInterpolator(tri, (1.0 - x[:, 1]) + Th.x.array[: len(x)])
    borde = 1e-9   # para no caer justo fuera del dominio por redondeo
    z = np.linspace(borde, 1.0 - borde, nz)
    xs = np.linspace(borde, LARGO - borde, nx)
    X, Z = np.meshgrid(xs, z)
    valores = interp(X, Z)
    if np.ma.is_masked(valores):
        raise RuntimeError("hay puntos de muestreo fuera de la malla")
    integrar = getattr(np, "trapezoid", None) or np.trapz
    return z, integrar(np.asarray(valores), xs, axis=1) / LARGO


def analizar(res):
    """Nusselt (volumétrico y de pared), perfil promedio y espesores de capa límite.

    Si la corrida promedió en el tiempo, Nu volumétrico es el promedio de la serie en esa ventana
    y `ruido` su desviación estándar; el perfil y el Nu de pared salen del campo promediado (son
    lineales en Theta, así que promediar el campo es lo mismo que promediarlos a ellos)."""
    serie, Th = res["serie"], res["Theta_prom"]
    if res["t_promedio"] is not None:
        ventana = serie[serie[:, 0] >= res["t_promedio"], 2]
        nu_vol, ruido = ventana.mean(), ventana.std()
    else:
        nu_vol, ruido = serie[-1, 2], 0.0

    msh, bordes = res["msh"], res["bordes"]
    ds = ufl.Measure("ds", domain=msh, subdomain_data=bordes)

    def pared(etiqueta):
        integral = msh.comm.allreduce(fem.assemble_scalar(fem.form(Th.dx(1) * ds(etiqueta))),
                                      op=MPI.SUM)
        return 1.0 - integral / LARGO          # -d(theta)/dz = 1 - dTheta/dz, promediado

    nu_abajo, nu_arriba = pared(ABAJO), pared(ARRIBA)
    z, tb = perfil(Th)
    t_medio = np.interp(0.5, z, tb)
    salto = 1.0 - t_medio
    lejos = np.nonzero((tb - t_medio) / salto < 0.05)[0]
    z95 = z[lejos[0]] if len(lejos) else np.nan
    return {"Nu": nu_vol, "ruido": ruido, "Nu_abajo": nu_abajo, "Nu_arriba": nu_arriba,
            "theta_medio": t_medio, "delta_Nu": 1.0 / (2.0 * nu_vol),
            "delta_tan": salto / nu_abajo, "z95": z95, "z": z, "perfil": tb}


def tasa_medida(serie, factor=30.0, t_min=1.0):
    """Pendiente de log||Theta|| mientras la perturbacion sigue chica (fase lineal)."""
    t, E, _ = serie.T
    lineal = (E < factor * E[0]) & (t > t_min)
    return np.polyfit(t[lineal], np.log(E[lineal]), 1)[0]


def dibujar(res, diag=None, archivo=None):
    """Campo final de theta, crecimiento de la perturbacion, Nusselt y perfil promedio."""
    from pathlib import Path

    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri

    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
    Ra, Th, serie = res["Ra"], res["Theta"], res["serie"]
    diag = diag or analizar(res)
    V = Th.function_space
    x = V.tabulate_dof_coordinates()
    tri = mtri.Triangulation(x[:, 0], x[:, 1], V.dofmap.list.reshape(-1, 3))
    theta = (1.0 - x[:, 1]) + Th.x.array[: len(x)]

    fig = plt.figure(figsize=(13, 9.5), constrained_layout=True)
    g = fig.add_gridspec(2, 3, height_ratios=[1.4, 1])
    a = fig.add_subplot(g[0, :])
    im = a.tripcolor(tri, theta, cmap="inferno", vmin=0, vmax=1, shading="gouraud")
    a.set(aspect="equal", xlabel="$x/H$", ylabel="$z/H$",
          title=rf"$\theta = \theta_s + \Theta$ en $t$ = {serie[-1, 0]:.0f}, Ra = {Ra:g}")
    fig.colorbar(im, ax=a, label=r"$\theta$", shrink=0.9)

    t, E, Nu = serie.T
    b = fig.add_subplot(g[1, 0])
    b.semilogy(t, E, color="#2B0B57", lw=2, label="simulación")
    sigma = tasa_lineal(Ra)
    b.semilogy(t, E[0] * np.exp(sigma * t), "--", color="#F98E09", lw=2,
               label=rf"teoría lineal, $\sigma$ = {sigma:.3f}")
    b.set(ylim=(0.5 * E[0], 3 * E.max()), xlabel="$t$ [en $H/u_c$]",
          ylabel=r"$\|\Theta\|_{L^2}$", title="crecimiento de la perturbación")
    b.legend(frameon=False)

    c = fig.add_subplot(g[1, 1])
    c.plot(t, Nu, color="#A82E5F", lw=2)
    c.set(xlabel="$t$ [en $H/u_c$]", ylabel="Nu", title=f"Nusselt: {diag['Nu']:.3f} al final")

    d = fig.add_subplot(g[1, 2])
    d.plot(diag["perfil"], diag["z"], color="#2B0B57", lw=2, label=r"$\bar\theta(z)$")
    d.plot(1.0 - diag["z"], diag["z"], ":", color="0.5", lw=1.5, label="conducción")
    for valor, nombre, estilo in ((diag["delta_Nu"], r"$\delta_{Nu}$", "--"),
                                  (diag["delta_tan"], r"$\delta_{tan}$", "-.")):
        d.axhline(valor, color="#F98E09", ls=estilo, lw=1.5, label=f"{nombre} = {valor:.3f}")
    d.set(xlabel=r"$\bar\theta$", ylabel="$z/H$", xlim=(0, 1), ylim=(0, 1),
          title="perfil promedio horizontal")
    d.legend(frameon=False, fontsize=9, loc="upper right")
    if archivo is not None:
        Path(archivo).parent.mkdir(exist_ok=True)
        fig.savefig(archivo, dpi=150)
    plt.show()


if __name__ == "__main__":
    Ra = 100
    res = simular(Ra, t_final=100.0, parar_estacionario=True)
    diag = analizar(res)
    print(f"Ra = {Ra}: {res['triangulos']} triangulos, {res['pasos']} pasos, {res['tiempo']:.1f} s, "
          f"estacionario en t = {res['serie'][-1, 0]:.1f}: {res['estacionario']}")
    print(f"Nu volumetrico {diag['Nu']:.4f}, de pared abajo {diag['Nu_abajo']:.4f}, "
          f"arriba {diag['Nu_arriba']:.4f}")
    print(f"delta_Nu {diag['delta_Nu']:.4f}, delta_tan {diag['delta_tan']:.4f}, z95 {diag['z95']:.4f}, "
          f"theta(z = 1/2) {diag['theta_medio']:.4f}")
    print(f"tasa de crecimiento: medida {tasa_medida(res['serie']):.4f}, "
          f"teoria lineal {tasa_lineal(Ra):.4f}")
    dibujar(res, diag, archivo="figuras/rbd_Ra100.png")
