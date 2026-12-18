"""PI 2: codigo comun a los notebooks de Modelo, Problema 1 y Problema 2.

Todo lo que define el problema vive aqui una sola vez: los parametros del problema y, ademas, la
malla, el esquema beta = 1, las sondas y el ajuste armonico. Los notebooks lo
importan, asi un mismo numero no puede quedar distinto en dos lugares.

Uso desde un notebook en Modelo/, Problema_1/ o Problema_2/ (el directorio de trabajo del notebook
es su carpeta, y este archivo esta en la carpeta de arriba):

    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path.cwd().parent))
    import pi2_calor as pc

Todo en SI: metros, segundos, kelvin. z es la profundidad, positiva hacia abajo, con z = 0 en la
superficie.
"""

import time
from pathlib import Path

import numpy as np
import ufl
from dolfinx import default_scalar_type, fem, geometry, mesh
from dolfinx.fem import petsc as fpetsc
from mpi4py import MPI
from petsc4py import PETSc

# ==================================================================== parametros del problema
RHO = 1500.0                     # kg/m^3, igual en el suelo y en la inclusion
C = 1600.0                       # J/(kg K), igual en el suelo y en la inclusion
K0 = 2.3                         # W/(m K), conductividad del suelo
CONTRASTES = (1, 10, 100)        # k_I / k0 del Problema 2

T_R = 10.0                       # C, temperatura de referencia
B = 1.0                          # K, amplitud de la condicion inicial del Problema 1
T_A = 10.0                       # K, amplitud de la temperatura superficial del Problema 2
P = 86400.0                      # s, periodo diario
OMEGA = 2.0 * np.pi / P          # 1/s

W, D = 1.0, 1.5                  # m, ancho y profundidad del dominio
INCLUSION = (0.4, 0.6, 0.1, 0.3) # m, I = [x0, x1] x [z0, z1]
S1 = (0.5, 0.4)                  # m, sonda bajo la inclusion (x, z)
S2 = (0.1, 0.4)                  # m, sonda lateral de referencia (x, z)

H = 0.025                        # m, tamano de malla base (lado de los cuadrados de la grilla)
DT = 600.0                       # s, paso de tiempo base
T_FINAL_P1 = 86400.0             # s, tiempo final del Problema 1
PERIODOS = 10                    # periodos del Problema 2 (20 si no se alcanza la periodicidad)
TOL_PERIODICO = 0.1              # K, diferencia maxima entre los dos ultimos periodos


def difusividad(k):
    """alpha = k / (rho c), en m^2/s."""
    return k / (RHO * C)


def penetracion(k):
    """Longitud de penetracion de la onda diaria, delta = sqrt(2 k / (rho c omega)), en m."""
    return np.sqrt(2.0 * k / (RHO * C * OMEGA))


# ==================================================================== discretizacion
BETA = 1.0      # Euler implicito


def malla(h=H, diagonal="right"):
    """Grilla estructurada de [0, W] x [0, D]: cuadrados de lado h partidos en dos triangulos.

    Viene de malla_suelo() de lab03_calor.py. La segunda coordenada es la profundidad z, positiva
    hacia abajo, con z = 0 en la superficie.

    Cambios: recibe h y no el numero de celdas, y exige que W, D y los cuatro bordes de la inclusion
    sean multiplos de h. Eso es lo que hace a la malla conforme con la inclusion: sus bordes caen
    sobre lineas de la grilla. Permite elegir la diagonal para medir su efecto: "right" o "left"
    parten cada cuadrado en dos triangulos, y "crossed" en cuatro, con un nodo en el centro, lo que
    da una malla simetrica.
    """
    for largo in (W, D) + INCLUSION:
        if abs(largo / h - round(largo / h)) > 1e-9:
            raise ValueError(f"{largo} m no es multiplo de h = {h} m: la malla no seria conforme")
    diag = {"right": mesh.DiagonalType.right, "left": mesh.DiagonalType.left,
            "crossed": mesh.DiagonalType.crossed}[diagonal]
    return mesh.create_rectangle(MPI.COMM_WORLD, ((0.0, 0.0), (W, D)),
                                 (round(W / h), round(D / h)),
                                 cell_type=mesh.CellType.triangle, diagonal=diag)


def espacio(msh):
    """Elementos P1 (Lagrange continuos de grado 1) sobre los triangulos.

    El mismo espacio sirve de ensayo y de prueba; la condicion de Dirichlet se impone aparte.
    """
    return fem.functionspace(msh, ("Lagrange", 1))


def conductividad(msh, k_inclusion=K0):
    """k por celda (DG0): K0 en el suelo y k_inclusion dentro de la inclusion.

    Nueva para el PI 2. Con k_inclusion = K0 da el suelo homogeneo del Problema 1, asi los dos
    problemas usan exactamente la misma discretizacion. Un DG0 se interpola en el centro de cada
    celda, y con la malla conforme ese centro queda claramente dentro o fuera de la inclusion.
    """
    x0, x1, z0, z1 = INCLUSION
    k = fem.Function(fem.functionspace(msh, ("DG", 0)), name="k")
    k.interpolate(lambda x: np.where((x[0] > x0) & (x[0] < x1) & (x[1] > z0) & (x[1] < z1),
                                     k_inclusion, K0))
    return k


def formas(V, k, dt=DT, beta=BETA):
    """Formas a y L del esquema beta para rho c dT/dt = div(k grad T), con T^{n+1} incognita:

        a(T, v) = integral( rho c T v + beta dt k grad(T).grad(v) ) dx
        L(v)    = integral( rho c T^n v - (1 - beta) dt k grad(T^n).grad(v) ) dx

    Con beta = 1 queda a = integral( rho c T v + dt k grad(T).grad(v) ) dx y L = integral( rho c T^n v ) dx.

    Viene de formas() de lab03_calor.py. Cambios: k puede variar por celda (una Function DG0),
    rho y c salen de los parametros de este modulo, y beta vale 1 por omision. No hay ninguna
    integral de borde (ds): el flujo nulo de laterales y fondo es la condicion natural.
    Devuelve (a, L, T_n); T_n es el paso anterior, al que el bucle le escribe los valores.
    """
    msh = V.mesh
    rho_c = fem.Constant(msh, default_scalar_type(RHO * C))
    dt_c = fem.Constant(msh, default_scalar_type(dt))
    beta_c = fem.Constant(msh, default_scalar_type(beta))
    T, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    T_n = fem.Function(V, name="T_n")
    a = (rho_c * T * v + beta_c * dt_c * k * ufl.dot(ufl.grad(T), ufl.grad(v))) * ufl.dx
    L = (rho_c * T_n * v - (1.0 - beta_c) * dt_c * k * ufl.dot(ufl.grad(T_n), ufl.grad(v))) * ufl.dx
    return a, L, T_n


def dirichlet_superficie(V, valor_inicial):
    """La condicion T = T_0(t) en la superficie, z = 0. Devuelve (bc, T0, dofs).

    Igual que en lab03_calor.py. Para avanzar en el tiempo se cambia T0.value y la condicion lo ve
    de inmediato, porque T_0 es uniforme en la superficie y solo depende de t.
    """
    msh = V.mesh
    fdim = msh.topology.dim - 1
    superficie = mesh.locate_entities_boundary(msh, fdim, lambda x: np.isclose(x[1], 0.0))
    dofs = fem.locate_dofs_topological(V, fdim, superficie)
    T0 = fem.Constant(msh, default_scalar_type(valor_inicial))
    return fem.dirichletbc(T0, dofs, V), T0, dofs


def _ubicar(msh, puntos):
    """Celdas que contienen cada punto (x, z), para evaluar ahi una Function."""
    pts = np.array([[x, z, 0.0] for x, z in puntos], dtype=msh.geometry.x.dtype)
    if len(pts) == 0:
        return pts, np.zeros(0, dtype=np.int32)
    arbol = geometry.bb_tree(msh, msh.topology.dim)
    choques = geometry.compute_colliding_cells(
        msh, geometry.compute_collisions_points(arbol, pts), pts)
    return pts, np.array([choques.links(i)[0] for i in range(len(pts))], dtype=np.int32)


def evolucionar(V, k, inicial, t_final, T_sup=None, dt=DT, sondas=(), guardar=(), beta=BETA):
    """Avanza de t = 0 a t_final con el esquema beta.

    inicial   condicion inicial: un numero o una funcion de x (se interpola)
    T_sup     funcion de t con la temperatura de superficie, o None si no hay Dirichlet
              (todo el borde aislado, solo para pruebas)
    sondas    puntos (x, z) donde se registra T en cada paso
    guardar   instantes en que se guarda una copia del campo

    Devuelve (T_h, serie, campos): el campo final; un arreglo con una fila por instante
    (t, T en cada sonda), incluido t = 0; y una lista (t, arreglo nodal) con los instantes pedidos.

    Viene de evolucionar() de lab03_calor.py. Cambios: (1) como k, rho c y dt no cambian en el
    tiempo, la matriz se ensambla y se factoriza una sola vez; el Lab 3 la rearmaba en cada paso.
    (2) Registra las sondas en cada paso, para las series del Problema 2. (3) La condicion
    inicial puede ser una funcion de x.
    """
    msh = V.mesh
    a, L, T_n = formas(V, k, dt, beta)
    if callable(inicial):
        T_n.interpolate(inicial)
    else:
        T_n.x.array[:] = inicial
    T_n.x.scatter_forward()

    bcs = []
    if T_sup is not None:
        bc, T0, _ = dirichlet_superficie(V, T_sup(0.0))
        bcs = [bc]

    a_f, L_f = fem.form(a), fem.form(L)
    A = fpetsc.assemble_matrix(a_f, bcs=bcs)
    A.assemble()
    b = fpetsc.create_vector(V)
    ksp = PETSc.KSP().create(msh.comm)
    ksp.setOperators(A)
    ksp.setType("preonly")
    ksp.getPC().setType("lu")            # se factoriza en el primer solve y se reutiliza
    T_h = fem.Function(V, name="T")

    pts, celdas = _ubicar(msh, sondas)

    def leer(T):
        return T.eval(pts, celdas).ravel() if len(pts) else np.zeros(0)

    n_pasos = int(round(t_final / dt))
    objetivo = sorted(int(round(t / dt)) for t in guardar)
    serie = [np.concatenate(([0.0], leer(T_n)))]
    campos, j = [], 0
    while j < len(objetivo) and objetivo[j] == 0:
        campos.append((0.0, T_n.x.array.copy()))
        j += 1

    for n in range(1, n_pasos + 1):
        t = n * dt
        # El Dirichlet se impone sobre la incognita, o sea en t^{n+1}.
        if bcs:
            T0.value = T_sup(t)
        with b.localForm() as loc:
            loc.set(0.0)
        fpetsc.assemble_vector(b, L_f)
        fpetsc.apply_lifting(b, [a_f], [bcs])
        b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        fpetsc.set_bc(b, bcs)
        ksp.solve(b, T_h.x.petsc_vec)
        T_h.x.scatter_forward()
        T_n.x.array[:] = T_h.x.array      # T^n <- T^{n+1}
        serie.append(np.concatenate(([t], leer(T_n))))
        while j < len(objetivo) and objetivo[j] == n:
            campos.append((t, T_n.x.array.copy()))
            j += 1

    return T_n, np.array(serie), campos


# ==================================================================== figuras
MAPA = "inferno"    # mapa perceptualmente uniforme y secuencial; para usar magma basta cambiar esta linea


def estilo():
    """Estilo comun de las figuras de matplotlib, pensado para proyectar.

    La figura mide 9 x 4 pulgadas y en una lamina se reduce a unas 6, asi que la letra de 16 a 18
    puntos queda en unos 12. Lineas gruesas, sin marco arriba ni a la derecha y una grilla suave.
    """
    import matplotlib as mpl
    mpl.rcParams.update({
        "figure.figsize": (9.0, 4.0), "figure.dpi": 100, "figure.constrained_layout.use": True,
        "figure.constrained_layout.wspace": 0.06,
        "savefig.dpi": 200, "savefig.bbox": "tight",
        "font.family": "sans-serif", "mathtext.fontset": "dejavusans", "font.size": 16,
        "axes.labelsize": 18, "axes.titlesize": 18, "xtick.labelsize": 16, "ytick.labelsize": 16,
        "legend.fontsize": 15, "legend.frameon": False,
        "lines.linewidth": 2.8, "lines.markersize": 9, "axes.linewidth": 1.2,
        "xtick.major.width": 1.2, "ytick.major.width": 1.2, "xtick.major.size": 6,
        "ytick.major.size": 6, "axes.grid": True, "grid.alpha": 0.3, "grid.linewidth": 0.8,
        "axes.spines.top": False, "axes.spines.right": False,
    })


def colores(n=len(CONTRASTES)):
    """n colores de MAPA, ordenados como el contraste. Se dejan fuera los extremos, porque el negro
    y el amarillo palido se pierden sobre fondo oscuro o blanco."""
    import matplotlib as mpl
    return [mpl.colormaps[MAPA](x) for x in np.linspace(0.15, 0.75, n)]


# ==================================================================== Problema 1
def inicial_p1(x):
    """Condicion inicial del Problema 1, T_R + B sin(pi z / 2D)."""
    return T_R + B * np.sin(np.pi * x[1] / (2.0 * D))


def tasa_p1():
    """Tasa de decaimiento del modo del Problema 1, lambda = alpha0 (pi / 2D)^2, en 1/s."""
    return difusividad(K0) * (np.pi / (2.0 * D))**2


def error_l2_p1(T_h, t):
    """E = || T_exacta(t) - T_h ||_L2(Omega).

    La exacta entra como formula (expresion de UFL) y no interpolada en la malla, para que el error
    medido no incluya el de interpolarla. Cuadratura de grado 6, de sobra para (P1 - seno)^2.
    """
    msh = T_h.function_space.mesh
    z = ufl.SpatialCoordinate(msh)[1]
    T_ex = T_R + B * ufl.sin(np.pi * z / (2.0 * D)) * np.exp(-tasa_p1() * t)
    e2 = fem.assemble_scalar(fem.form((T_h - T_ex)**2 * ufl.dx(metadata={"quadrature_degree": 6})))
    return float(np.sqrt(msh.comm.allreduce(e2, op=MPI.SUM)))


def amplitud_p1(T):
    """Amplitud del modo phi = sin(pi z / 2D) contenida en T: integral((T - T_R) phi) / integral(phi^2).

    Sirve para separar el error del Problema 1 con signo. La exacta tiene amplitud B e^(-lambda t), y
    Euler implicito sin error espacial tendria B (1 + lambda dt)^(-n).
    """
    msh = T.function_space.mesh
    phi = ufl.sin(np.pi * ufl.SpatialCoordinate(msh)[1] / (2.0 * D))
    q = {"quadrature_degree": 6}
    num = fem.assemble_scalar(fem.form((T - T_R) * phi * ufl.dx(metadata=q)))
    den = fem.assemble_scalar(fem.form(phi * phi * ufl.dx(metadata=q)))
    return float(msh.comm.allreduce(num, op=MPI.SUM) / msh.comm.allreduce(den, op=MPI.SUM))


def correr_p1(h=H, dt=DT, t_final=T_FINAL_P1):
    """Una corrida completa del Problema 1. Devuelve un dict con h, dt, nodos, E y el tiempo.

    El tiempo es el de reloj de toda la corrida (malla, ensamblaje y pasos), sin la compilacion
    de las formas: esa ocurre una sola vez por sesion y se reutiliza.
    """
    t0 = time.perf_counter()
    msh = malla(h)
    V = espacio(msh)
    T_h, _, _ = evolucionar(V, conductividad(msh), inicial_p1, t_final,
                            T_sup=lambda t: T_R, dt=dt)
    tiempo = time.perf_counter() - t0
    return {"h": h, "dt": dt, "nodos": V.dofmap.index_map.size_global,
            "E": error_l2_p1(T_h, t_final), "tiempo": tiempo, "T_h": T_h}


# ==================================================================== Problema 2
def T_superficie(t):
    """T_R + T_A sin(omega t), la temperatura impuesta en la superficie.

    Viene de T_superficie() de lab03_suelo.py, sin cambios. En t = 0 vale T_R, igual que la
    condicion inicial, asi que no hay salto en la esquina.
    """
    return T_R + T_A * np.sin(OMEGA * t)


def semiinfinito(z, t, k=K0):
    """Estado periodico del semi-infinito homogeneo: T_R + T_A e^(-z/delta) sin(omega t - z/delta).

    Viene de exacta() de lab03_suelo.py. Es la referencia para verificar el caso k_I/k0 = 1.
    """
    d = penetracion(k)
    return T_R + T_A * np.exp(-z / d) * np.sin(OMEGA * t - z / d)


def semiinfinito_discreto(z, h=H, dt=DT, k=K0):
    """El semi-infinito periodico tal como lo resuelve la discretizacion: (A/T_A, tau) en z, tau en s.

    La solucion sigue siendo e^(-qz) con otro q. Euler implicito cambia i omega por
    s = (1 - e^(-i omega dt))/dt, y P1 con masa consistente en una grilla de lado h cambia q por q_h,
    con cosh(q_h h) = (1 + q^2 h^2/3)/(1 - q^2 h^2/6). En el interior de la malla estructurada,
    una solucion que solo depende de z cumple exactamente esa ecuacion 1D. Con h = 0 o dt = 0 se
    apaga esa parte del error, y con los dos en 0 es el semi-infinito exacto. Nueva para el PI 2.
    """
    s = 1j * OMEGA if dt == 0 else (1.0 - np.exp(-1j * OMEGA * dt)) / dt
    q2 = s / difusividad(k)
    if h == 0:
        q = np.sqrt(q2)
    else:
        x = q2 * h * h
        q = np.arccosh((1.0 + x / 3.0) / (1.0 - x / 6.0)) / h
    if q.real < 0:
        q = -q
    theta = np.exp(-q * z)
    return float(abs(theta)), float((-np.angle(theta) % (2.0 * np.pi)) / OMEGA)


def capa_infinita(k_inclusion, z=S1[1]):
    """Referencia 1D para la hipotesis: la inclusion reemplazada por una capa horizontal infinita.

    Es el semi-infinito del Lab 3 con capas. En el estado periodico T = T_R + T_A Im(Theta(z) e^(i omega t)),
    y en cada capa Theta'' = q^2 Theta con q = (1 + i)/delta de su material, cuyas soluciones son
    e^(-qz) y e^(qz). En cada interfaz son continuos Theta y el flujo -k Theta';
    Theta = 1 en la superficie y el flujo es nulo en el fondo. Sin perdidas laterales, es
    el caso mas favorable para la onda que llega a S1. Con k_inclusion = inf la capa es isoterma y
    solo guarda calor. Devuelve (A/T_A, tau) en la profundidad z, con tau en s. Nueva para el PI 2.
    """
    _, _, z0, z1 = INCLUSION
    capas = [(z0, K0), (z1 - z0, k_inclusion), (D - z1, K0)]     # (espesor, k), desde arriba

    def matriz(espesor, k):
        # lleva (Theta, flujo) de la cara de arriba de un tramo a la de abajo
        if np.isinf(k):
            return np.array([[1.0, 0.0], [-1j * OMEGA * RHO * C * espesor, 1.0]])
        q = (1.0 + 1.0j) / penetracion(k)
        ch, sh = np.cosh(q * espesor), np.sinh(q * espesor)
        return np.array([[ch, -sh / (k * q)], [-k * q * sh, ch]])

    total = np.eye(2)
    for espesor, k in capas:
        total = matriz(espesor, k) @ total
    v = np.array([1.0, -total[1, 0] / total[1, 1]])      # flujo en la superficie con el fondo aislado
    arriba = 0.0
    for espesor, k in capas:
        v = matriz(min(espesor, z - arriba), k) @ v
        arriba += espesor
        if z <= arriba:
            break
    return float(abs(v[0])), float((-np.angle(v[0]) % (2.0 * np.pi)) / OMEGA)


def ajuste_armonico(t, T):
    """Ajusta T(t) = Tm + a sin(omega t) + b cos(omega t) por minimos cuadrados.

    Devuelve (Tm, A, tau) con A = sqrt(a^2 + b^2) y tau = (atan2(-b, a) mod 2 pi) / omega, en s:
    el retraso del maximo respecto del de la superficie. Son las formulas del problema. Nueva
    para el PI 2.
    """
    M = np.column_stack([np.ones_like(t), np.sin(OMEGA * t), np.cos(OMEGA * t)])
    (Tm, a, b), *_ = np.linalg.lstsq(M, T, rcond=None)
    return float(Tm), float(np.hypot(a, b)), float((np.arctan2(-b, a) % (2.0 * np.pi)) / OMEGA)


def correr_p2(contraste, h=H, dt=DT, periodos=PERIODOS, diagonal="right", guardar=()):
    """Una corrida del Problema 2 con k_I = contraste * K0, desde T = T_R y con la superficie
    T_superficie(t), durante `periodos` periodos. Registra S1 y S2 en cada paso.

    Devuelve un dict con contraste, h, dt, periodos, diagonal, nodos, pasos, tiempo (de reloj),
    serie (columnas t, T(S1), T(S2)), dif (diferencia maxima entre los dos ultimos periodos en S1 y
    en S2), y T_h, V, k y campos, para exportar campos despues.
    """
    t0 = time.perf_counter()
    msh = malla(h, diagonal)
    V = espacio(msh)
    k = conductividad(msh, contraste * K0)
    T_h, serie, campos = evolucionar(V, k, T_R, periodos * P, T_sup=T_superficie, dt=dt,
                                     sondas=(S1, S2), guardar=guardar)
    tiempo = time.perf_counter() - t0
    return {"contraste": contraste, "h": h, "dt": dt, "periodos": periodos, "diagonal": diagonal,
            "nodos": V.dofmap.index_map.size_global, "pasos": len(serie) - 1, "tiempo": tiempo,
            "serie": serie, "dif": [diferencia_periodos(serie[:, j], dt) for j in (1, 2)],
            "T_h": T_h, "V": V, "k": k, "campos": campos}


def exportar_xdmf(corrida, ruta):
    """Escribe en XDMF, para ParaView, los campos guardados en una corrida (corrida["campos"]).

    El tiempo va en horas desde el inicio del ultimo periodo. La conductividad k va en otro archivo,
    con el mismo nombre terminado en _k, para dibujar la inclusion. Nueva para el PI 2.
    """
    from dolfinx import io
    V = corrida["V"]
    msh = V.mesh
    T = fem.Function(V, name="T")
    inicio = (corrida["periodos"] - 1) * P
    ruta = Path(ruta)
    with io.XDMFFile(msh.comm, str(ruta), "w") as f:
        f.write_mesh(msh)
        for t, valores in corrida["campos"]:
            T.x.array[:] = valores
            f.write_function(T, (t - inicio) / 3600.0)
    with io.XDMFFile(msh.comm, str(ruta.with_name(ruta.stem + "_k.xdmf")), "w") as f:
        f.write_mesh(msh)
        f.write_function(corrida["k"])


def orden_observado(f1, f2, f3, r=2.0):
    """Orden observado p y extrapolacion de Richardson con tres resoluciones.

    f1 es la mas fina y r la razon de refinamiento, constante. Si el error va como C h^p, las
    diferencias sucesivas cumplen (f3 - f2)/(f2 - f1) = r^p. Con p se extrapola el valor para
    h -> 0. Si las dos diferencias tienen signo distinto la convergencia no es monotona y p no se
    puede definir.

    Viene de orden_observado() de lab04_analisis.py, sin cambios salvo r = 2 por omision.
    """
    e21, e32 = f2 - f1, f3 - f2
    if e21 == 0 or e32 / e21 <= 0:
        return np.nan, np.nan
    p = np.log(e32 / e21) / np.log(r)
    return p, f1 - e21 / (r**p - 1)


def diferencia_periodos(T, dt):
    """Diferencia maxima, en K, entre los dos ultimos periodos en instantes de igual fase.

    T es la serie de una sonda con un valor por paso. Con P/dt pasos por periodo, el valor en t y
    el valor en t - P tienen la misma fase. Es el criterio del problema (extender a 20 periodos si
    supera 0.1 K). Nueva para el PI 2.
    """
    m = int(round(P / dt))
    return float(np.max(np.abs(T[-m:] - T[-2 * m:-m])))
