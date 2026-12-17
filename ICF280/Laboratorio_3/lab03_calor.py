"""Lab 03, parte 2: conduccion de calor transiente con el esquema beta.

Esquema beta para  rho*c dT/dt = div(k grad T), con T^{n+1} incognita:

    a(T, v) = integral_Omega ( rho*c*T*v + beta*dt*k*grad(T).grad(v) ) dx
    L(v)    = integral_Omega ( rho*c*T_n*v - (1-beta)*dt*k*grad(T_n).grad(v) ) dx

beta = 0 da FTCS, beta = 1/2 da Crank-Nicolson, beta = 1 da BTCS.

Este modulo contiene las piezas que usa lab03_suelo.py: las formas a y L, la
condicion de Dirichlet en la superficie, el bucle temporal y el criterio de
profundidad del dominio. Ejecutado directamente, corre cinco verificaciones
con respuesta exacta conocida (formas, condiciones de borde e iniciales,
conservacion de energia y Dirichlet variable en el tiempo).

Uso: python lab03_calor.py   (requiere dolfinx 0.10 o posterior)
"""

import math

from mpi4py import MPI

import numpy as np

import ufl
from dolfinx import default_scalar_type, fem, mesh
from dolfinx.fem.petsc import LinearProblem

# ====================================================================
# Esquema elegido: beta = 1/2, Crank-Nicolson.
#
# Dos razones, ambas del analisis de estabilidad de Von Neumann del esquema beta:
#
#   estabilidad: para beta >= 1/2 la condicion A(1-2beta) <= 2 se cumple para
#   cualquier A, o sea es incondicionalmente estable y dt no queda amarrado a
#   dx^2. Con beta = 0 habria que respetar s <= 1/2.
#
#   precision: beta = 1/2 es el unico valor donde el esquema es O(dt^2). Para
#   cualquier otro beta el error en el tiempo es O(dt), incluido beta = 1.
#
# El precio: Crank-Nicolson NO es monotono. Frente a un salto en la condicion
# de borde oscila en los primeros pasos, mientras que BTCS amortigua parejo.
# Un problema con salto en la superficie en t = 0 es sensible a esto, y debe
# tenerse en cuenta al comparar contra la solucion exacta.
# ====================================================================
BETA = 0.5


def constantes(msh, rho, c, k, beta, dt):
    """Empaqueta los parametros como fem.Constant.

    Van como Constant y no como float de Python a proposito. Un float queda
    horneado en el codigo C que genera FFCx, asi que cambiar dt o beta obligaria
    a recompilar la forma. Como Constant se cambia en caliente con
    par["dt"].value = nuevo_valor, que es lo que va a necesitar el bucle
    temporal si mas adelante se quiere paso variable.
    """
    def C(x):
        return fem.Constant(msh, default_scalar_type(x))

    return {"rho": C(rho), "c": C(c), "k": C(k), "beta": C(beta), "dt": C(dt)}


def formas(V, par):
    """Devuelve (a, L, T_n) para el esquema beta.

    T_n se devuelve porque el bucle temporal necesita escribirle los valores del
    paso anterior. La forma L lo referencia, asi que basta actualizar su arreglo
    y L queda apuntando a los datos nuevos sin rearmarse.
    """
    rho, c, k = par["rho"], par["c"], par["k"]
    beta, dt = par["beta"], par["dt"]

    T = ufl.TrialFunction(V)          # la incognita, T^{n+1}
    v = ufl.TestFunction(V)
    T_n = fem.Function(V)             # el paso anterior, T^n
    T_n.name = "T_n"

    a = (rho * c * T * v
         + beta * dt * k * ufl.dot(ufl.grad(T), ufl.grad(v))) * ufl.dx

    L = (rho * c * T_n * v
         - (1.0 - beta) * dt * k * ufl.dot(ufl.grad(T_n), ufl.grad(v))) * ufl.dx

    return a, L, T_n


def un_paso(a, L, bcs, prefijo):
    """Resuelve un solo paso. LU directo, que para 1D es de sobra."""
    problema = LinearProblem(
        a, L, bcs=bcs,
        petsc_options_prefix=prefijo,
        petsc_options={"ksp_type": "preonly", "pc_type": "lu",
                       "ksp_error_if_not_converged": True},
    )
    return problema.solve()


def energia(par, T):
    """El calor total del dominio, integral(rho*c*T)dx. Con flujo nulo en todo
    el borde esto tiene que conservarse exacto, y es la prueba de que la
    condicion natural de veras no deja escapar nada."""
    return fem.assemble_scalar(fem.form(par["rho"] * par["c"] * T * ufl.dx))


def erfcinv(y, lo=0.0, hi=12.0, iters=200):
    """Inversa de erfc por biseccion.

    math.erfc esta en la biblioteca estandar, erfcinv no; se implementa por
    biseccion para no depender de scipy. 200 bisecciones sobre [0,12] dan mas
    cifras que las que representa un float.
    """
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if math.erfc(mid) > y:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def profundidad_minima(alpha, t_final, tol=1.0e-3):
    """Profundidad a la que puede cortarse el dominio semi-infinito.

    El flujo nulo del fondo es un reemplazo numerico de "infinitamente
    profundo", y solo vale si la onda termica no alcanza el fondo dentro del
    tiempo simulado. En la solucion semi-infinita la perturbacion a profundidad
    z va como erfc(z / (2 sqrt(alpha t))), asi que exigir que en z = L valga
    menos que tol da

        L > 2 sqrt(alpha t_final) erfcinv(tol)

    Los factores 2*erfcinv(tol) valen 3.64 para tol = 1e-2, 4.65 para 1e-3 y
    6.92 para 1e-6. O sea la profundidad del dominio NO se elige: sale de la
    difusividad, del tiempo simulado, y de cuanta contaminacion del fondo se
    acepte. Ese ultimo numero es la unica decision, y debe declararse.
    """
    return 2.0 * np.sqrt(alpha * t_final) * erfcinv(tol)


def malla_suelo(ancho, profundidad, nx, nz):
    """Rectangulo [0, ancho] x [0, profundidad].

    La segunda coordenada es la profundidad, positiva hacia abajo, con z = 0 en
    la superficie. Se elige asi para que el argumento z/(2 sqrt(alpha t)) de la
    solucion exacta no arrastre signos; al graficar se invierte el eje.

    Los dos lados verticales y el fondo quedan con flujo nulo. Con los lados
    aislados no hay variacion lateral, asi que el problema se reduce al 1D
    semi-infinito y por eso aplica la solucion analitica.
    """
    return mesh.create_rectangle(
        comm=MPI.COMM_WORLD,
        points=((0.0, 0.0), (ancho, profundidad)),
        n=(nx, nz),
        cell_type=mesh.CellType.triangle,
        diagonal=mesh.DiagonalType.right,
    )


def dirichlet_superficie(msh, V, valor_inicial):
    """La condicion T = T_0(t) en el borde que mira la superficie, z = 0.

    Devuelve (bc, T0, dofs). Para avanzar en el tiempo se le cambia T0.value y
    el bc lo ve de inmediato, sin rearmarse. Esto sirve porque T_0 es uniforme
    sobre la superficie y solo depende de t; si variara tambien a lo largo de
    la superficie habria que usar una Function y reinterpolar cada paso.

    El Neumann homogeneo del resto del borde NO se programa aca. Es la
    condicion natural del problema variacional: el termino de superficie de la
    integracion por partes se anula solo, y por eso las formas a y L no tienen
    ningun ds.
    """
    fdim = msh.topology.dim - 1
    superficie = mesh.locate_entities_boundary(
        msh, fdim, lambda x: np.isclose(x[1], 0.0)
    )
    dofs = fem.locate_dofs_topological(V, fdim, superficie)
    T0 = fem.Constant(msh, default_scalar_type(valor_inicial))
    return fem.dirichletbc(T0, dofs, V), T0, dofs


def evolucionar(V, par, inicial, t_final, T_sup=None, bc=None, T0=None, guardar=()):
    """Avanza de t = 0 a t_final con el esquema beta.

    inicial   condicion inicial: un escalar (T_R) o un arreglo de valores nodales
    T_sup     funcion de t con la temperatura de superficie, o None si no hay
              Dirichlet (caso aislado por todos lados)
    bc, T0    lo que devuelve dirichlet_superficie, o None
    guardar   instantes en los que se quiere el perfil

    Devuelve (T_n, salidas), con T_n el campo final.
    """
    a, L, T_n = formas(V, par)
    T_n.x.array[:] = inicial                  # condicion inicial, T = T_R en t = 0

    dt = float(par["dt"].value)
    n_pasos = int(round(t_final / dt))
    objetivo = sorted(int(round(t / dt)) for t in guardar)

    # El problema se arma UNA vez y se resuelve n_pasos veces. Reensambla la
    # matriz en cada solve, que con coeficientes constantes es trabajo de mas,
    # pero deja el codigo corto y a esta escala no se nota.
    problema = LinearProblem(
        a, L, bcs=[bc] if bc is not None else [],
        petsc_options_prefix="evol_",
        petsc_options={"ksp_type": "preonly", "pc_type": "lu",
                       "ksp_error_if_not_converged": True},
    )

    salidas, k = [], 0
    for n in range(1, n_pasos + 1):
        t = n * dt
        # El Dirichlet se impone sobre la incognita, o sea en t^{n+1}. La parte
        # explicita de L usa T^n, que ya trae el valor de borde viejo.
        if T0 is not None and T_sup is not None:
            T0.value = T_sup(t)
        Th = problema.solve()
        T_n.x.array[:] = Th.x.array           # T^n <- T^{n+1}
        while k < len(objetivo) and objetivo[k] == n:
            salidas.append((t, T_n.x.array.copy()))
            k += 1

    return T_n, salidas


def verificaciones():
    """Todas las pruebas de este archivo. Se corren solo al ejecutarlo
    directamente, para que otro script pueda importar las funciones de arriba
    sin llenarse de salida."""
    # ====================================================================
    # Verificacion de las formas, todavia sin datos del problema.
    #
    # Dos casos donde se sabe la respuesta exacta de antemano, asi que si el
    # resultado no calza es que las formas estan mal escritas.
    #
    # CASO 1, perfil constante sin bordes fijos. Si T^n es constante, su gradiente
    # es cero y los dos terminos de difusion se anulan. Queda rho*c*T*v =
    # rho*c*T_n*v, o sea T = T_n exacto, para cualquier beta y cualquier dt. Esto
    # comprueba que los terminos de masa de a y de L son el mismo.
    #
    # CASO 2, perfil lineal con los dos extremos fijos. Con T = x se tiene
    # div(k grad T) = 0, asi que el perfil ya es estacionario. En la forma debil el
    # termino integral(k grad T . grad v) dx se reduce a k*[v] en los extremos, que
    # es cero porque v se anula ahi. Otra vez T = T_n exacto. Esto si comprueba los
    # terminos de difusion, que el CASO 1 no toca.
    # ====================================================================

    N = 20
    msh = mesh.create_interval(MPI.COMM_WORLD, N, [0.0, 1.0])
    V = fem.functionspace(msh, ("Lagrange", 1))
    coords = V.tabulate_dof_coordinates()[:, 0]

    print("Verificacion de las formas a y L")
    print(f"malla de prueba: intervalo [0,1], {N} celdas, {len(coords)} nodos P1")
    print(f"beta operativo del problema: {BETA}")
    print()
    print("Se barre beta a proposito, aunque el problema use 1/2, porque los dos")
    print("casos tienen que dar exacto para cualquier beta. Si solo pasaran en 1/2,")
    print("seria casualidad y no correccion de las formas.")
    print()
    print(f"{'beta':>6s} {'dt':>8s} {'caso 1: T=cte':>16s} {'caso 2: T=x':>16s}")
    print("-" * 50)

    for beta in (0.0, BETA, 1.0):
        for dt in (0.01, 1.0):
            par = constantes(msh, rho=2.0, c=3.0, k=5.0, beta=beta, dt=dt)

            # --- CASO 1: constante, sin condiciones de borde
            a, L, T_n = formas(V, par)
            T_n.x.array[:] = 300.0
            Th = un_paso(a, L, [], "chk1_")
            err1 = np.max(np.abs(Th.x.array - 300.0))

            # --- CASO 2: lineal, con los dos extremos fijos en su valor exacto
            a, L, T_n = formas(V, par)
            T_n.x.array[:] = coords
            extremos = mesh.locate_entities_boundary(
                msh, 0, lambda x: np.isclose(x[0], 0.0) | np.isclose(x[0], 1.0)
            )
            dofs = fem.locate_dofs_topological(V, 0, extremos)
            bc = fem.dirichletbc(T_n, dofs)
            Th = un_paso(a, L, [bc], "chk2_")
            err2 = np.max(np.abs(Th.x.array - coords))

            print(f"{beta:6.2f} {dt:8.3f} {err1:16.3e} {err2:16.3e}")

    print()
    print("Los dos errores tienen que quedar en el nivel de redondeo para las seis")
    print("combinaciones. Si alguno crece con dt, el termino de difusion esta mal;")
    print("si crece con beta, esta mal el reparto entre a y L.")


    # ====================================================================
    # Verificacion de las condiciones de borde e iniciales.
    #
    # Otros tres casos con respuesta conocida, ahora sobre la malla del suelo.
    #
    # CASO 3, sin forzamiento. Si T_R = T_0 y T_0 no cambia, el campo tiene que
    # quedarse en ese valor para siempre. Comprueba que la inicial, el Dirichlet y
    # el Neumann son mutuamente consistentes.
    #
    # CASO 4, aislado por todos lados. Sin ningun Dirichlet, todo el borde tiene
    # flujo nulo, asi que integral(rho*c*T)dx se tiene que conservar exacto y el
    # perfil relajar al promedio. Esta es LA prueba de la condicion natural: si el
    # borde dejara escapar calor, la energia se caeria.
    #
    # CASO 5, Dirichlet variable en el tiempo. Con T_0(t) = 300 + 10t, los nodos de
    # la superficie tienen que valer exactamente T_0(t_final). Comprueba que mutar
    # T0.value de veras llega al sistema en cada paso.
    # ====================================================================

    print()
    print("=" * 60)
    print("Verificacion de las condiciones de borde e iniciales")
    print("=" * 60)

    msh2 = malla_suelo(ancho=1.0, profundidad=1.0, nx=8, nz=8)
    V2 = fem.functionspace(msh2, ("Lagrange", 1))
    z = V2.tabulate_dof_coordinates()[:, 1]          # la profundidad de cada nodo

    RHO, CE, KT = 2.0, 3.0, 5.0
    ALPHA = KT / (RHO * CE)
    DT, T_FINAL = 0.05, 5.0
    print(f"malla: [0,1]x[0,1], 8x8, {len(z)} nodos    alpha = k/(rho c) = {ALPHA:.4f}")
    print(f"beta = {BETA},  dt = {DT},  t_final = {T_FINAL},  {int(T_FINAL/DT)} pasos")
    print()

    # --- CASO 3: sin forzamiento
    par = constantes(msh2, RHO, CE, KT, BETA, DT)
    bc, T0, dofs_sup = dirichlet_superficie(msh2, V2, 300.0)
    Tf, _ = evolucionar(V2, par, 300.0, T_FINAL, T_sup=lambda t: 300.0, bc=bc, T0=T0)
    print(f"CASO 3  sin forzamiento, T_R = T_0 = 300")
    print(f"        max|T - 300| tras {int(T_FINAL/DT)} pasos = {np.max(np.abs(Tf.x.array - 300.0)):.3e}")

    # --- CASO 4: aislado por todos lados, sin Dirichlet
    perfil0 = 300.0 + 100.0 * z                      # lineal en la profundidad
    promedio = 300.0 + 100.0 * 0.5                   # media exacta del perfil lineal

    par = constantes(msh2, RHO, CE, KT, BETA, DT)
    aux = fem.Function(V2)
    aux.x.array[:] = perfil0
    E0 = energia(par, aux)
    Tf, _ = evolucionar(V2, par, perfil0, T_FINAL)   # sin bc ni T0
    E1 = energia(par, Tf)
    print("CASO 4  aislado por todos lados, perfil inicial 300 + 100z")
    print(f"        energia inicial   = {E0:.9f}")
    print(f"        energia final     = {E1:.9f}")
    print(f"        |cambio relativo| = {abs(E1 - E0)/abs(E0):.3e}   <-- lo que este caso comprueba")
    print()
    print("        El acercamiento al promedio 350 NO queda en redondeo con beta = 1/2,")
    print("        y no es un error. El perfil inicial tiene dT/dz = 100 en z = 0 y")
    print("        z = 1, donde el flujo nulo exige 0, asi que excita los modos")
    print("        espaciales mas cortos. El factor de amplificacion del esquema beta")
    print("        para un modo de autovalor lambda es")
    print("            G = (1 - (1-beta) lambda dt) / (1 + beta lambda dt)")
    print("        y con beta = 1/2 tiende a -1 cuando lambda*dt crece, asi que esos")
    print("        modos casi no se amortiguan y alternan de signo cada paso. Con")
    print("        beta = 1 tiende a 0 y mueren en un paso:")
    print()
    print(f"        {'beta':>6s} {'dt':>8s} {'max|T-350|':>13s} {'E rel':>11s}")
    print("        " + "-" * 41)
    for _beta in (BETA, 1.0):
        for _dt in (0.2, DT, 0.025):
            _par = constantes(msh2, RHO, CE, KT, _beta, _dt)
            _aux = fem.Function(V2)
            _aux.x.array[:] = perfil0
            _E0 = energia(_par, _aux)
            _Tf, _ = evolucionar(V2, _par, perfil0, T_FINAL)
            _E1 = energia(_par, _Tf)
            print(f"        {_beta:6.2f} {_dt:8.4f}"
                  f" {np.max(np.abs(_Tf.x.array - promedio)):13.3e}"
                  f" {abs(_E1 - _E0)/abs(_E0):11.2e}")
    print()
    print("        La energia se conserva igual en los seis: el borde no deja escapar")
    print("        nada y lo que sobra es oscilacion interna, que se promedia a cero.")
    print("        El problema del suelo tiene la misma incompatibilidad en t = 0 si")
    print("        T_0(0) != T_R, asi que ahi debe tenerse en cuenta. El remedio estandar")
    print("        es partir con uno o dos pasos de beta = 1 y recien despues pasar")
    print("        a 1/2.")

    # --- CASO 5: Dirichlet variable en el tiempo
    par = constantes(msh2, RHO, CE, KT, BETA, DT)
    bc, T0, dofs_sup = dirichlet_superficie(msh2, V2, 300.0)
    Tf, _ = evolucionar(V2, par, 300.0, 1.0, T_sup=lambda t: 300.0 + 10.0 * t,
                        bc=bc, T0=T0)
    esperado = 300.0 + 10.0 * 1.0
    print(f"CASO 5  Dirichlet variable, T_0(t) = 300 + 10t, hasta t = 1")
    print(f"        T_0(1) esperado = {esperado}")
    print(f"        max|T_superficie - esperado| = "
          f"{np.max(np.abs(Tf.x.array[dofs_sup] - esperado)):.3e}")

    # --- el criterio de profundidad, sobre estos mismos parametros
    print()
    print("Profundidad minima del dominio, L > 2 sqrt(alpha t_final) erfcinv(tol):")
    for tol in (1.0e-2, 1.0e-3, 1.0e-6):
        Lmin = profundidad_minima(ALPHA, T_FINAL, tol)
        print(f"   tol = {tol:.0e}  ->  factor {2*erfcinv(tol):.2f}   L > {Lmin:.3f}")
    print(f"   (con alpha = {ALPHA:.4f} y t_final = {T_FINAL}; la malla de prueba usa L = 1.0,")
    print("    o sea es DEMASIADO corta para este t_final y el fondo si contamina.")
    print("    Por eso el CASO 4 se hace aislado, donde eso no importa.)")


if __name__ == "__main__":
    verificaciones()
