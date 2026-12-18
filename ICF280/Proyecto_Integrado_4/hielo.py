"""PI 4: convección radiativa bajo el hielo. Navier-Stokes en Boussinesq + transporte, por Chorin,
en FEniCSx.

Ecuaciones adimensionales del curso (largo L de la radiación, z HACIA ABAJO desde el hielo; en las
coordenadas de la malla la segunda componente es z):

    div u = 0
    du/dt + (u.grad)u = -grad p + (Pr/Ra) lap u - T^2 z_hat
    dT/dt + u.grad T  = (1/Ra) [lap T - sigma e^(-z)]

con T = (Tc - T_fis)/(Tc - T_m): T = 0 en el máximo de densidad y T = 1 en el fondo (T_fis = T_m).
En el hielo (T_fis = 0 °C), T = Tc/dT =: T_hielo. La flotación -T^2 z_hat empuja hacia arriba
(-z) el agua más fría que Tc; la fuente radiativa baja T (calienta el agua física).

Bordes: no-slip o free-slip (--borde) en las cuatro paredes; T = T_hielo arriba, T = 1 abajo (--T-fondo, 28-nov),
dT/dx = 0 en los costados.

Chorin (como lab04_chorin.py, del que se heredan el esquema y los solvers):
  1) tentativa   (u* - u^n)/dt + (u^n.grad)u^n = (Pr/Ra) lap u* - (T^n)^2 z_hat
  2) presión     lap p = div u*/dt     (Neumann puro: se quita la constante con un nullspace)
  3) proyección  u^{n+1} = u* - dt grad p    (aquí sí se reimpone la condición de pared)
  4) temperatura Euler implícito con u^{n+1} y SUPG (como rbd.py del Lab 5)

Malla: estructurada y fija, graduada en z para resolver la capa bajo el hielo (--razon y
--dz-hielo). La advección del paso tentativo es semi-implícita (estable aunque el CFL no limite
|u|^2 dt). Quedan como opciones de comparación la malla adaptativa por bisección (--adaptativa)
y la advección explícita (--adveccion-explicita), que se descartaron durante el desarrollo.

Uso (en esta carpeta; requiere dolfinx 0.10 o posterior):
    python hielo.py --prueba-base     # verificación: sin perturbar debe quedarse en el estado base
    python hielo.py --Ra 1e4 --sigma 60 --H 5 --Lx 5 --nx 100 --ny 200 --razon 4 --t-final 600 \
        --dt-max 1.0 --cada-foto 10 --ruido 1e-5 --inicial Ts --borde noslip --salida out_ts_Ra1e4_r4
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")

import argparse
import gc
import time
from pathlib import Path

import numpy as np
import ufl

import nusselt
from dolfinx import fem, geometry, io, mesh
from dolfinx.fem import petsc as fpetsc
from mpi4py import MPI
from petsc4py import PETSc

TC = 3.98          # °C, máximo de densidad (Smith et al., ec. 2.1)


# ------------------------------------------------------------------ estado base
def estado_base(z, sigma, H, T_hielo, T_fondo=1.0):
    """Solución u = 0 estacionaria: T'' = sigma e^(-z), T(0) = T_hielo, T(H) = T_fondo.
    T = sigma e^(-z) + A z + B."""
    B = T_hielo - sigma
    A = (T_fondo - sigma * np.exp(-H) - B) / H
    return sigma * np.exp(-z) + A * z + B


def perfil_inicial(z, H, T_hielo, T_fondo=1.0):
    """Condición inicial (17-nov): agua en reposo con el perfil conductivo SIN fuente, lineal entre
    el hielo y el fondo. La fuente se enciende en t = 0. El estacionario con fuente tarda L^2/kappa
    ~ 1 año en formarse y el lago nunca lo alcanza; además deja el interior a ~19 °C con sigma = 30.
    T_fondo (28-nov): temperatura adimensional del agua profunda en el borde de abajo. 1 es el caso
    base (T_m = Tc - dT ~ 1 °C); 0 es agua profunda en el máximo de densidad (3.98 °C), con dT = 3 K
    como escala y Ra, sigma y Pr sin cambio."""
    return T_hielo + (T_fondo - T_hielo) * z / H


# ------------------------------------------------------------------ malla
def filas_con_tope(H, ny, dz0, razon):
    """Bordes de las ny filas en z (04-dic): dz_k = dz0 min(g^k, razon), es decir, crece
    geométricamente desde dz0 bajo el hielo hasta el tope dz0 razon y sigue uniforme hasta el fondo.
    El factor g se ajusta por bisección para que las filas sumen H."""
    if not ny * dz0 < H < ny * dz0 * razon:
        raise ValueError(f"con ny = {ny}, dz_hielo = {dz0} y razon = {razon} no se llega a H = {H}")
    k = np.arange(ny)
    suma = lambda g: np.sum(dz0 * np.minimum(g**k, razon))
    a, b = 1.0, razon
    for _ in range(200):
        g = 0.5 * (a + b)
        a, b = (g, b) if suma(g) < H else (a, g)
    dz = dz0 * np.minimum((0.5 * (a + b))**k, razon)
    return np.concatenate([[0.0], np.cumsum(dz) * H / dz.sum()])


def malla_base(Lx, H, nx, comm, ny=None, razon=1.0, dz_hielo=None):
    """Rectángulo estructurado de triángulos. Con razon > 1 se gradúa en z (19-nov): el espaciado
    crece geométricamente desde el hielo (z = 0) hasta el fondo, con dz_fondo/dz_hielo = razon,
    vía z = H (e^(b eta) - 1)/(e^b - 1), eta uniforme en [0, 1], b = ln(razon).
    Con dz_hielo (04-dic) se usa filas_con_tope: dz parte en dz_hielo y crece solo hasta
    razon dz_hielo, sin engrosar el fondo (la malla razon 12 divergió por el fondo en Ra 2e5)."""
    if ny is None:
        ny = max(2, int(round(nx * H / Lx)))
    msh = mesh.create_rectangle(comm, [np.array([0.0, 0.0]), np.array([Lx, H])], [nx, ny],
                                mesh.CellType.triangle)
    if dz_hielo is not None:
        zf = filas_con_tope(H, ny, dz_hielo, razon)
        msh.geometry.x[:, 1] = np.interp(msh.geometry.x[:, 1] / H * ny, np.arange(ny + 1), zf)
    elif razon > 1.0:
        b = np.log(razon)
        eta = msh.geometry.x[:, 1] / H
        msh.geometry.x[:, 1] = H * np.expm1(b * eta) / np.expm1(b)
    return msh


def dz_hielo(H, ny, razon):
    """Espaciado de la primera fila bajo el hielo de malla_base."""
    if razon <= 1.0:
        return H / ny
    b = np.log(razon)
    return H * np.expm1(b / ny) / np.expm1(b)


def refinar(base, T_viejo, niveles, fraccion):
    """Refina `niveles` veces la malla base donde h |grad T| supera `fraccion` de su máximo.
    El indicador se evalúa con T interpolado a cada malla intermedia."""
    msh = base
    for _ in range(niveles):
        V0 = fem.functionspace(msh, ("DG", 0))
        Vt = fem.functionspace(msh, ("Lagrange", 1))
        T = fem.Function(Vt)
        interpolar(T, T_viejo)
        ind = fem.Function(V0)
        h = ufl.CellDiameter(msh)
        ind.interpolate(fem.Expression(h * ufl.sqrt(ufl.dot(ufl.grad(T), ufl.grad(T))),
                                       V0.element.interpolation_points))
        n_loc = msh.topology.index_map(2).size_local
        vals = ind.x.array[:n_loc]
        tope = msh.comm.allreduce(vals.max() if len(vals) else 0.0, op=MPI.MAX)
        celdas = np.flatnonzero(vals > fraccion * tope).astype(np.int32)
        msh.topology.create_entities(1)
        aristas = mesh.compute_incident_entities(msh.topology, celdas, 2, 1)
        msh = mesh.refine(msh, aristas)[0]
    return msh


def interpolar(destino, origen):
    """Pasa `origen` (otra malla) a `destino` (heredado de rbd.py, Lab 5)."""
    msh = destino.function_space.mesh
    celdas = np.arange(msh.topology.index_map(2).size_local, dtype=np.int32)
    datos = fem.create_interpolation_data(destino.function_space, origen.function_space, celdas,
                                          padding=1e-10)
    destino.interpolate_nonmatching(origen, celdas, datos)
    destino.x.scatter_forward()


# ------------------------------------------------------------------ problema en una malla
class Problema:
    """Espacios, formas y solvers para una malla fija. Se rehace en cada remallado."""

    def __init__(self, msh, Ra, Pr, sigma, T_hielo, H, dt, grado_u=2, adveccion="semi", T_fondo=1.0,
                 borde="noslip"):
        self.msh = msh
        c = msh.basix_cell()
        # Taylor-Hood P2/P1 (18-nov). Con P1/P1 (no cumple inf-sup) la capa límite térmica bajo el
        # hielo excitaba un modo de presión en tablero: w oscilaba celda a celda en z < 0.3, con
        # amplitud 1e-4 antes del inicio y 3e-2 después (plumas: 0.1 a 0.2). T sigue en P1.
        self.V = fem.functionspace(msh, ("Lagrange", grado_u, (2,)))
        self.V1 = fem.functionspace(msh, ("Lagrange", 1, (2,)))   # solo para escribir u en XDMF
        self.u_sal = fem.Function(self.V1, name="u")
        self.Q = fem.functionspace(msh, ("Lagrange", 1))
        V, Q = self.V, self.Q
        self.u_n, self.u_s = fem.Function(V, name="u"), fem.Function(V)
        # IPCS (18-nov): p_n es la presión acumulada; phi el incremento de cada paso
        self.p_n, self.phi = fem.Function(Q, name="p"), fem.Function(Q)
        self.T_n, self.T = fem.Function(Q, name="T"), fem.Function(Q)
        self.dt = fem.Constant(msh, PETSc.ScalarType(dt))
        nu = Pr / Ra
        kap = 1.0 / Ra
        x = ufl.SpatialCoordinate(msh)
        zhat = ufl.as_vector((0.0, 1.0))

        # bordes
        fdim = 1
        msh.topology.create_connectivity(fdim, 2)
        todo = mesh.locate_entities_boundary(msh, fdim, lambda X: np.full(X.shape[1], True))
        arriba = mesh.locate_entities_boundary(msh, fdim, lambda X: np.isclose(X[1], 0.0))
        abajo = mesh.locate_entities_boundary(msh, fdim, lambda X: np.isclose(X[1], H))
        self.Lx = msh.comm.allreduce(msh.geometry.x[:, 0].max(), op=MPI.MAX)
        if borde == "noslip":
            cero = fem.Function(V)
            self.bcs_u = [fem.dirichletbc(cero, fem.locate_dofs_topological(V, fdim, todo))]
        else:
            # free-slip (03-dic): solo la velocidad normal es cero. La
            # condición tangencial (sin esfuerzo) es la natural de la forma nu grad u : grad v, que
            # deja du_t/dn = 0; en paredes planas con u_n = 0 en toda la pared equivale a
            # esfuerzo tangencial nulo, porque du_n/dt = 0 a lo largo de ella.
            Lx = self.Lx
            costados = mesh.locate_entities_boundary(
                msh, fdim, lambda X: np.isclose(X[0], 0.0) | np.isclose(X[0], Lx))
            horizontales = np.union1d(arriba, abajo)
            self.bcs_u = [
                fem.dirichletbc(PETSc.ScalarType(0.0),
                                fem.locate_dofs_topological(V.sub(1), fdim, horizontales), V.sub(1)),
                fem.dirichletbc(PETSc.ScalarType(0.0),
                                fem.locate_dofs_topological(V.sub(0), fdim, costados), V.sub(0))]
        self.bcs_T = [fem.dirichletbc(PETSc.ScalarType(T_hielo),
                                      fem.locate_dofs_topological(Q, fdim, arriba), Q),
                      fem.dirichletbc(PETSc.ScalarType(T_fondo),
                                      fem.locate_dofs_topological(Q, fdim, abajo), Q)]

        u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
        p, q = ufl.TrialFunction(Q), ufl.TestFunction(Q)
        dt = self.dt
        # (1) tentativa
        # Advección semi-implícita (20-nov): (u_n.grad)u* en la matriz, en forma antisimétrica
        # (se suma (1/2)(div u_n) u*.v, Temam), así el término convectivo no aporta energía aunque
        # div u_n no sea exactamente cero. Con la advección explícita (u_n.grad)u_n, Euler hacia
        # adelante equivale a una viscosidad numérica NEGATIVA de -|u|^2 dt / 2: es estable solo si
        # dt < 2 nu / |u|^2, que el CFL no garantiza. La corrida out_ref_graduada divergió así en
        # t = 944 (pluma con |u| = 0.3, dt = 0.013: |u|^2 dt / 2 = 6e-4 contra nu = 5e-5).
        self.semi = adveccion == "semi"
        a1 = ufl.inner(u, v) * ufl.dx + dt * nu * ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
        if self.semi:
            a1 += dt * (ufl.inner(ufl.dot(self.u_n, ufl.nabla_grad(u)), v)
                        + 0.5 * ufl.div(self.u_n) * ufl.inner(u, v)) * ufl.dx
        self.a1 = fem.form(a1)
        # Flotación reducida: -(T^2 - Tb(z)^2). La parte -Tb(z)^2 z_hat es el gradiente de una
        # función de z y la absorbe la presión. Sin restarla, Chorin falla: su presión cumple
        # dp/dn = 0 en los bordes, y el equilibrio hidrostático necesita dp/dz = -T^2 ahí (la
        # prueba del estado base generaba flujo espurio de orden 10). Basta con que Tb dependa
        # solo de z.
        # 18-nov: Tb ya no es el perfil inicial sino el promedio horizontal ACTUAL de T (se
        # actualiza con actualizar_media). Con el perfil inicial, al calentar quedaba una parte
        # -T(z)^2 que la presión discreta absorbe solo en parte; el resto entraba a la velocidad en
        # cada paso y se acumulaba (tablero bajo el hielo con P1/P1, peor con P2/P1). -Tb(z)^2 z_hat
        # es un gradiente exacto y no cambia la física. Si T solo depende de z, T_n = Tb en los
        # nodos y la flotación es exactamente cero: el estado 1D se conserva sin flujo.
        self.Tb = fem.Function(Q)
        self.Tb.interpolate(lambda X: perfil_inicial(X[1], H, T_hielo, T_fondo))
        self.H = H
        self._muestreo = None
        L1 = (ufl.inner(self.u_n, v) * ufl.dx
              - dt * (self.T_n**2 - self.Tb**2) * ufl.inner(zhat, v) * ufl.dx
              - dt * ufl.inner(ufl.grad(self.p_n), v) * ufl.dx)
        if not self.semi:
            L1 -= dt * ufl.inner(ufl.dot(self.u_n, ufl.nabla_grad(self.u_n)), v) * ufl.dx
        self.L1 = fem.form(L1)
        # (2) incremento de presión, Neumann puro. Corrección del 18-nov: con Chorin NO incremental
        # (p desde cero cada paso, dp/dn = 0) el equilibrio hidrostático de un perfil que cambia
        # con el tiempo no se puede representar, y la flotación reducida solo lo arreglaba para el
        # perfil inicial: al calentar aparecía flujo espurio pegado a las paredes, con el perfil
        # medio estable y la divergencia creciendo. En IPCS la parte hidrostática se acumula en p_n
        # y solo el incremento phi cumple dphi/dn = 0, que en el equilibrio es consistente.
        self.a2 = fem.form(ufl.inner(ufl.grad(p), ufl.grad(q)) * ufl.dx)
        self.L2 = fem.form(-(1.0 / dt) * ufl.div(self.u_s) * q * ufl.dx)
        # (3) proyección
        self.a3 = fem.form(ufl.inner(u, v) * ufl.dx)
        self.L3 = fem.form(ufl.inner(self.u_s, v) * ufl.dx - dt * ufl.inner(ufl.grad(self.phi), v) * ufl.dx)
        # (4) temperatura con SUPG (rbd.py); la fuente lleva signo menos (ver docstring)
        Tt, s = ufl.TrialFunction(Q), ufl.TestFunction(Q)
        w = self.u_n
        fuente = -kap * sigma * ufl.exp(-x[1])
        F = ((Tt - self.T_n) / dt * s + ufl.dot(w, ufl.grad(Tt)) * s
             + kap * ufl.dot(ufl.grad(Tt), ufl.grad(s)) - fuente * s) * ufl.dx
        h = ufl.CellDiameter(msh)
        rap = ufl.sqrt(ufl.dot(w, w) + 1e-14)
        tau = ((2.0 / dt)**2 + (2.0 * rap / h)**2 + 9.0 * (4.0 * kap / h**2)**2)**-0.5
        res = (Tt - self.T_n) / dt + ufl.dot(w, ufl.grad(Tt)) - fuente
        F += tau * ufl.dot(w, ufl.grad(s)) * res * ufl.dx
        self.a4, self.L4 = fem.form(ufl.lhs(F)), fem.form(ufl.rhs(F))

        self.A1 = fpetsc.assemble_matrix(self.a1, bcs=self.bcs_u); self.A1.assemble()
        self.A2 = fpetsc.assemble_matrix(self.a2); self.A2.assemble()
        self.A3 = fpetsc.assemble_matrix(self.a3, bcs=self.bcs_u); self.A3.assemble()
        ns = PETSc.NullSpace().create(constant=True, comm=msh.comm)
        self.A2.setNullSpace(ns)
        self.ns = ns
        self.b1, self.b2 = fpetsc.create_vector(V), fpetsc.create_vector(Q)
        self.b3, self.b4 = fpetsc.create_vector(V), fpetsc.create_vector(Q)
        # con la advección en la matriz A1 deja de ser simétrica: GMRES en vez de CG
        self.k1 = self._ksp(self.A1, "gmres" if self.semi else "cg", "jacobi")
        self.k2 = self._ksp(self.A2, "cg", "hypre")
        self.k3 = self._ksp(self.A3, "cg", "jacobi")
        self.k4 = PETSc.KSP().create(msh.comm)
        self.k4.setType("preonly"); self.k4.getPC().setType("lu")

        # diagnósticos
        self.f_flujo = fem.form(ufl.dot(w, zhat) * (self.T_n) * ufl.dx)
        self.f_ener = fem.form(0.5 * ufl.dot(w, w) * ufl.dx)
        self.f_div = fem.form(ufl.div(w)**2 * ufl.dx)
        # flujo hacia el hielo (03-dic): integral de -dT*/dz sobre z = 0 (z es la 2a coordenada);
        # dividido por Lx da F_0 de nusselt.py. Con T en P1 es el gradiente de la primera fila de
        # celdas (primer orden); nusselt.py lo calcula con tres filas como control.
        en_hielo = ufl.conditional(ufl.lt(x[1], 1e-9), 1.0, 0.0)
        self.f_hielo = fem.form(-en_hielo * ufl.grad(self.T_n)[1] * ufl.ds)
        n_loc = msh.topology.index_map(2).size_local
        # con P2 la distancia entre nodos es h/2: es la que entra en la condición CFL
        self.h_min = (1.0 / grado_u) * msh.comm.allreduce(msh.h(2, np.arange(n_loc, dtype=np.int32)).min(), op=MPI.MIN)
        self.n_celdas = msh.topology.index_map(2).size_global
        # CFL local (19-nov): max por celda de |u| / (altura mínima / grado). La altura mínima
        # 2*área/diámetro es ~ min(dx, dz) también en celdas aplanadas bajo el hielo. Con el CFL
        # global (max|u| / h_min) la velocidad de las plumas del interior se dividía por la celda
        # más chica, que está bajo el hielo donde el agua casi no se mueve.
        D0 = fem.functionspace(msh, ("DG", 0))
        self.courant = fem.Function(D0)
        altura = 2.0 * ufl.CellVolume(msh) / ufl.CellDiameter(msh) / grado_u
        self._e_courant = fem.Expression(ufl.sqrt(ufl.dot(w, w)) / altura,
                                         D0.element.interpolation_points)

    def courant_max(self):
        self.courant.interpolate(self._e_courant)
        n_loc = self.msh.topology.index_map(2).size_local
        return self.msh.comm.allreduce(self.courant.x.array[:n_loc].max(), op=MPI.MAX)

    def _ksp(self, A, t, pc):
        k = PETSc.KSP().create(self.msh.comm)
        k.setOperators(A); k.setType(t); k.getPC().setType(pc); k.setTolerances(rtol=1e-8)
        return k

    def _rhs(self, b, L, a=None, bcs=None):
        with b.localForm() as loc:
            loc.set(0.0)
        fpetsc.assemble_vector(b, L)
        if bcs:
            fpetsc.apply_lifting(b, [a], [bcs])
        b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        if bcs:
            fpetsc.set_bc(b, bcs)

    def paso(self):
        self._rhs(self.b1, self.L1, self.a1, self.bcs_u)
        self.k1.solve(self.b1, self.u_s.x.petsc_vec); self.u_s.x.scatter_forward()
        self._rhs(self.b2, self.L2)
        self.ns.remove(self.b2)
        self.k2.solve(self.b2, self.phi.x.petsc_vec); self.phi.x.scatter_forward()
        self._rhs(self.b3, self.L3, self.a3, self.bcs_u)
        self.k3.solve(self.b3, self.u_n.x.petsc_vec); self.u_n.x.scatter_forward()
        self.p_n.x.array[:] += self.phi.x.array
        A4 = fpetsc.assemble_matrix(self.a4, bcs=self.bcs_T); A4.assemble()
        self.k4.setOperators(A4)
        self._rhs(self.b4, self.L4, self.a4, self.bcs_T)
        self.k4.solve(self.b4, self.T.x.petsc_vec); self.T.x.scatter_forward()
        A4.destroy()
        self.T_n.x.array[:] = self.T.x.array

    def actualizar_media(self, Lx, nz=801, nxs=100):
        """Tb(z) = promedio horizontal de T_n, evaluado en una grilla fija (las celdas de los
        puntos se buscan una sola vez por malla) e interpolado en z a los nodos de T."""
        if self._muestreo is None:
            z = np.linspace(0.0, self.H, nz)
            x = (np.arange(nxs) + 0.5) * Lx / nxs
            X, Z = np.meshgrid(x, np.clip(z, 1e-9, self.H - 1e-9))
            pts = np.zeros((X.size, 3)); pts[:, 0], pts[:, 1] = X.ravel(), Z.ravel()
            arbol = geometry.bb_tree(self.msh, self.msh.topology.dim)
            choc = geometry.compute_colliding_cells(
                self.msh, geometry.compute_collisions_points(arbol, pts), pts)
            celdas = np.array([choc.links(i)[0] for i in range(len(pts))], dtype=np.int32)
            zdof = self.Q.tabulate_dof_coordinates()[:, 1]
            self._muestreo = (z, pts, celdas, zdof, nz, nxs)
        z, pts, celdas, zdof, nz, nxs = self._muestreo
        media = self.T_n.eval(pts, celdas)[:, 0].reshape(nz, nxs).mean(axis=1)
        self.Tb.x.array[:] = np.interp(zdof, z, media)
        self.Tb.x.scatter_forward()

    def destruir(self):
        """Libera los objetos PETSc. Sin esto, cada remallado deja vivos solvers, matrices y
        comunicadores MPI, y a los ~500 remallados MPI se queda sin comunicadores (18-nov,
        corrida H = 5: 'Too many communicators')."""
        for k in (self.k1, self.k2, self.k3, self.k4):
            k.destroy()
        for o in (self.A1, self.A2, self.A3, self.b1, self.b2, self.b3, self.b4, self.ns):
            o.destroy()

    def suma(self, f):
        return self.msh.comm.allreduce(fem.assemble_scalar(f), op=MPI.SUM)

    def umax(self):
        uu = self.u_n.x.array.reshape(-1, 2)
        return self.msh.comm.allreduce(np.hypot(uu[:, 0], uu[:, 1]).max(), op=MPI.MAX)


# ------------------------------------------------------------------ perfiles horizontales
def perfiles(pb, Lx, H, nz=401, nxs=200):
    """Promedios horizontales en una grilla regular (para medir las regiones δ, P_c, Z_d, T_c):
    T medio, w_rms = sqrt(<w^2>) y flujo <w T>. Se evalúa en puntos y no se integra porque la malla
    adaptativa cambia; en serie (un proceso). Los puntos de los bordes se corren 1e-9 hacia adentro."""
    z = np.linspace(0.0, H, nz)
    x = (np.arange(nxs) + 0.5) * Lx / nxs
    X, Z = np.meshgrid(x, np.clip(z, 1e-9, H - 1e-9))
    pts = np.zeros((X.size, 3))
    pts[:, 0], pts[:, 1] = X.ravel(), Z.ravel()
    arbol = geometry.bb_tree(pb.msh, pb.msh.topology.dim)
    cand = geometry.compute_collisions_points(arbol, pts)
    choc = geometry.compute_colliding_cells(pb.msh, cand, pts)
    celdas = np.array([choc.links(i)[0] for i in range(len(pts))], dtype=np.int32)
    T = pb.T_n.eval(pts, celdas)[:, 0].reshape(nz, nxs)
    w = pb.u_n.eval(pts, celdas)[:, 1].reshape(nz, nxs)
    return z, T.mean(axis=1), np.sqrt((w**2).mean(axis=1)), (w * T).mean(axis=1)


def cargar_foto(pb, archivo):
    """Reinicio (28-nov, la corrida out_pura se cortó al apagarse el PC): pone T y u de una foto
    exportada a npz por `ondas_reinicio.py exportar` (Python de Windows, que tiene h5py). La malla debe
    ser la misma de la corrida; los nodos se emparejan por coordenadas. u viene en P1 (lo que guarda
    el XDMF) y se interpola a P2; p_n = 0. Esto deja un transitorio de pocos pasos (probado el 20-nov
    y en el reinicio de out_ondas). Devuelve el tiempo de la foto."""
    d = np.load(archivo)
    orden = {(round(x, 7), round(z, 7)): i for i, (x, z) in enumerate(d["X"])}
    idx = lambda P: [orden[(round(x, 7), round(z, 7))] for x, z in P[:, :2]]
    pb.T_n.x.array[:] = d["T"][idx(pb.Q.tabulate_dof_coordinates())]
    pb.u_sal.x.array[:] = d["u"][idx(pb.V1.tabulate_dof_coordinates())].ravel()
    pb.u_n.interpolate(pb.u_sal)
    return float(d["t"])


# ------------------------------------------------------------------ simulación
def simular(Ra, sigma, Pr=10.0, dT=3.0, Lx=4.0, H=2.0, nx=40, niveles=2, fraccion=0.3,
            cada_remallado=50, t_final=50.0, cfl=0.3, dt_max=0.05, ruido=1e-3, semilla=0,
            adaptativa=False, cada_foto=1.0, salida="out_hielo", log=print, grado_u=2,
            media_actual=True, ny=None, razon=1.0, adveccion="semi", reinicio=None, T_fondo=1.0,
            inicial="lineal", borde="noslip", dz_hielo=None):
    """grado_u: 2 = Taylor-Hood P2/P1, 1 = P1/P1. media_actual: restar a la flotación el promedio
    horizontal actual de T (True) o el perfil inicial (False, versión anterior al 18-nov).
    reinicio: número de foto de `salida` desde la que se sigue (necesita foto_XXXX.npz, ver
    cargar_foto); serie.npy y perfiles.npz se recortan a ese instante y se continúan.
    T_fondo: T adimensional del borde de abajo (ver perfil_inicial).
    inicial (03-dic): "lineal" (perfil conductivo sin fuente, corridas hasta el 29-nov) o "Ts"
    (estado conductivo-radiativo, nusselt.T_s_star). Con "Ts" el ruido va
    localizado en δ, donde nace la inestabilidad (ruido pequeño y localizado).
    borde: "noslip" o "libre" (free-slip)."""
    comm = MPI.COMM_WORLD
    T_hielo = TC / dT
    base = malla_base(Lx, H, nx, comm, ny=ny, razon=razon, dz_hielo=dz_hielo)

    # estado inicial en la malla base: perfil sin fuente + ruido suave (como rbd.py)
    Q0 = fem.functionspace(base, ("Lagrange", 1))
    T0 = fem.Function(Q0)
    rng = np.random.default_rng(semilla)
    a = rng.standard_normal(24) / np.sqrt(24)

    if inicial == "Ts":
        eps = nusselt.epsilon_s(sigma, T_hielo - T_fondo)
        perfil = lambda z: nusselt.T_s_star(z, sigma, T_hielo, T_fondo)
        forma = lambda z: np.exp(-((z - eps) / (0.5 * eps))**2)
    else:
        perfil = lambda z: perfil_inicial(z, H, T_hielo, T_fondo)
        forma = lambda z: np.sin(np.pi * z / H)

    def cond_inicial(X):
        z = X[1]
        pert = sum(a[n - 1] * np.cos(n * np.pi * X[0] / Lx) for n in range(1, 25))
        return perfil(z) + ruido * forma(z) * pert
    T0.interpolate(cond_inicial)

    def nueva_malla(T_ref):
        return refinar(base, T_ref, niveles, fraccion) if adaptativa else base

    msh = nueva_malla(T0)
    pb = Problema(msh, Ra, Pr, sigma, T_hielo, H, dt_max, grado_u, adveccion, T_fondo, borde)
    # la condición inicial se interpola EXACTA en la malla final; pasarla desde la malla base
    # gruesa deja un error de interpolación que ya es una flotación espuria
    pb.T_n.interpolate(cond_inicial)

    Path(salida).mkdir(exist_ok=True)
    serie = []
    perf_t, perf_T, perf_w, perf_f = [], [], [], []

    def guardar_perfiles():
        z = np.linspace(0.0, H, len(perf_T[0]))
        np.savez(f"{salida}/perfiles.npz", t=np.array(perf_t), z=z, T=np.array(perf_T),
                 wrms=np.array(perf_w), wT=np.array(perf_f), T0=perfil(z),
                 Ra=Ra, sigma=sigma, Pr=Pr, dT=dT, H=H, Lx=Lx, T_fondo=T_fondo,
                 inicial=inicial, borde=borde)
    t, paso, prox_foto, n_foto = 0.0, 0, 0.0, 0
    if reinicio is not None:
        t = cargar_foto(pb, f"{salida}/foto_{reinicio:04d}.npz")
        n_foto, prox_foto = reinicio + 1, t + cada_foto
        serie = [tuple(f) for f in np.load(f"{salida}/serie.npy") if f[0] <= t + 1e-9]
        P = np.load(f"{salida}/perfiles.npz")
        m = P["t"] <= t + 1e-9
        perf_t, perf_T = list(P["t"][m]), list(P["T"][m])
        perf_w, perf_f = list(P["wrms"][m]), list(P["wT"][m])
        log(f"reinicio desde la foto {reinicio}, t = {t:.3f}")
    reloj = time.perf_counter()
    while t < t_final - 1e-12:
        if adaptativa and paso > 0 and paso % cada_remallado == 0:
            msh = nueva_malla(pb.T_n)
            nuevo = Problema(msh, Ra, Pr, sigma, T_hielo, H, float(pb.dt.value), grado_u, adveccion, T_fondo,
                             borde)
            interpolar(nuevo.T_n, pb.T_n)
            interpolar(nuevo.u_n, pb.u_n)
            interpolar(nuevo.p_n, pb.p_n)
            pb.destruir()
            pb = nuevo
            gc.collect()
        dt = min(dt_max, cfl / max(pb.courant_max(), 1e-12), t_final - t)
        pb.dt.value = dt
        # A1 depende de dt: se reensambla si cambia (barato frente a remallar)
        pb.A1.zeroEntries(); fpetsc.assemble_matrix(pb.A1, pb.a1, bcs=pb.bcs_u); pb.A1.assemble()
        if media_actual:
            pb.actualizar_media(Lx)
        pb.paso()
        t += dt
        paso += 1
        if paso % 10 == 0 or t >= t_final - 1e-12:
            ener = pb.suma(pb.f_ener)
            flujo = pb.suma(pb.f_flujo)
            div = np.sqrt(pb.suma(pb.f_div))
            # columna 6 (03-dic): F_0, flujo medio hacia el hielo (nusselt.py)
            serie.append((t, ener, flujo, div, pb.umax(), pb.n_celdas, pb.suma(pb.f_hielo) / Lx))
            if not np.isfinite(ener) or ener > 1e6:
                log(f"divergió en t = {t:.3f}")
                break
        if t >= prox_foto - 1e-12:
            pb.T_n.name = "T"
            pb.u_sal.interpolate(pb.u_n)       # XDMF exige el grado de la malla (P1)
            with io.XDMFFile(comm, f"{salida}/campos_{n_foto:04d}.xdmf", "w") as f:
                f.write_mesh(pb.msh)
                f.write_function(pb.T_n, t)
                f.write_function(pb.u_sal, t)
            zp, Tm, wr, fl = perfiles(pb, Lx, H)
            perf_t.append(t); perf_T.append(Tm); perf_w.append(wr); perf_f.append(fl)
            guardar_perfiles()        # en cada foto: si la corrida se cae, no se pierden
            np.save(f"{salida}/serie.npy", np.array(serie))
            n_foto += 1
            prox_foto += cada_foto
        if paso % 200 == 0:
            log(f"paso {paso}  t = {t:.3f}  dt = {dt:.2e}  celdas = {pb.n_celdas}  "
                f"E_k = {serie[-1][1]:.3e}  {time.perf_counter() - reloj:.0f} s")
    serie = np.array(serie)
    np.save(f"{salida}/serie.npy", serie)
    if perf_t:
        guardar_perfiles()
    return pb, serie


ADAPT = False


def prueba_base(log=print):
    """Verificación: con sigma = 0 y sin ruido, el perfil lineal es solución exacta con u = 0 (la
    flotación -T^2 solo depende de z y la equilibra la presión). La energía cinética debe quedar en
    el nivel del redondeo y T no debe moverse del perfil."""
    Ra, sigma, H, dT = 2e5, 0.0, 2.0, 3.0
    pb, serie = simular(Ra, sigma, H=H, dT=dT, ruido=0.0, t_final=2.0, adaptativa=ADAPT,
                        salida="out_prueba_base", log=log)
    Q = pb.Q
    Tb = fem.Function(Q)
    Tb.interpolate(lambda X: perfil_inicial(X[1], H, TC / dT))
    err = np.sqrt(pb.suma(fem.form((pb.T_n - Tb)**2 * ufl.dx)))
    log(f"prueba del estado base: E_k final = {serie[-1, 1]:.2e}, max|u| = {serie[-1, 4]:.2e}, "
        f"||T - T_base|| = {err:.2e}, celdas = {pb.n_celdas}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--prueba-base", action="store_true")
    ap.add_argument("--Ra", type=float, default=2e5)
    ap.add_argument("--sigma", type=float, default=30.0)
    ap.add_argument("--Pr", type=float, default=10.0)
    ap.add_argument("--H", type=float, default=2.0)
    ap.add_argument("--Lx", type=float, default=4.0)
    ap.add_argument("--t-final", type=float, default=50.0)
    ap.add_argument("--nx", type=int, default=40)
    ap.add_argument("--niveles", type=int, default=2)
    ap.add_argument("--adaptativa", action="store_true",
                    help="malla adaptativa por bisección (descartada el 19-nov)")
    ap.add_argument("--ny", type=int, default=None, help="filas en z (por defecto nx H/Lx)")
    ap.add_argument("--razon", type=float, default=1.0,
                    help="graduación en z: dz_fondo/dz_hielo (1 = uniforme)")
    ap.add_argument("--dz-hielo", type=float, default=None,
                    help="dz bajo el hielo; con esto razon pasa a ser el tope dz_max/dz_hielo (filas_con_tope)")
    ap.add_argument("--p1", action="store_true", help="P1/P1 en vez de Taylor-Hood (comparación)")
    ap.add_argument("--adveccion-explicita", action="store_true",
                    help="advección explícita en el paso tentativo (antes del 20-nov; diverge)")
    ap.add_argument("--dt-max", type=float, default=0.05)
    ap.add_argument("--salida", default="out_hielo")
    ap.add_argument("--cada-foto", type=float, default=1.0, help="intervalo entre fotos y perfiles")
    ap.add_argument("--ruido", type=float, default=1e-5,
                    help="amplitud del ruido inicial en T (1e-3 dejaba un transitorio w ~ 1e-3)")
    ap.add_argument("--cada-remallado", type=int, default=50)
    ap.add_argument("--semilla", type=int, default=0)
    ap.add_argument("--inicial", choices=("lineal", "Ts"), default="lineal",
                    help="condición inicial: perfil lineal sin fuente o el estado conductivo-radiativo T_s")
    ap.add_argument("--borde", choices=("noslip", "libre"), default="noslip",
                    help="velocidad en las paredes: no-slip o free-slip")
    ap.add_argument("--T-fondo", type=float, default=1.0,
                    help="T adimensional abajo: 1 = 1 °C (caso base), 0 = 3.98 °C (máximo de densidad)")
    ap.add_argument("--reiniciar", type=int, default=None,
                    help="seguir desde la foto N de --salida (antes: ondas_reinicio.py exportar)")
    a = ap.parse_args()
    if a.prueba_base:
        prueba_base()
    else:
        simular(a.Ra, a.sigma, a.Pr, H=a.H, Lx=a.Lx, nx=a.nx, niveles=a.niveles,
                t_final=a.t_final, adaptativa=a.adaptativa, dt_max=a.dt_max, salida=a.salida,
                ny=a.ny, razon=a.razon, grado_u=1 if a.p1 else 2,
                cada_foto=a.cada_foto, ruido=a.ruido, cada_remallado=a.cada_remallado, semilla=a.semilla,
                adveccion="explicita" if a.adveccion_explicita else "semi", reinicio=a.reiniciar, T_fondo=a.T_fondo,
                inicial=a.inicial, borde=a.borde, dz_hielo=a.dz_hielo)
