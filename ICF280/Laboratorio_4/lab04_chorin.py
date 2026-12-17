"""Lab 04: metodo de Chorin para Navier-Stokes incompresible.

Los tres pasos de la proyeccion, con u^n en el termino convectivo (explicito) y
el viscoso implicito en el paso tentativo:

  1) velocidad tentativa   (u* - u^n)/dt + (u^n . grad)u^n = nu lap(u*)
  2) Poisson de presion    lap(p^{n+1}) = div(u*)/dt
  3) proyeccion            u^{n+1} = u* - dt grad(p^{n+1})

Las tres matrices no cambian entre pasos de tiempo, asi que se ensamblan UNA vez
y en el bucle solo se rearman los lados derechos. Con ~19000 pasos eso es la
diferencia entre minutos y horas.

Uso (requiere dolfinx 0.10 o posterior):

    python lab04_chorin.py --prueba              # fase A: malla gruesa, corto
    mpirun -n 4 python lab04_chorin.py           # corrida de produccion
    mpirun -n 4 python lab04_chorin.py --pasos 4000 --lc 0.02

Escribe out_lab04/campos.xdmf con la vorticidad en los instantes de salida. Los
frames PNG los hace despues lab04_frames.py, en serie: asi se puede cambiar el
colormap sin recalcular.
"""

import os

# Un hilo por proceso, fijado ANTES de importar numpy y PETSc, que leen la
# variable al cargarse. Por omision PETSc/hypre levantan 10 hilos OpenMP en
# esta CPU de 4 nucleos y eso es MAS LENTO. Medido el 23-sep con 300 pasos:
#     lc = 0.02:  10 hilos 28.9 ms/paso,  1 hilo 18.8
#     lc = 0.01:  10 hilos 104.6 ms/paso, 1 hilo 70.3, 4 hilos 80.2
# Ademas, con un hilo por corrida se pueden correr varias a la vez, una por
# nucleo. setdefault deja cambiarlo desde afuera si alguna vez hace falta.
os.environ.setdefault("OMP_NUM_THREADS", "1")

import argparse
import time
from pathlib import Path

import numpy as np

from mpi4py import MPI
from petsc4py import PETSc

import ufl
from dolfinx import fem, io
from dolfinx.fem import petsc as fpetsc

import lab04_modelo as mod


def crear_solver(A, tipo_ksp, tipo_pc, comm, rtol):
    ksp = PETSc.KSP().create(comm)
    ksp.setOperators(A)
    ksp.setType(tipo_ksp)
    ksp.getPC().setType(tipo_pc)
    ksp.setTolerances(rtol=rtol)
    return ksp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prueba", action="store_true",
                    help="fase A: malla gruesa y pocos pasos, para verificar y medir")
    ap.add_argument("--pasos", type=int, default=None)
    ap.add_argument("--lc", type=float, default=None, help="tamano de celda en el ala")
    ap.add_argument("--grado-u", type=int, default=1,
                    help="1 = P1/P1 (2.8x mas rapido, medido), 2 = Taylor-Hood")
    ap.add_argument("--rtol", type=float, default=1.0e-5,
                    help="tolerancia de los KSP; 1e-5 basta porque Chorin es O(dt) ~ 1e-3")
    ap.add_argument("--alfa", type=float, default=None,
                    help="angulo de ataque en grados; por omision el del modulo")
    ap.add_argument("--altura", type=float, default=None,
                    help="altura del cuarto de cuerda; por omision la del modulo")
    ap.add_argument("--dt-salida", type=float, default=0.10,
                    help="intervalo de tiempo entre frames guardados")
    ap.add_argument("--cfl", type=float, default=None,
                    help="numero de Courant que fija dt; por omision el del modulo."
                         " Para la convergencia en dt se baja a 0.1 y 0.05")
    ap.add_argument("--t-final", type=float, default=None,
                    help="tiempo final en c/U; si se da, manda sobre --pasos. Sirve"
                         " para comparar mallas, porque cada una tiene su propio dt")
    # parse_known_args y no parse_args: asi las opciones de PETSc, como
    # -no_signal_handler, pasan de largo. petsc4py las lee de sys.argv al
    # importarse, antes de que corra argparse.
    args, _ = ap.parse_known_args()

    comm = MPI.COMM_WORLD
    jefe = comm.rank == 0

    # Los overrides se escriben en el modulo ANTES de construir la malla, para
    # que la geometria, las condiciones y la caja de la estela salgan todas
    # consistentes con el mismo alfa y la misma altura.
    if args.alfa is not None:
        mod.ALFA = args.alfa
    if args.altura is not None:
        mod.ALTURA = args.altura
        mod.CAJA_ESTELA = (-1.0, 12.0, mod.ALTURA - 1.5, mod.ALTURA + 1.5)

    lc = args.lc if args.lc is not None else (0.020 if args.prueba else mod.LC_ALA)

    def log(*a):
        if jefe:
            print(*a, flush=True)

    # ================================================ malla y espacios
    t0 = time.time()
    md = mod.construir_malla(lc_ala=lc, lc_estela=4 * lc, comm=comm)
    malla, tags, grupos = md.mesh, md.facet_tags, md.physical_groups

    # VERIFICACION DE LA GEOMETRIA, antes de gastar una sola hora de computo.
    # Se mide el angulo y la altura en los nodos de la malla, sin pasar por
    # colocar(). Este chequeo no existia el 10-sep, y por eso las corridas
    # pedidas a 20 grados salieron a 12 sin que nada avisara.
    alfa_med, cuarto, cuerda_med = mod.medir_geometria(malla, tags, grupos, comm)
    if jefe:
        print(f"geometria MEDIDA en la malla: alfa = {alfa_med:.2f} deg "
              f"(pedido {mod.ALFA}), cuarto de cuerda en y = {cuarto[1]:.3f} "
              f"(pedido {mod.ALTURA}), cuerda = {cuerda_med:.4f}", flush=True)
    if abs(alfa_med - mod.ALFA) > 1.0 or abs(cuarto[1] - mod.ALTURA) > 0.05:
        raise SystemExit("ABORTADO: la geometria de la malla no corresponde a lo pedido")
    V, Q = mod.espacios(malla, grado_u=args.grado_u)
    bcs_u, bcs_p, dofs_ala = mod.condiciones(malla, tags, grupos, V, Q)
    u_n, p_n = mod.inicial(V, Q)

    n_celdas = malla.topology.index_map(2).size_global
    n_u = V.dofmap.index_map.size_global * V.dofmap.index_map_bs
    n_p = Q.dofmap.index_map.size_global

    # dt por CFL, con el h_min real de esta malla
    from dolfinx.cpp.mesh import h as altura_celda
    nloc = malla.topology.index_map(2).size_local
    h_loc = altura_celda(malla._cpp_object, 2, np.arange(nloc, dtype=np.int32))
    h_min = comm.allreduce(h_loc.min(), op=MPI.MIN)
    if args.cfl is not None:
        mod.CFL = args.cfl
    dt_val = mod.CFL * h_min / mod.U_MAX

    pasos = args.pasos if args.pasos is not None else (300 if args.prueba else 19400)
    if args.t_final is not None:
        pasos = int(np.ceil(args.t_final / dt_val))

    log("=" * 66)
    log(f"CHORIN   rangos = {comm.size}   {'PRUEBA' if args.prueba else 'PRODUCCION'}")
    log("=" * 66)
    log(f"malla: {n_celdas} celdas, lc_ala = {lc}, h_min = {h_min:.5f}")
    log(f"geometria: alfa = {mod.ALFA} deg, h = {mod.ALTURA} c")
    log(f"espacios: P{args.grado_u} velocidad ({n_u} dofs) + P1 presion ({n_p} dofs)")
    log(f"Re = {mod.RE:.0f}, nu = {mod.NU:.2e}, rtol = {args.rtol:.0e}")
    log(f"dt = {dt_val:.3e} por CFL {mod.CFL} con |u|max supuesto {mod.U_MAX}")
    log(f"pasos = {pasos}  ->  t_final = {pasos*dt_val:.2f} c/U")
    log(f"malla lista en {time.time()-t0:.1f} s")
    log("")

    # ================================================ formas
    dt = fem.Constant(malla, PETSc.ScalarType(dt_val))
    nu = fem.Constant(malla, PETSc.ScalarType(mod.NU))

    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    p, q = ufl.TrialFunction(Q), ufl.TestFunction(Q)
    u_s = fem.Function(V)          # la velocidad tentativa u*
    p_1 = fem.Function(Q)          # p^{n+1}

    # (1) tentativa: masa + dt*nu*rigidez, con la conveccion al lado derecho
    a1 = fem.form(ufl.inner(u, v) * ufl.dx
                  + dt * nu * ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx)
    L1 = fem.form(ufl.inner(u_n, v) * ufl.dx
                  - dt * ufl.inner(ufl.dot(u_n, ufl.nabla_grad(u_n)), v) * ufl.dx)

    # (2) Poisson de presion
    a2 = fem.form(ufl.inner(ufl.grad(p), ufl.grad(q)) * ufl.dx)
    L2 = fem.form(-(1.0 / dt) * ufl.inner(ufl.div(u_s), q) * ufl.dx)

    # (3) proyeccion: solo la matriz de masa
    a3 = fem.form(ufl.inner(u, v) * ufl.dx)
    L3 = fem.form(ufl.inner(u_s, v) * ufl.dx
                  - dt * ufl.inner(ufl.grad(p_1), v) * ufl.dx)

    A1 = fpetsc.assemble_matrix(a1, bcs=bcs_u); A1.assemble()
    A2 = fpetsc.assemble_matrix(a2, bcs=bcs_p); A2.assemble()
    A3 = fpetsc.assemble_matrix(a3); A3.assemble()

    b1 = fpetsc.create_vector(V)
    b2 = fpetsc.create_vector(Q)
    b3 = fpetsc.create_vector(V)

    # A1 esta dominada por la masa (dt*nu = 5e-6), asi que CG + jacobi vuela.
    # A2 es un laplaciano: hypre BoomerAMG. A3 es masa pura.
    ksp1 = crear_solver(A1, "cg", "jacobi", comm, args.rtol)
    ksp2 = crear_solver(A2, "cg", "hypre", comm, args.rtol)
    ksp3 = crear_solver(A3, "cg", "jacobi", comm, args.rtol)

    # Residuo DEBIL de la incompresibilidad: integral(div(u) q) dx para q en Q.
    # Esta es la medida correcta en un metodo de proyeccion. La norma L2 puntual
    # de div(u) NO tiende a cero: la proyeccion solo anula la componente de
    # div(u) que ve el espacio de presion, y con P2/P1 queda un resto.
    q_te = ufl.TestFunction(Q)
    form_div = fem.form(ufl.inner(ufl.div(u_n), q_te) * ufl.dx)
    b_div = fpetsc.create_vector(Q)

    def residuo_div():
        with b_div.localForm() as loc:
            loc.set(0.0)
        fpetsc.assemble_vector(b_div, form_div)
        b_div.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        return b_div.norm()

    # ================================================ C_L y C_D
    # Fuerza sobre el ala = integral de la traccion sobre Gamma_ala.
    # FacetNormal en el borde del agujero apunta AFUERA del fluido, o sea hacia
    # dentro del ala, asi que la fuerza sobre el ala lleva signo menos.
    # Se separan la parte de presion y la viscosa: con P1 el gradiente es
    # constante por celda, asi que la viscosa es la menos precisa, y conviene
    # saber cuanto pesa.
    nrm = ufl.FacetNormal(malla)
    ds_ala = ufl.Measure("ds", domain=malla, subdomain_data=tags,
                         subdomain_id=grupos["ala"].tag)
    trac_p = p_n * nrm
    trac_v = -nu * (ufl.grad(u_n) + ufl.grad(u_n).T) * nrm
    escala = 0.5 * mod.RHO * mod.U_ENT**2 * mod.CUERDA      # 1/2 rho U^2 c
    formas_f = {
        "px": fem.form(trac_p[0] / escala * ds_ala),
        "py": fem.form(trac_p[1] / escala * ds_ala),
        "vx": fem.form(trac_v[0] / escala * ds_ala),
        "vy": fem.form(trac_v[1] / escala * ds_ala),
    }

    def coeficientes():
        c = {k: comm.allreduce(fem.assemble_scalar(f), op=MPI.SUM)
             for k, f in formas_f.items()}
        return c["px"] + c["vx"], c["py"] + c["vy"], c["px"], c["vx"]

    # ================================================ balance de masa
    # Flujo por cada borde, integral(u . n) ds con n hacia afuera del fluido.
    # Lo que entra tiene que salir, asi que la suma de los cuatro tiene que dar
    # cero.
    #
    # Esto NO lo cumple el metodo por construccion. La proyeccion anula
    # integral(div(u) q) dx para las q del espacio de presion, pero q = 1 no
    # esta en ese espacio: la presion tiene Dirichlet en la salida y ahi q se
    # anula. Asi que el balance global es un chequeo independiente, no una
    # tautologia.
    ds_borde = ufl.Measure("ds", domain=malla, subdomain_data=tags)
    formas_flujo = {nom: fem.form(ufl.dot(u_n, nrm) * ds_borde(grupos[nom].tag))
                    for nom in ("entrada", "salida", "pared", "ala")}

    def flujos():
        return {k: comm.allreduce(fem.assemble_scalar(f), op=MPI.SUM)
                for k, f in formas_flujo.items()}

    # ================================================ vorticidad para la salida
    W = fem.functionspace(malla, ("Lagrange", 1))
    w_tr, w_te = ufl.TrialFunction(W), ufl.TestFunction(W)
    omega = fem.Function(W, name="omega")
    rot = u_n[1].dx(0) - u_n[0].dx(1)              # dv/dx - du/dy
    aw = fem.form(ufl.inner(w_tr, w_te) * ufl.dx)
    Lw = fem.form(ufl.inner(rot, w_te) * ufl.dx)
    Aw = fpetsc.assemble_matrix(aw); Aw.assemble()
    bw = fpetsc.create_vector(W)
    kspw = crear_solver(Aw, "cg", "jacobi", comm, args.rtol)

    salida = Path("out_lab04")
    if jefe:
        salida.mkdir(parents=True, exist_ok=True)
    comm.barrier()
    archivo = io.XDMFFile(comm, salida / "campos.xdmf", "w")
    archivo.write_mesh(malla)

    # Ademas del XDMF (que es para ParaView) se guardan los campos como .npy
    # planos, con la triangulacion una sola vez. Asi lab04_frames.py es numpy
    # puro: no necesita h5py ni la API de lectura de XDMF, y se puede volver a
    # renderizar con otro colormap sin recalcular nada.
    dir_datos = salida / "campos_npy"
    if jefe:
        dir_datos.mkdir(parents=True, exist_ok=True)
        from dolfinx import plot as dplot
        celdas_w, _, xs_w = dplot.vtk_mesh(W)
        np.savez_compressed(dir_datos / "malla.npz",
                            coords=xs_w[:, :2],
                            tri=celdas_w.reshape(-1, 4)[:, 1:],
                            contorno=np.column_stack(mod.colocar(*mod.naca4_simetrico())),
                            re=mod.RE, alfa=mod.ALFA, altura=mod.ALTURA,
                            x_ent=mod.X_ENT, x_sal=mod.X_SAL, h_canal=mod.H_CANAL)
    comm.barrier()
    tiempos = []

    def guardar(t):
        with bw.localForm() as loc:
            loc.set(0.0)
        fpetsc.assemble_vector(bw, Lw)
        bw.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        kspw.solve(bw, omega.x.petsc_vec)
        omega.x.scatter_forward()
        archivo.write_function(omega, t)
        if jefe and comm.size == 1:
            k = len(tiempos)
            np.save(dir_datos / f"omega_{k:04d}.npy",
                    omega.x.array[:len(omega.x.array)].astype(np.float32))
            tiempos.append(t)

    # ================================================ bucle
    t = 0.0
    prox_salida = 0.0
    n_frames = 0
    hist = []                      # (t, |u|max, residuo div, cfl)
    serie = []                     # (t, C_L, C_D, C_D presion, C_D viscoso)
    balance = []                   # (t, flujo entrada, salida, pared, ala)
    t_bucle = time.time()

    for paso in range(1, pasos + 1):
        # --- (1) velocidad tentativa
        with b1.localForm() as loc:
            loc.set(0.0)
        fpetsc.assemble_vector(b1, L1)
        fpetsc.apply_lifting(b1, [a1], [bcs_u])
        b1.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        fpetsc.set_bc(b1, bcs_u)
        ksp1.solve(b1, u_s.x.petsc_vec)
        u_s.x.scatter_forward()

        # --- (2) presion
        with b2.localForm() as loc:
            loc.set(0.0)
        fpetsc.assemble_vector(b2, L2)
        fpetsc.apply_lifting(b2, [a2], [bcs_p])
        b2.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        fpetsc.set_bc(b2, bcs_p)
        ksp2.solve(b2, p_1.x.petsc_vec)
        p_1.x.scatter_forward()

        # --- (3) proyeccion. Chorin puro: sin condiciones de borde aca.
        with b3.localForm() as loc:
            loc.set(0.0)
        fpetsc.assemble_vector(b3, L3)
        b3.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        ksp3.solve(b3, u_n.x.petsc_vec)
        u_n.x.scatter_forward()

        p_n.x.array[:] = p_1.x.array
        t += dt_val

        # --- diagnosticos, cada 25 pasos para no frenar el bucle
        # C_L y C_D en CADA paso: es la serie temporal de la que sale St por FFT,
        # y cuesta dos integrales de superficie sobre 200 facetas.
        cd, cl, cd_p, cd_v = coeficientes()
        serie.append((t, cl, cd, cd_p, cd_v))

        if paso % 50 == 0 or paso == 1:
            uu = u_n.x.array.reshape(-1, 2)
            umax = comm.allreduce(np.max(np.hypot(uu[:, 0], uu[:, 1])), op=MPI.MAX)
            cfl = umax * dt_val / h_min
            hist.append((t, umax, residuo_div(), cfl))
            f = flujos()
            balance.append((t, f["entrada"], f["salida"], f["pared"], f["ala"]))
            if not np.isfinite(umax) or umax > 1.0e3:
                log(f"   !!! divergio en el paso {paso}, t = {t:.3f}, |u|max = {umax:.2e}")
                break

        if t >= prox_salida - 1e-12:
            guardar(t)
            n_frames += 1
            prox_salida += args.dt_salida

        if jefe and paso % max(1, pasos // 10) == 0:
            trans = time.time() - t_bucle
            log(f"   paso {paso:6d}/{pasos}  t = {t:7.3f}  "
                f"{trans:7.1f} s  ({1000*trans/paso:.1f} ms/paso)")

    archivo.close()
    t_total = time.time() - t_bucle

    if jefe and tiempos:
        np.save(dir_datos / "tiempos.npy", np.array(tiempos))
        log(f"campos .npy: {len(tiempos)} frames en {dir_datos}")

    # la serie temporal, para que la fase C haga la FFT sin recalcular nada
    if jefe and serie:
        arr = np.array(serie)
        np.savetxt(salida / "coeficientes.csv", arr, delimiter=",",
                   header="t,C_L,C_D,C_D_presion,C_D_viscoso", comments="")
        log(f"serie temporal: {len(arr)} puntos en {salida}/coeficientes.csv")

    # los diagnosticos de cada 50 pasos, para graficarlos en la verificacion
    if jefe and hist:
        np.savetxt(salida / "diagnosticos.csv", np.array(hist), delimiter=",",
                   header="t,umax,residuo_div,cfl", comments="")
    if jefe and balance:
        np.savetxt(salida / "balance.csv", np.array(balance), delimiter=",",
                   header="t,entrada,salida,pared,ala", comments="")

    # ================================================ informe
    log("")
    log("=" * 66)
    log(f"terminado: {pasos} pasos en {t_total:.1f} s = {1000*t_total/pasos:.1f} ms/paso")
    log(f"frames guardados: {n_frames} en {salida}/campos.xdmf")
    log("")
    log("VERIFICACION BARATA")
    log(f"   {'t':>8s} {'|u|max':>9s} {'||div u||':>11s} {'CFL':>7s}")
    log("   " + "-" * 38)
    for tt, um, dv, cf in hist[::max(1, len(hist)//8)]:
        log(f"   {tt:8.3f} {um:9.4f} {dv:11.3e} {cf:7.3f}")
    if hist:
        cfl_max = max(h[3] for h in hist)
        umax_fin = hist[-1][1]
        log("")
        log(f"   CFL maximo alcanzado: {cfl_max:.3f}   (tiene que ser < 1)")
        log(f"   |u|max final: {umax_fin:.4f}   (se supuso {mod.U_MAX} para el dt)")
        if umax_fin > 1.10 * mod.U_MAX:
            log("   OJO: |u|max supero la cota en mas de 10 %, conviene bajar dt")

    if serie:
        arr = np.array(serie)
        mitad = arr[len(arr)//2:]          # se descarta la primera mitad, transitorio
        log("")
        log("COEFICIENTES DE FUERZA, segunda mitad de la corrida")
        log(f"   C_D medio = {mitad[:,2].mean():+.4f}   (tiene que ser POSITIVO;"
            f" si sale negativo el signo de la normal esta al revez)")
        log(f"   C_L medio = {mitad[:,1].mean():+.4f}")
        log(f"   C_L rms   = {mitad[:,1].std():.4f}    <- el parametro de orden:"
            f" cero si no hay desprendimiento")
        log(f"   C_D rms   = {mitad[:,2].std():.4f}")
        pres = abs(mitad[:,3].mean())
        visc = abs(mitad[:,4].mean())
        log(f"   reparto del arrastre: presion {100*pres/(pres+visc):.1f} %,"
            f" viscoso {100*visc/(pres+visc):.1f} %")
        log("   Con P1 el gradiente es constante por celda, asi que la parte")
        log("   viscosa es la menos precisa. Si la presion domina, P1 alcanza.")

    if balance:
        b = np.array(balance)
        entra = -b[:, 1]                   # n apunta afuera, asi que la entrada da negativo
        neto = b[:, 1:].sum(axis=1)        # entrada + salida + pared + ala
        log("")
        log("BALANCE DE MASA   (flujo = integral de u.n, n hacia afuera del fluido)")
        log(f"   {'t':>8s} {'entrada':>10s} {'salida':>10s} {'pared':>10s}"
            f" {'ala':>10s} {'neto/entra':>11s}")
        log("   " + "-" * 64)
        for fila, nt, en in list(zip(b, neto, entra))[::max(1, len(b)//6)]:
            log(f"   {fila[0]:8.3f} {fila[1]:+10.5f} {fila[2]:+10.5f} {fila[3]:+10.2e}"
                f" {fila[4]:+10.2e} {nt/en:+11.2e}")
        peor = np.max(np.abs(neto / entra))
        log(f"   peor desbalance relativo: {peor:.2e}")
        log(f"   entrada teorica: U x H = {mod.U_ENT*mod.H_CANAL:.4f}")
        log("   La pared y el ala tienen que dar ~0: en la pared u = (U,0) es")
        log("   tangente, y en el ala u = 0.")

    # no deslizamiento despues de proyectar: Chorin puro no lo impone en el paso 3
    if V.dofmap.index_map_bs == 2:
        loc_ala = dofs_ala[dofs_ala < V.dofmap.index_map.size_local]
        if len(loc_ala):
            ua = u_n.x.array.reshape(-1, 2)[loc_ala]
            deriva_loc = np.max(np.hypot(ua[:, 0], ua[:, 1]))
        else:
            deriva_loc = 0.0
        deriva = comm.allreduce(deriva_loc, op=MPI.MAX)
        log(f"   |u| maximo en el ala tras proyectar: {deriva:.3e}")
        log("   Chorin puro no reimpone el borde en el paso 3, asi que esto mide")
        log("   la deriva del splitting. Si crece mucho, conviene reimponer ahi las condiciones de borde.")


if __name__ == "__main__":
    main()
