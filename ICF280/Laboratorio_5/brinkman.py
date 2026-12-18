"""Convección de Darcy-Brinkman: lo mismo que rbd.py, pero la velocidad tiene un término viscoso y
eso permite elegir la condición de pared (free-slip o no-slip).

Ecuaciones (adimensionales, mismas escalas que rbd.py; Da = número de Darcy):
    v - Da lap v = -grad p + Theta z,      div v = 0
    dTheta/dt - w + v . grad Theta = (1/Ra) lap Theta
Con Da -> 0 se recupera Darcy, salvo en una capa de espesor ~sqrt(Da) pegada a las paredes.

Paredes para la velocidad:
    "libre"     v . n = 0 y esfuerzo tangencial nulo (natural en paredes planas)
    "adherente" v = 0 (no-slip)
Temperatura igual que en rbd.py: Theta = 0 arriba y abajo, dTheta/dx = 0 en los costados.

Velocidad y presión en P2-P1 (Taylor-Hood); Theta sigue en P1 con SUPG. La matriz de (v, p) no
cambia en el tiempo: se factoriza una vez.

Uso (en esta carpeta; requiere dolfinx 0.10 o posterior):
    python brinkman.py --Ra 100 --Da 1e-3 --pared adherente
"""
import argparse
import time

import numpy as np
import ufl
from basix.ufl import element, mixed_element
from dolfinx import default_scalar_type, fem
from dolfinx.fem import petsc as fpetsc
from mpi4py import MPI
from petsc4py import PETSc

from dominio import ABAJO, ARRIBA, DERECHA, IZQUIERDA, crear_dominio
from rbd import LARGO, condicion_inicial, ruido_inicial


def simular(Ra, Da, pared="libre", t_final=100.0, cfl=0.5, dt_max=0.1, amplitud=1e-3,
            cortes=None, tamanos=None, semilla=0, cada=5, parar_estacionario=True,
            tol_estacionario=1e-5, ventana=5.0, inicial="modo", cada_foto=None,
            al_fotografiar=None):
    """Misma integración que rbd.simular. Si se dan cada_foto y al_fotografiar, llama
    al_fotografiar(t, Theta, solucion) cada cada_foto unidades de tiempo. Devuelve un dict con la
    malla, los campos, la serie (filas t, ||Theta||, Nu) y el costo."""
    reloj, reloj_cpu = time.perf_counter(), time.process_time()
    msh, bordes, tam = crear_dominio(Ra, cortes=cortes, tamanos=tamanos)
    V = fem.functionspace(msh, ("Lagrange", 1))
    celda = msh.basix_cell()
    W = fem.functionspace(msh, mixed_element([element("Lagrange", celda, 2, shape=(2,)),
                                              element("Lagrange", celda, 1)]))
    zhat = ufl.as_vector((0.0, 1.0))
    eps = 1.0 / Ra

    Th = fem.Function(V, name="Theta")
    Th_n = fem.Function(V)
    elegir = {"modo": condicion_inicial, "ruido": ruido_inicial}[inicial]
    Th_n.interpolate(elegir(amplitud, semilla))

    def facetas(*etiquetas):
        return np.concatenate([bordes.find(e) for e in etiquetas])

    bc_T = fem.dirichletbc(default_scalar_type(0.0),
                           fem.locate_dofs_topological(V, 1, facetas(ABAJO, ARRIBA)), V)

    # ---- velocidad y presión
    cero = default_scalar_type(0.0)
    if pared == "adherente":
        Wv, _ = W.sub(0).collapse()
        v0 = fem.Function(Wv)
        dofs = fem.locate_dofs_topological((W.sub(0), Wv), 1,
                                           facetas(ABAJO, ARRIBA, IZQUIERDA, DERECHA))
        bcs = [fem.dirichletbc(v0, dofs, W.sub(0))]
    elif pared == "libre":
        bcs = [fem.dirichletbc(cero, fem.locate_dofs_topological(W.sub(0).sub(1), 1,
                                                                  facetas(ABAJO, ARRIBA)),
                               W.sub(0).sub(1)),
               fem.dirichletbc(cero, fem.locate_dofs_topological(W.sub(0).sub(0), 1,
                                                                  facetas(IZQUIERDA, DERECHA)),
                               W.sub(0).sub(0))]
    else:
        raise ValueError(pared)

    (vt, pt), (psi, q) = ufl.TrialFunctions(W), ufl.TestFunctions(W)
    # el último término fija la constante de la presión (perturbación de 1e-10, sin efecto en v)
    a_s = fem.form((ufl.dot(vt, psi) + Da * ufl.inner(ufl.grad(vt), ufl.grad(psi))
                    - pt * ufl.div(psi) - q * ufl.div(vt) - 1e-10 * pt * q) * ufl.dx)
    L_s = fem.form(Th_n * psi[1] * ufl.dx)
    A_s = fpetsc.assemble_matrix(a_s, bcs=bcs)
    A_s.assemble()
    ksp_s = PETSc.KSP().create(msh.comm)
    ksp_s.setOperators(A_s)
    ksp_s.setType("preonly")
    ksp_s.getPC().setType("lu")
    ksp_s.getPC().setFactorSolverType("mumps")
    b_s = fpetsc.create_vector(W)
    wh = fem.Function(W)

    def resolver_velocidad():
        with b_s.localForm() as loc:
            loc.set(0.0)
        fpetsc.assemble_vector(b_s, L_s)
        fpetsc.apply_lifting(b_s, [a_s], [bcs])
        b_s.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        fpetsc.set_bc(b_s, bcs)
        ksp_s.solve(b_s, wh.x.petsc_vec)
        wh.x.scatter_forward()

    # ---- temperatura (igual que rbd.py, con v de la solución mixta)
    v = ufl.split(wh)[0]
    w = v[1]
    dt_c = fem.Constant(msh, default_scalar_type(dt_max))
    T, phi = ufl.TrialFunction(V), ufl.TestFunction(V)
    F = ((T - Th_n) / dt_c * phi + ufl.dot(v, ufl.grad(T)) * phi - w * phi
         + eps * ufl.dot(ufl.grad(T), ufl.grad(phi))) * ufl.dx
    h = ufl.CellDiameter(msh)
    rapidez = ufl.sqrt(ufl.dot(v, v) + 1e-14)
    tau = ((2.0 / dt_c)**2 + (2.0 * rapidez / h)**2 + 9.0 * (4.0 * eps / h**2)**2)**-0.5
    residuo = (T - Th_n) / dt_c + ufl.dot(v, ufl.grad(T)) - w
    F += tau * ufl.dot(v, ufl.grad(phi)) * residuo * ufl.dx
    a_T, L_T = fem.form(ufl.lhs(F)), fem.form(ufl.rhs(F))
    b_T = fpetsc.create_vector(V)
    ksp_T = PETSc.KSP().create(msh.comm)
    ksp_T.setType("preonly")
    ksp_T.getPC().setType("lu")

    area = LARGO * 1.0
    norma = fem.form(Th_n**2 * ufl.dx)
    flujo = fem.form(w * Th_n * ufl.dx)

    def suma(forma):
        return msh.comm.allreduce(fem.assemble_scalar(forma), op=MPI.SUM)

    # Courant celda por celda; con P2 la velocidad varía dentro de la celda, se usa su promedio
    Vdg = fem.functionspace(msh, ("DG", 0, (2,)))
    vel = fem.Function(Vdg)
    expr_v = fem.Expression(v, Vdg.element.interpolation_points)
    n_loc = msh.topology.index_map(2).size_local
    h_celda = msh.h(2, np.arange(n_loc, dtype=np.int32))
    dofs_dg = Vdg.dofmap.list[:n_loc, 0]

    t, paso, serie, estacionario = 0.0, 0, [], False
    proxima_foto = 0.0
    while True:
        resolver_velocidad()
        if al_fotografiar is not None and t >= proxima_foto - 1e-12:
            al_fotografiar(t, Th_n, wh)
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

        A_T = fpetsc.assemble_matrix(a_T, bcs=[bc_T])
        A_T.assemble()
        ksp_T.setOperators(A_T)
        with b_T.localForm() as loc:
            loc.set(0.0)
        fpetsc.assemble_vector(b_T, L_T)
        fpetsc.apply_lifting(b_T, [a_T], [[bc_T]])
        b_T.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        fpetsc.set_bc(b_T, [bc_T])
        ksp_T.solve(b_T, Th.x.petsc_vec)
        Th.x.scatter_forward()
        A_T.destroy()
        Th_n.x.array[:] = Th.x.array
        t += dt
        paso += 1

    triangulos = msh.topology.index_map(2).size_global
    return {"Ra": Ra, "Da": Da, "pared": pared, "msh": msh, "bordes": bordes, "tam": tam,
            "Theta": Th_n, "Theta_prom": Th_n, "t_promedio": None, "solucion": wh,
            "serie": np.array(serie), "pasos": paso, "triangulos": triangulos,
            "tiempo": time.perf_counter() - reloj, "cpu": time.process_time() - reloj_cpu,
            "estacionario": estacionario}


if __name__ == "__main__":
    from rbd import analizar

    p = argparse.ArgumentParser()
    p.add_argument("--Ra", type=float, default=100)
    p.add_argument("--Da", type=float, default=1e-3)
    p.add_argument("--pared", choices=("libre", "adherente"), default="libre")
    p.add_argument("--h", type=float, default=None,
                   help="tamaño uniforme de malla (la capa de Brinkman también está en los costados)")
    p.add_argument("--h2", type=float, default=None,
                   help="receta B como cadena.py: capa sugerida para Ra, recortada a h'' (excluye --h)")
    p.add_argument("--inicial", choices=("modo", "ruido"), default="modo")
    p.add_argument("--cada-foto", type=float, default=0.5)
    p.add_argument("--t-final", type=float, default=100.0)
    p.add_argument("--tol", type=float, default=1e-5,
                   help="cambio relativo de Nu y ||Theta|| en 5 de tiempo bajo el cual se para")
    p.add_argument("--carpeta", default="campos", help="dónde van los campos para ParaView")
    a = p.parse_args()
    tamanos = None if a.h is None else {"h": a.h, "h1": a.h, "h2": a.h}
    if a.h2 is not None:
        from cadena import tamanos_receta
        tamanos = tamanos_receta(a.Ra, a.h2)

    # campos para ParaView: theta = 1 - z + Theta y la velocidad, llevada a P1 (XDMF pide el grado
    # de la malla)
    from pathlib import Path

    from dolfinx.io import XDMFFile

    archivo = Path(f"{a.carpeta}/brinkman_ra{a.Ra:g}_da{a.Da:g}_{a.pared}.xdmf")
    archivo.parent.mkdir(parents=True, exist_ok=True)
    estado = {}

    def al_fotografiar(t, Th, wh):
        if not estado:
            V = Th.function_space
            msh = V.mesh
            Vv = fem.functionspace(msh, ("Lagrange", 1, (2,)))
            estado.update(z=V.tabulate_dof_coordinates()[:, 1],
                          theta=fem.Function(V, name="theta"),
                          vel=fem.Function(Vv, name="velocidad"),
                          xdmf=XDMFFile(msh.comm, str(archivo), "w"))
            estado["xdmf"].write_mesh(msh)
        estado["theta"].x.array[:] = 1.0 - estado["z"] + Th.x.array
        estado["vel"].interpolate(wh.sub(0))
        estado["xdmf"].write_function(estado["theta"], t)
        estado["xdmf"].write_function(estado["vel"], t)

    res = simular(a.Ra, a.Da, a.pared, t_final=a.t_final, tamanos=tamanos, inicial=a.inicial,
                  tol_estacionario=a.tol, cada_foto=a.cada_foto, al_fotografiar=al_fotografiar)
    estado["xdmf"].close()
    diag = analizar(res)
    print(f"Ra = {a.Ra:g}, Da = {a.Da:g}, pared {a.pared}: {res['triangulos']} triangulos, "
          f"{res['pasos']} pasos, {res['tiempo']:.0f} s, estacionario {res['estacionario']} "
          f"en t = {res['serie'][-1, 0]:.1f}")
    print(f"Nu volumetrico {diag['Nu']:.4f}, de pared abajo {diag['Nu_abajo']:.4f}, "
          f"arriba {diag['Nu_arriba']:.4f}")
    np.save(f"resultados/brinkman_Ra{a.Ra:g}_Da{a.Da:g}_{a.pared}.npy", res["serie"])
    np.savez(f"resultados/brinkman_Ra{a.Ra:g}_Da{a.Da:g}_{a.pared}.npz", serie=res["serie"],
             triangulos=res["triangulos"], pasos=res["pasos"], cpu=res["cpu"],
             estacionario=res["estacionario"],
             tamanos=np.array([res["tam"][k] for k in ("h", "h1", "h2")]))
