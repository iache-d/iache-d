"""Archivos para visualizar la convección en ParaView, para un Ra dado.

Corre la simulación con la malla sugerida para Ra y guarda una foto de los campos cada `cada_foto`
unidades de tiempo:
    campos/ra<Ra>.xdmf (+ .h5)   theta = theta_s + Theta (en los nodos) y la velocidad
                                 v = -grad p + Theta z (constante por triángulo), con el tiempo
    resultados/ra<Ra>.npz        la serie (t, ||Theta||, Nu), la malla usada y el costo

En ParaView: File > Open > ra<Ra>.xdmf, lector "Xdmf3 Reader S". El botón de play recorre el tiempo.

Uso (en esta carpeta; requiere dolfinx 0.10 o posterior):
    python visualizar.py --Ra 500
"""
import argparse
import time
from pathlib import Path

import numpy as np


def archivo_xdmf(Ra, nombre=""):
    return Path(f"campos/ra{Ra:g}{nombre}.xdmf")


def archivo_npz(Ra, nombre=""):
    return Path(f"resultados/ra{Ra:g}{nombre}.npz")


def simular(Ra, t_final=150.0, cada_foto=1.0, tamanos=None, inicial="modo", nombre="",
            parar_estacionario=False, ruido_extra=0.0, semilla=0, tol_estacionario=1e-5):
    """Corre la simulación y escribe los campos para ParaView. Devuelve el resultado de
    rbd.simular. inicial puede ser "modo", "ruido" o el Theta final de otra corrida."""
    import ufl
    from dolfinx import fem
    from dolfinx.io import XDMFFile

    import rbd

    archivo_xdmf(Ra, nombre).parent.mkdir(exist_ok=True)
    estado = {}

    def al_fotografiar(t, Th, p):
        if not estado:
            V = Th.function_space
            msh = V.mesh
            Vdg = fem.functionspace(msh, ("DG", 0, (2,)))
            v = -ufl.grad(p) + Th * ufl.as_vector((0.0, 1.0))
            estado.update(
                z=V.tabulate_dof_coordinates()[:, 1],
                theta=fem.Function(V, name="theta"),
                vel=fem.Function(Vdg, name="velocidad"),
                expr=fem.Expression(v, Vdg.element.interpolation_points),
                xdmf=XDMFFile(msh.comm, str(archivo_xdmf(Ra, nombre)), "w"))
            estado["xdmf"].write_mesh(msh)
        estado["theta"].x.array[:] = 1.0 - estado["z"] + Th.x.array
        estado["vel"].interpolate(estado["expr"])
        estado["xdmf"].write_function(estado["theta"], t)
        estado["xdmf"].write_function(estado["vel"], t)

    reloj = time.perf_counter()
    res = rbd.simular(Ra, t_final=t_final, cada_foto=cada_foto, al_fotografiar=al_fotografiar,
                      tamanos=tamanos, inicial=inicial, parar_estacionario=parar_estacionario,
                      ruido_extra=ruido_extra, semilla=semilla,
                      tol_estacionario=tol_estacionario)
    estado["xdmf"].close()
    archivo_npz(Ra, nombre).parent.mkdir(exist_ok=True)
    np.savez(archivo_npz(Ra, nombre), serie=res["serie"], triangulos=res["triangulos"],
             pasos=res["pasos"], cpu=res["cpu"], cortes=np.array(res["tam"]["cortes"]),
             tamanos=np.array([res["tam"][k] for k in ("h", "h1", "h2")]))
    print(f"Ra = {Ra:g}: {res['triangulos']} triángulos, {res['pasos']} pasos, "
          f"{time.perf_counter() - reloj:.0f} s. Campos en {archivo_xdmf(Ra, nombre)}")
    return res


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--Ra", type=float, default=500)
    p.add_argument("--t-final", type=float, default=150.0)
    p.add_argument("--cada-foto", type=float, default=1.0)
    p.add_argument("--h2", type=float, default=None, help="h'' a mano (por omisión, la sugerencia)")
    p.add_argument("--inicial", choices=("modo", "ruido"), default="modo")
    p.add_argument("--nombre", default="", help="sufijo de los archivos, por ejemplo _fina")
    a = p.parse_args()
    tamanos = None
    if a.h2 is not None:
        from dominio import sugerencia
        h1 = sugerencia(a.Ra)["h1"]
        tamanos = {"h1": min(h1, a.h2), "h2": a.h2}
    simular(a.Ra, a.t_final, a.cada_foto, tamanos, a.inicial, a.nombre)
