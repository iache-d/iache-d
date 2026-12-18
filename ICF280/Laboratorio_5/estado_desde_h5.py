"""Convierte el último frame de un campos/*.h5 en un estado de estados/, para retomar con cadena.py.

Sirve para corridas hechas con visualizar.py, que no guardan estado (por ejemplo ra700_quiebre).
Son dos pasos porque en el entorno usado h5py y dolfinx estaban en instalaciones distintas:

  1. extraer (con h5py): guarda los nodos y theta del último frame en un .npz intermedio.
  2. estado (con dolfinx): rehace la malla con los tamaños que usó esa corrida, empareja los nodos
     por coordenadas (el orden del .h5 no tiene por qué ser el de los dofs) y guarda
     Theta = theta - (1 - z).

Uso (en esta carpeta):
    python estado_desde_h5.py extraer campos/ra700_quiebre.h5 estados/ra700_quiebre_nodos.npz
    python estado_desde_h5.py estado estados/ra700_quiebre_nodos.npz --Ra 700 --h2 0.015 \
        --salida estados/ra700_quiebre.npz
"""
import argparse

import numpy as np


def orden_por_coordenadas(xy, decimales=10):
    xy = np.round(xy, decimales)
    return np.lexsort((xy[:, 1], xy[:, 0]))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("paso", choices=("extraer", "estado"))
    p.add_argument("entrada")
    p.add_argument("intermedio", nargs="?")
    p.add_argument("--Ra", type=float)
    p.add_argument("--h2", type=float, help="el h'' que usó la corrida")
    p.add_argument("--salida")
    a = p.parse_args()

    if a.paso == "extraer":
        from contar_celdas import ultimo_theta
        xy, _, theta, t = ultimo_theta(a.entrada)
        np.savez(a.intermedio, xy=xy, theta=theta, t=t)
        print(f"{a.entrada} (t = {t:g}) -> {a.intermedio}, {len(xy)} nodos")
    else:
        from dolfinx import fem

        from cadena import guardar_estado
        from dominio import crear_dominio, sugerencia

        d = np.load(a.entrada)
        # mismos tamaños que visualizar.py --h2: h sugerido, h' recortado a h''
        sug = sugerencia(a.Ra)
        tamanos = {"h": sug["h"], "h1": min(sug["h1"], a.h2), "h2": a.h2}
        msh, _, _ = crear_dominio(a.Ra, tamanos=tamanos)
        V = fem.functionspace(msh, ("Lagrange", 1))
        xy_dof = V.tabulate_dof_coordinates()[:, :2]
        if len(d["xy"]) != len(xy_dof):
            raise RuntimeError(f"{len(d['xy'])} nodos en el .h5 y {len(xy_dof)} en la malla rehecha")
        o_h5, o_dof = orden_por_coordenadas(d["xy"]), orden_por_coordenadas(xy_dof)
        error = np.abs(d["xy"][o_h5] - xy_dof[o_dof]).max()
        if error > 1e-8:
            raise RuntimeError(f"los nodos no calzan (diferencia máxima {error:.1e})")

        Th = fem.Function(V)
        Th.x.array[o_dof] = d["theta"][o_h5] - (1.0 - xy_dof[o_dof, 1])
        guardar_estado(a.salida, a.Ra, tamanos, Th)
        print(f"estado de t = {float(d['t']):g} -> {a.salida}, error de nodos {error:.1e}")
