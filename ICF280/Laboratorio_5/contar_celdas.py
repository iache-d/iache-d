"""Cuenta las celdas de convección en el último frame de cada campo para ParaView.

A media altura, theta > 1/2 donde sube fluido caliente y theta < 1/2 donde baja fluido frío. Cada
tramo de signo constante de theta - 1/2 a lo largo de x es una columna (pluma) y entre dos columnas
vecinas hay una celda, así que celdas = columnas.

Uso (en esta carpeta):  python contar_celdas.py campos/ra300_subida.h5 ...
"""
import sys

import h5py
import matplotlib.tri as mtri
import numpy as np


def ultimo_theta(archivo):
    with h5py.File(archivo, "r") as f:
        malla = f["Mesh"][next(iter(f["Mesh"]))]
        xy, tri = malla["geometry"][:, :2], malla["topology"][:]
        pasos = f["Function/theta"]
        t = max(pasos, key=lambda k: float(k.replace("_", ".")))
        return xy, tri, pasos[t][:].ravel(), float(t.replace("_", "."))


def contar(archivo, z=0.5, n=4001):
    xy, tri, theta, t = ultimo_theta(archivo)
    interp = mtri.LinearTriInterpolator(mtri.Triangulation(xy[:, 0], xy[:, 1], tri), theta)
    x = np.linspace(1e-6, 2 - 1e-6, n)
    s = np.sign(np.asarray(interp(x, np.full_like(x, z))) - 0.5)
    tramos = 1 + np.count_nonzero(s[1:] != s[:-1])
    calientes = np.count_nonzero(np.diff(np.r_[-1, s]) > 0)  # tramos que suben
    return t, tramos, calientes


if __name__ == "__main__":
    for archivo in sys.argv[1:]:
        t, tramos, calientes = contar(archivo)
        print(f"{archivo}: t = {t:.0f}, {tramos} celdas, {calientes} plumas calientes")
