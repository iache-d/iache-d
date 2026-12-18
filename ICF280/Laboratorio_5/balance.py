"""Post-proceso de los campos guardados: Nu de pared, F_heat, Phi_scalar y el balance de varianza.

Multiplicando dTheta/dt - w + v . grad Theta = (1/Ra) lap Theta por Theta e integrando (v
incompresible, v . n = 0 y Theta = 0 en z = 0, 1, flujo nulo en los costados):

    d/dt (1/2) int Theta^2 = F_heat - Phi_scalar,   F_heat = int w Theta,
                                                    Phi_scalar = (1/Ra) int |grad Theta|^2

y Nu = 1 + Ra F_heat / L' (Nu volumétrico de rbd.py). En estacionario F = Phi, así que también
Nu = 1 + Ra Phi / L'.

Todo se calcula exacto para lo que hay guardado: Theta es P1 (gradiente constante por triángulo) y
la velocidad es DG0, así que int w Theta = sum A w_c (media de Theta en los 3 nodos). El Nu de pared
es -dT/dz en z = 0 (y en z = 1) con el gradiente del triángulo que toca la pared, el mismo cálculo
que rbd.py hace con ds.

Uso (en esta carpeta):
    python balance.py campos/ra300_quiebre.h5 campos/cadena_desde_700/*.h5
Escribe resultados/balance/<nombre>.npz con columnas t, E, F, Phi, Nu_vol, Nu_abajo, Nu_arriba.
"""
import re
import sys
from pathlib import Path

import h5py
import numpy as np

L = 2.0


def geometria(xy, tri):
    p = xy[tri]  # (n, 3, 2)
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    area = 0.5 * np.abs(det)
    # gradiente de las funciones base P1: grad phi_i = B[:, i, :]
    B = np.empty((len(tri), 3, 2))
    B[:, 1] = np.c_[d2[:, 1], -d2[:, 0]] / det[:, None]
    B[:, 2] = np.c_[-d1[:, 1], d1[:, 0]] / det[:, None]
    B[:, 0] = -B[:, 1] - B[:, 2]
    return area, B


def aristas_en(xy, tri, z0, tol=1e-9):
    """(triángulo, largo) de cada arista sobre la recta z = z0."""
    en = np.abs(xy[tri][:, :, 1] - z0) < tol
    celdas = np.nonzero(en.sum(1) == 2)[0]
    largos = np.array([np.ptp(xy[tri[c][en[c]], 0]) for c in celdas])
    return celdas, largos


def balance(archivo):
    Ra = float(re.search(r"ra(\d+)", Path(archivo).name).group(1))
    with h5py.File(archivo, "r") as f:
        malla = f["Mesh"][next(iter(f["Mesh"]))]
        xy, tri = malla["geometry"][:, :2], malla["topology"][:]
        claves = sorted(f["Function/theta"], key=lambda k: float(k.replace("_", ".")))
        area, B = geometria(xy, tri)
        abajo, l_abajo = aristas_en(xy, tri, 0.0)
        arriba, l_arriba = aristas_en(xy, tri, 1.0)
        filas = []
        for k in claves:
            Th = f["Function/theta"][k][:].ravel() - (1.0 - xy[:, 1])
            w = f["Function/velocidad"][k][:, 1]
            Tc = Th[tri]
            if len(w) == len(xy):  # velocidad en los nodos (brinkman.py la guarda en P1)
                wc = w[tri]
                wT = area / 12 * (np.sum(wc * Tc, 1) + wc.sum(1) * Tc.sum(1))
            else:  # DG0, constante por triángulo (visualizar.py)
                wT = area * w * Tc.mean(1)
            grad = np.einsum("ni,nij->nj", Tc, B)
            E = 0.5 * np.sum(area / 6 * (np.sum(Tc**2, 1) + Tc[:, 0] * Tc[:, 1]
                                         + Tc[:, 1] * Tc[:, 2] + Tc[:, 0] * Tc[:, 2]))
            F = np.sum(wT)
            Phi = np.sum(area * np.sum(grad**2, 1)) / Ra
            # -dT/dz = 1 - dTheta/dz
            nu_ab = np.sum(l_abajo * (1.0 - grad[abajo, 1])) / L
            nu_ar = np.sum(l_arriba * (1.0 - grad[arriba, 1])) / L
            filas.append((float(k.replace("_", ".")), E, F, Phi, 1 + Ra * F / L, nu_ab, nu_ar))
    return Ra, np.array(filas)


if __name__ == "__main__":
    Path("resultados/balance").mkdir(parents=True, exist_ok=True)
    print(f"{'archivo':42s} {'Ra':>5s} {'F':>8s} {'Phi':>8s} {'(F-Phi)/F':>9s} {'Nu_vol':>7s} "
          f"{'1+RaPhi/L':>9s} {'Nu_ab':>7s} {'Nu_ar':>7s}")
    for archivo in sys.argv[1:]:
        Ra, s = balance(archivo)
        np.save(f"resultados/balance/{Path(archivo).stem}.npy", s)
        t = s[:, 0]
        # misma ventana que nu_vs_ra_ramas: si paró sola (estacionaria), la última foto
        if t.max() < 199:
            m = t == t.max()
        else:
            m = t >= (200.0 if t.max() >= 300 else t.max() - 50.0)
        F, Phi, nv, na, nr = (s[m, i].mean() for i in (2, 3, 4, 5, 6))
        print(f"{Path(archivo).stem:42s} {Ra:5.0f} {F:8.5f} {Phi:8.5f} {(F - Phi) / F:9.2%} {nv:7.3f} "
              f"{1 + Ra * Phi / L:9.3f} {na:7.3f} {nr:7.3f}", flush=True)
