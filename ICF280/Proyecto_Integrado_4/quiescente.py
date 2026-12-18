"""PI 4: verificación del régimen quiescente (t < t_0). Mientras el agua está quieta, el perfil medio
<T*>(z,t) de la simulación 2D debe coincidir con la ecuación del calor 1D con la fuente radiativa
y u = 0 (misma prueba que Smith et al., fig. 4b):

    dT/dt = (1/Ra) [T'' - sigma e^(-z)],   T(0) = T_hielo, T(H) = 1,   T(z, 0) = perfil lineal.

Se resuelve con diferencias finitas de segundo orden y Crank-Nicolson en una grilla fina (la misma
de perfiles.npz), así que el error del 1D es despreciable frente al del 2D.

Uso (cualquier Python con numpy y matplotlib, en esta carpeta):
    python quiescente.py out_s30_H5
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve_banded


def calor_1d(z, T0, Ra, sigma, tiempos, dt=0.5):
    """sigma puede ser un número o una función del tiempo (29-nov, ciclo diario en ciclo_diario.py);
    en ese caso se evalúa en el punto medio de cada paso."""
    n, h = len(z), z[1] - z[0]
    k = 1.0 / Ra
    r = k * dt / (2 * h**2)
    # matriz (I - r D2) en formato banda, con filas de Dirichlet en los extremos
    ab = np.zeros((3, n))
    ab[0, 2:] = -r; ab[1, 1:-1] = 1 + 2 * r; ab[2, :-2] = -r
    ab[1, 0] = ab[1, -1] = 1.0
    perfil = -k * np.exp(-z)
    fuente = perfil * (sigma if not callable(sigma) else 0.0)
    T, t, salida = T0.copy(), 0.0, []
    for tf in tiempos:
        while t < tf - 1e-12:
            paso = min(dt, tf - t)
            if paso != dt:                      # último paso más corto: rehacer la matriz
                rr = k * paso / (2 * h**2)
                ab2 = ab.copy(); ab2[0, 2:] = -rr; ab2[1, 1:-1] = 1 + 2 * rr; ab2[2, :-2] = -rr
            else:
                rr, ab2 = r, ab
            if callable(sigma):
                fuente = perfil * sigma(t + paso / 2)
            rhs = T.copy()
            rhs[1:-1] = T[1:-1] + rr * (T[2:] - 2 * T[1:-1] + T[:-2]) + paso * fuente[1:-1]
            rhs[0], rhs[-1] = T0[0], T0[-1]
            T = solve_banded((1, 1), ab2, rhs)
            t += paso
        salida.append(T.copy())
    return np.array(salida)


def main(carpeta):
    d = dict(np.load(Path(carpeta) / "perfiles.npz"))
    z, t, T2d = d["z"], d["t"], d["T"]
    Ra, sigma = float(d["Ra"]), float(d["sigma"])
    T1d = calor_1d(z, d["T0"], Ra, sigma, t)
    err = np.abs(T2d - T1d).max(axis=1)
    for tt in (100, 300, 500, 580, 650, 700, 800, 1000):
        k = np.argmin(abs(t - tt))
        print(f"t = {t[k]:6.0f}   max_z |<T>_2D - T_1D| = {err[k]:.2e}")

    fig, ax = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    colores = plt.cm.inferno(np.linspace(0.1, 0.85, 5))
    for c, tt in zip(colores, (200, 400, 580, 800, 1200)):
        k = np.argmin(abs(t - tt))
        ax[0].plot(T2d[k], z, color=c, lw=2, label=fr"$t$ = {t[k]:.0f}")
        ax[0].plot(T1d[k], z, color=c, ls=":", lw=2)
    ax[0].set_ylim(min(z.max(), 2.5), 0)
    ax[0].set_xlabel(r"$\overline{T^*}$", fontsize=16); ax[0].set_ylabel(r"$z$", fontsize=16)
    ax[0].set_title("2D promediado (—) vs. 1D sin flujo (···)", fontsize=14)
    ax[0].legend(fontsize=11)
    ax[1].semilogy(t, err, "k", lw=2)
    ax[1].set_xlabel(r"$t$", fontsize=16)
    ax[1].set_ylabel(r"$\max_z |\overline{T^*}_{2D} - T^*_{1D}|$", fontsize=16)
    ax[1].set_title("Separación del régimen quiescente", fontsize=14)
    for a in ax:
        a.tick_params(labelsize=13)
    fig.savefig(Path(carpeta) / "quiescente.png", dpi=200)
    print(f"figura: {Path(carpeta) / 'quiescente.png'}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "out_hielo")
