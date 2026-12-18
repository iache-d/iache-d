"""PI 4: ajusta el estado base por tramos al perfil medio simulado <T*>(z, t).

    T(z) = sigma e^(-z) + A z + B      0 <= z <= δ     (conducción con la fuente)
    T(z) = T_mezcla                    z > δ           (capa mezclada por las plumas)

con T(0) = T_hielo y T(δ) = T_mezcla, así B = T_hielo - sigma y A = (T_mezcla - sigma e^(-δ) - B)/δ.
Los libres son δ y T_mezcla. T_mezcla no es T_m: el agua se calienta con la radiación.

Se ajusta solo en 0 <= z <= z_p(t), el frente de las plumas (regiones.py, eps_w = 0.1): bajo z_p el
agua todavía no está mezclada (Z_d y T_c) y el modelo de dos tramos no pretende describirla. Para
cada δ de una grilla fina, el modelo es lineal en T_mezcla y el mínimo cuadrado es cerrado; se
elige el δ de menor residuo. Da una segunda medición de δ, independiente del balance de flujos de
regiones.py, y el residuo dice qué tan bien describe el modelo al perfil.

Uso (en esta carpeta):
    python tramos.py out_ref_graduada
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import regiones


def modelo(z, delta, Tmez, sigma, T_hielo):
    B = T_hielo - sigma
    A = (Tmez - sigma * np.exp(-delta) - B) / delta
    return np.where(z <= delta, sigma * np.exp(-z) + A * z + B, Tmez)


def ajustar(z, T, sigma, T_hielo, zmax, n=400):
    """δ y T_mezcla que minimizan sum (T - modelo)^2 en z <= zmax."""
    m = z <= zmax
    z, T = z[m], T[m]
    mejor = (np.inf, np.nan, np.nan)
    for delta in np.linspace(z[1], 0.5 * zmax, n):
        # modelo = f0(z) + Tmez * f1(z): f1 = z/δ arriba de δ y 1 abajo
        f1 = np.where(z <= delta, z / delta, 1.0)
        f0 = modelo(z, delta, 0.0, sigma, T_hielo)
        Tmez = np.dot(T - f0, f1) / np.dot(f1, f1)
        r = np.sqrt(np.mean((T - f0 - Tmez * f1)**2))
        if r < mejor[0]:
            mejor = (r, delta, Tmez)
    return mejor


def main(carpeta, t_max=np.inf):
    d = dict(np.load(Path(carpeta) / "perfiles.npz"))
    z, t, T = d["z"], d["t"], d["T"]
    sigma, T_hielo = float(d["sigma"]), float(T[0, 0])
    d_flujo, zp, _ = regiones.medir(d, 0.10, 1e-3)
    n = len(t)
    d_aj, Tmez, res = np.full(n, np.nan), np.full(n, np.nan), np.full(n, np.nan)
    for k in range(n):
        if np.isfinite(zp[k]) and t[k] < t_max:
            res[k], d_aj[k], Tmez[k] = ajustar(z, T[k], sigma, T_hielo, zp[k])
    contraste = T_hielo - 1.0
    print(f"{'t':>6s} {'z_p':>6s} {'δ ajuste':>9s} {'δ flujos':>9s} {'T_mezcla':>9s} {'residuo/ΔT':>11s}")
    for k in np.where(np.isfinite(d_aj))[0][::3]:
        print(f"{t[k]:6.0f} {zp[k]:6.2f} {d_aj[k]:9.3f} {d_flujo[k]:9.3f} {Tmez[k]:9.4f} "
              f"{res[k] / contraste:11.2e}")
    np.savez(Path(carpeta) / "tramos.npz", t=t, delta_ajuste=d_aj, delta_flujos=d_flujo,
             T_mezcla=Tmez, residuo=res, z_p=zp)

    fig, ax = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    validos = np.where(np.isfinite(d_aj))[0]
    for j, k in enumerate(validos[np.linspace(0, len(validos) - 1, 4).astype(int)]):
        c = plt.cm.inferno(0.15 + 0.2 * j)
        m = z <= 1.2 * zp[k]
        ax[0].plot(T[k][m], z[m], color=c, lw=2, label=fr"$t$ = {t[k]:.0f}")
        ax[0].plot(modelo(z[m], d_aj[k], Tmez[k], sigma, T_hielo), z[m], "--", color=c, lw=1.5)
    ax[0].set_xlabel(r"$\langle T^* \rangle$", fontsize=16)
    ax[0].set_ylabel(r"$z$", fontsize=16)
    ax[0].invert_yaxis()
    ax[0].legend(fontsize=12, title="simulado (—), ajuste (- -)", title_fontsize=12)
    ax[1].plot(t, d_aj, "C0", lw=2, label=r"$\delta$ ajuste por tramos")
    ax[1].plot(t, d_flujo, "C1", lw=1, alpha=0.7, label=r"$\delta$ balance de flujos")
    ax[1].set_xlabel(r"$t$", fontsize=16)
    ax[1].set_ylabel(r"$\delta$", fontsize=16)
    ax[1].legend(fontsize=12)
    for a in ax:
        a.tick_params(labelsize=13)
    fig.savefig(Path(carpeta) / "tramos.png", dpi=200)
    print(f"figura: {Path(carpeta) / 'tramos.png'}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "out_ref_graduada",
         float(sys.argv[2]) if len(sys.argv) > 2 else np.inf)
