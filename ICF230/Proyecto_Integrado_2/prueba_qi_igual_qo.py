"""Prueba: condición del fondo q_i = q_o (literal) contra q_i = -q_o (la usada).
Mismos datos y discretización que PI2_BHE.ipynb; solo cambia la fila (o, N)."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

L, r, rb = 1.0, 0.013, 0.050
rhoc_f, rhoc_g, k_f, k_g, u, b = 4.1298e6, 2.0e6, 0.38, 1.5, 3.7e-4, 12.0
dT = 10.0
A_f = np.pi * r**2; A_g = np.pi * rb**2 - 2 * A_f
C_f, C_g, K_f, K_g = rhoc_f * A_f, rhoc_g * A_g, k_f * A_f, k_g * A_g
M = C_f * u; G_i = G_o = 2 * np.pi * r * b; G_s = 2 * np.pi * rb * b
Nz, P, Nt = 2048, 21600.0, 4096
dz, dt = L / Nz, P / Nt
t = np.arange(Nt) * dt
sigma = np.log(1e4) / P
omega = 2 * np.pi * np.fft.rfftfreq(Nt, d=dt)


def sistema(caso):
    n = Nz + 1; I, O, G = 0, n, 2 * n
    rows, cols, vals, drows, dvals = [], [], [], [], []
    add = lambda rw, c, v: (rows.append(rw), cols.append(c), vals.append(v))
    a, c = K_f / dz**2, M / (2 * dz); ag = K_g / dz**2
    for j in range(1, Nz):
        add(I+j, I+j-1, a + c); add(I+j, I+j, -2*a - G_i); add(I+j, I+j+1, a - c); add(I+j, G+j, G_i)
        drows.append(I+j); dvals.append(-C_f)
        add(O+j, O+j-1, a - c); add(O+j, O+j, -2*a - G_o); add(O+j, O+j+1, a + c); add(O+j, G+j, G_o)
        drows.append(O+j); dvals.append(-C_f)
        add(G+j, G+j-1, ag); add(G+j, G+j, -2*ag - G_i - G_o - G_s); add(G+j, G+j+1, ag)
        add(G+j, I+j, G_i); add(G+j, O+j, G_o); drows.append(G+j); dvals.append(-C_g)
    N = Nz
    add(I, I, 1.0)
    for off in (O, G):
        add(off, off, -3.0); add(off, off+1, 4.0); add(off, off+2, -1.0)
    add(I+N, I+N, 1.0); add(I+N, O+N, -1.0)
    if caso == "menos":          # d_z th_i + d_z th_o = 0
        for off in (I, O):
            add(O+N, off+N, 3.0); add(O+N, off+N-1, -4.0); add(O+N, off+N-2, 1.0)
    else:                        # M (th_i + th_o) - K_f (d_z th_i - d_z th_o) = -2 M T_abs
        k2 = K_f / (2 * dz)
        add(O+N, I+N, M - 3*k2); add(O+N, I+N-1, 4*k2); add(O+N, I+N-2, -k2)
        add(O+N, O+N, M + 3*k2); add(O+N, O+N-1, -4*k2); add(O+N, O+N-2, k2)
    add(G+N, G+N, 3.0); add(G+N, G+N-1, -4.0); add(G+N, G+N-2, 1.0)
    A0 = sp.csc_matrix((vals, (rows, cols)), shape=(3*n, 3*n))
    Dm = sp.csc_matrix((dvals, (drows, drows)), shape=(3*n, 3*n))
    return A0, Dm, O + N


def resolver(caso, T_abs=0.0, n_list=(512, 1024)):
    A0, Dm, fila_fondo = sistema(caso)
    n = Nz + 1
    tn = t[list(n_list)]
    acc = np.zeros((3, len(n_list), n))
    ck = np.full(omega.size, 2.0); ck[0] = ck[-1] = 1.0
    rhs = np.zeros(3 * n, dtype=complex)
    for k, w in enumerate(omega):
        s = sigma + 1j * w
        rhs[0] = dT / s
        if caso == "igual":
            rhs[fila_fondo] = -2 * M * T_abs / s
        x = spsolve(A0 + s * Dm, rhs).reshape(3, n)
        acc += ck[k] * np.real(x[:, None, :] * np.exp(1j * w * tn)[None, :, None])
    return np.exp(sigma * tn)[None, :, None] / (Nt * dt) * acc     # theta = T - T_s


casos = {"q_i = -q_o (usada)": resolver("menos"),
         "q_i = q_o, T_s en °C": resolver("igual", 10.0),
         "q_i = q_o, T_s en K": resolver("igual", 283.15)}
for nombre, th in casos.items():
    print(nombre)
    for kt, tm in enumerate((45, 90)):
        thi, tho = th[0, kt], th[1, kt]
        print(f"   t = {tm} min: T(L) = {10 + thi[-1]:9.3f} °C;  T_o(z=0) = {10 + tho[0]:9.3f} °C;  "
              f"rango T_o = [{10 + tho.min():.2f}, {10 + tho.max():.2f}] °C")

# ---- figura: perfiles de los tubos a 45 y 90 min con cada condición
# estilo: el mismo de PI2_BHE.ipynb
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
mpl.rcParams.update({
    "figure.figsize": (9.0, 4.0), "figure.dpi": 100, "figure.constrained_layout.use": True,
    "figure.constrained_layout.wspace": 0.06,
    "savefig.dpi": 200, "savefig.bbox": "tight", "savefig.facecolor": "white",
    "font.family": "sans-serif", "mathtext.fontset": "dejavusans", "font.size": 16,
    "axes.labelsize": 18, "axes.titlesize": 18, "xtick.labelsize": 16, "ytick.labelsize": 16,
    "legend.fontsize": 15, "legend.frameon": False,
    "lines.linewidth": 2.8, "lines.markersize": 9, "axes.linewidth": 1.2,
    "xtick.major.width": 1.2, "ytick.major.width": 1.2, "xtick.major.size": 6,
    "ytick.major.size": 6, "axes.grid": True, "grid.alpha": 0.3, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
})
COLOR = {"i": "#0072B2", "o": "#D55E00"}
z = np.linspace(0, L, Nz + 1)
fig, axs = plt.subplots(1, 2, figsize=(9, 4.6), sharey=True, sharex=True)
for ax, (nombre, th), l, tit in zip(axs, list(casos.items())[:2], "ab",
                                    [r"$q_i = -q_o$", r"$q_i = q_o$ ($T_s$ en °C)"]):
    for kt, ls in zip(range(2), ["-", "-."]):
        ax.plot(10 + th[0, kt], z, color=COLOR["i"], ls=ls)
        ax.plot(10 + th[1, kt], z, color=COLOR["o"], ls=ls)
    ax.axvspan(10, 20, color="0.9", zorder=0)          # rango físico: entre T_s y la entrada
    ax.set(xlim=(-10, 21), xticks=[-10, 0, 10, 20], ylim=(1.03, -0.03), yticks=[0, 0.5, 1],
           xlabel=r"temperatura $T$ [°C]")
    ax.text(0.0, 1.02, f"({l})", transform=ax.transAxes, ha="left", va="bottom")
    ax.text(1.0, 1.02, tit, transform=ax.transAxes, ha="right", va="bottom")
axs[0].set_ylabel(r"profundidad $z$ [m]")
axs[0].plot([], [], color=COLOR["i"], label="pipe-in"); axs[0].plot([], [], color=COLOR["o"], label="pipe-out")
axs[0].plot([], [], color="0.3", label="45 min"); axs[0].plot([], [], color="0.3", ls="-.", label="90 min")
axs[0].legend(loc="center left")
fig.savefig("figuras/fig_condicion_fondo.png")
print("guardada figuras/fig_condicion_fondo.png")
