"""Animación del BHE: temperatura en los tubos y el grout durante los primeros 90 min.

Usa resultados_N2048.npz, que guarda la sección 14 de PI2_BHE.ipynb.
El modelo es 1D: cada componente tiene una sola temperatura por profundidad, así que
cada tubo se pinta con un color uniforme a lo ancho. La posición lateral de los tubos
es ilustrativa (el modelo no la usa); los radios son los del modelo.

Uso:  python animacion_bhe.py            -> animacion_bhe.mp4
      python animacion_bhe.py cuadro 22.5 -> figuras/cuadro_22.5min.png (vista previa)

El video necesita ffmpeg instalado y visible en el PATH.
"""
import sys
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.animation import FuncAnimation, FFMpegWriter

# estilo para láminas, el mismo de PI2_BHE.ipynb
mpl.rcParams.update({
    "figure.dpi": 100, "figure.constrained_layout.use": True,
    "savefig.dpi": 150, "savefig.facecolor": "white",
    "font.family": "sans-serif", "mathtext.fontset": "dejavusans", "font.size": 16,
    "axes.labelsize": 18, "axes.titlesize": 18, "xtick.labelsize": 16, "ytick.labelsize": 16,
    "legend.fontsize": 15, "legend.frameon": False,
    "lines.linewidth": 2.8, "axes.linewidth": 1.2,
    "xtick.major.width": 1.2, "ytick.major.width": 1.2, "xtick.major.size": 6,
    "ytick.major.size": 6, "axes.grid": True, "grid.alpha": 0.3, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
})
COLOR = {"i": "#0072B2", "o": "#D55E00", "g": "#000000"}
CMAP = "inferno"

# ---------------------------------------------------------------- datos y geometría
d = np.load("resultados_N2048.npz")
t, z, Ti, To, Tg = d["t"], d["z"], d["Ti"], d["To"], d["Tg"]
L, u, D_f = 1.0, 3.7e-4, 9.2e-8
Ts, Tin = 10.0, 20.0
r, r_b = 0.013, 0.050                 # radio del tubo y de la perforación [m]
xc = {"i": -0.025, "o": 0.025}        # centros de los tubos (ilustrativo)
ESTIRA = 4                            # el pozo completo se dibuja con el ancho x4

def mascaras(x):
    mi = np.abs(x - xc["i"]) <= r
    mo = np.abs(x - xc["o"]) <= r
    return mi, mo

def imagen(n, jz, x):
    mi, mo = mascaras(x)
    img = np.where(mi[None, :], Ti[n, jz, None], np.where(mo[None, :], To[n, jz, None], Tg[n, jz, None]))
    return img

def frente(tt):
    """Centro esperado del frente: baja por el pipe-in y sube por el pipe-out."""
    return (u * tt, "i") if u * tt <= L else (2 * L - u * tt, "o")

# ---------------------------------------------------------------- figura
fig = plt.figure(figsize=(14, 7.5))
gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.25, 1.6])
a1, a2, a3 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2])

# (a) pozo completo, ancho exagerado
x1 = np.linspace(-r_b, r_b, 161)
jz1 = np.arange(0, z.size, 2)
# x en cm y z en m: a escala real 1 m de z mide lo mismo que 100 cm de x (aspect = 100);
# con el ancho exagerado ESTIRA veces, aspect = 100/ESTIRA
im1 = a1.imshow(imagen(0, jz1, x1), extent=(-r_b * 100, r_b * 100, L, 0), aspect=100 / ESTIRA,
                cmap=CMAP, vmin=Ts, vmax=Tin, interpolation="nearest")
for k in "io":
    a1.add_patch(Rectangle(((xc[k] - r) * 100, 0), 2 * r * 100, L, fill=False, ec="0.75", lw=1.0))
a1.set(xlabel="x [cm]", ylabel="profundidad z [m]", xticks=[-5, 0, 5], yticks=[0, 0.25, 0.5, 0.75, 1.0])
a1.grid(False)
a1.text(0.5, 1.01, f"pozo (ancho ×{ESTIRA})", transform=a1.transAxes, ha="center", va="bottom", fontsize=15)
a1.text(xc["i"] * 100, 0.96, "in\n↓", ha="center", va="bottom", fontsize=13, color="white")
a1.text(xc["o"] * 100, 0.96, "out\n↑", ha="center", va="bottom", fontsize=13, color="white")
VENT = 0.06                                          # medio alto de la ventana del acercamiento [m]
caja = Rectangle((-r_b * 100, 0), 2 * r_b * 100, 2 * VENT, fill=False, ec="white", lw=1.6, ls="--")
a1.add_patch(caja)

# (b) acercamiento a escala real
x2 = np.linspace(-r_b, r_b, 241)
im2 = a2.imshow(imagen(0, np.arange(z.size), x2), extent=(-r_b * 100, r_b * 100, L * 100, 0),
                cmap=CMAP, vmin=Ts, vmax=Tin, interpolation="bilinear")
a2.set_aspect("equal")
for k in "io":
    a2.add_patch(Rectangle(((xc[k] - r) * 100, 0), 2 * r * 100, L * 100, fill=False, ec="0.75", lw=1.0))
a2.set(xlabel="x [cm]", ylabel="z [cm]")
a2.grid(False)
a2.text(0.5, 1.01, "acercamiento, escala real", transform=a2.transAxes, ha="center", va="bottom", fontsize=15)
barra, = a2.plot([], [], color="white", lw=3, solid_capstyle="butt")
txt_barra = a2.text(0.03, 0.97, "", transform=a2.transAxes, color="white", fontsize=14, ha="left", va="top")
cb = fig.colorbar(im2, ax=a2, location="bottom", shrink=0.9, pad=0.02)
cb.set_label(r"temperatura [°C]")

# (c) perfiles
lin = {k: a3.plot([], [], color=COLOR[k], label=lab)[0]
       for k, lab in (("i", "pipe-in"), ("o", "pipe-out"), ("g", "grout"))}
lin_f = a3.axhline(0, color="0.4", ls="--", lw=2.0)
a3.set(xlim=(Ts - 0.3, Tin + 0.3), ylim=(L, 0), xlabel="temperatura [°C]", ylabel="z [m]",
       xticks=[10, 12.5, 15, 17.5, 20], yticks=[0, 0.25, 0.5, 0.75, 1.0])
a3.legend(loc="lower right")
titulo = a3.text(0.0, 1.01, "", transform=a3.transAxes, ha="left", va="bottom", fontsize=17)

def dibujar(tt):
    n = int(round(tt / (t[1] - t[0])))
    tt = t[n]
    zf, k = frente(tt)
    im1.set_data(imagen(n, jz1, x1))
    # ventana centrada en el frente, sin salirse del pozo
    zc = np.clip(zf, VENT, L - VENT)
    caja.set_y(zc - VENT)
    jz2 = np.flatnonzero((z >= zc - VENT - 1e-9) & (z <= zc + VENT + 1e-9))
    im2.set_data(imagen(n, jz2, x2))
    im2.set_extent((-r_b * 100, r_b * 100, z[jz2[-1]] * 100, z[jz2[0]] * 100))
    a2.set_ylim(z[jz2[-1]] * 100, z[jz2[0]] * 100)
    # barra de difusión sqrt(2 D_f t), junto al tubo donde está el frente
    ell = np.sqrt(2 * D_f * tt)
    xb = (xc[k] + (r + 0.006) * (1 if k == "o" else -1)) * 100
    barra.set_data([xb, xb], [(zf - ell / 2) * 100, (zf + ell / 2) * 100])
    txt_barra.set_text(rf"barra: $\sqrt{{2D_f t}}$ = {1000 * ell:.0f} mm" + "\n" + rf"tubo: $2r$ = {2000 * r:.0f} mm")
    for kk, T in (("i", Ti), ("o", To), ("g", Tg)):
        lin[kk].set_data(T[n], z)
    lin_f.set_ydata([zf, zf])
    titulo.set_text(rf"$t$ = {tt / 60:4.1f} min    $ut$ = {u * tt:.2f} m")
    return im1, im2, caja, barra, txt_barra, *lin.values(), lin_f, titulo

if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "cuadro":
        tm = float(sys.argv[2])
        dibujar(tm * 60)
        fig.savefig(f"figuras/cuadro_{tm:g}min.png")
    else:
        tiempos = np.arange(0.5, 90.01, 0.5) * 60          # cada 30 s, 180 cuadros
        anim = FuncAnimation(fig, lambda i: dibujar(tiempos[i]), frames=len(tiempos), blit=False)
        anim.save("animacion_bhe.mp4", writer=FFMpegWriter(fps=15, bitrate=3000))
