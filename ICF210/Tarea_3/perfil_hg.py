"""Perfil del espectro de mercurio y calibración en longitud de onda.

Lee la foto del espectro (datos/hg2.jpg), promedia las filas que lo contienen,
ajusta una gaussiana a cada una de las cuatro líneas y calibra píxel contra
longitud de onda. Los píxeles se refieren a una imagen de 1600 px de ancho: si la
foto tiene otro tamaño, se reescala antes de medir.

Uso:  python perfil_hg.py            (usa datos/hg2.jpg)
      python perfil_hg.py otra.jpg
"""
import sys
from pathlib import Path
from PIL import Image
import numpy as np
from scipy.optimize import curve_fit
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

AQUI = Path(__file__).parent
foto = sys.argv[1] if len(sys.argv) > 1 else AQUI / "datos" / "hg2.jpg"
img = Image.open(foto).convert("RGB")
if img.width != 1600:
    img = img.resize((1600, round(img.height * 1600 / img.width)), Image.LANCZOS)
im = np.asarray(img).astype(float)

# Perfil: suma de R+G+B promediada en las filas del espectro, menos un fondo (percentil 20).
x0, x1, y0, y1 = 780, 1180, 340, 470
prof = im[y0:y1, x0:x1].sum(axis=2).mean(axis=0)
X = np.arange(x0, x1)
I = prof - np.percentile(prof, 20)

# Centro y ancho a media altura de cada línea, con un ajuste gaussiano en +-15 px.
g = lambda x, a, m, s, c: a * np.exp(-(x - m)**2 / (2 * s**2)) + c
cent, fw = [], []
for guess in (861, 900, 1047, 1097):
    s = (X > guess - 15) & (X < guess + 15)
    p, _ = curve_fit(g, X[s], I[s], p0=[I[s].max(), guess, 4, 0])
    cent.append(p[1]); fw.append(2.355 * abs(p[2]))
cent, fw = np.array(cent), np.array(fw)

# Líneas del Hg [nm]; 578.0 es el promedio del doblete 577.0/579.1, que no se resuelve.
lam = np.array([404.66, 435.83, 546.07, 578.0])
c = np.polyfit(cent, lam, 1)
res = lam - np.polyval(c, cent)
print("centros [px]", np.round(cent, 1))
print("dispersión [nm/px]", round(c[0], 4), "a0 [nm]", round(c[1], 1))
print("residuos [nm]", np.round(res, 2), "rms", round(np.sqrt((res**2).mean()), 2))
print("FWHM [nm]", np.round(fw * c[0], 1), "R", np.round(lam / (fw * c[0]), 0))

# Término cuadrático: solo indica que la relación no es exactamente lineal. Con 4 puntos
# y 3 parámetros queda un grado de libertad, así que no sirve para estimar el error.
c2 = np.polyfit(cent, lam, 2)
res2 = lam - np.polyval(c2, cent)
print("ajuste cuadrático: residuos [nm]", np.round(res2, 2), "rms", round(np.sqrt((res2**2).mean()), 2))

mpl.rcParams.update({
    "figure.figsize": (3.35, 2.3), "figure.constrained_layout.use": True,
    "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 9,
    "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "lines.linewidth": 1.0, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
})
fig, ax = plt.subplots()
ax.plot(X, I / I.max(), color="k")
for xc, l, col, ha in zip(cent, ["404,7", "435,8", "546,1", "577/579"],
                          ["#5b3fd1", "#1f5bd6", "#2a9d3a", "#c9a400"],
                          ["right", "left", "right", "left"]):
    ax.axvline(xc, color=col, ls="--", lw=0.7)
    ax.text(xc + (-3 if ha == "right" else 3), 1.04, l, ha=ha, fontsize=7, color=col)
ax.set(xlabel="píxel $X$", ylabel="intensidad normalizada", xlim=(x0, x1), ylim=(-0.2, 1.15))
ax.set_yticks([0, 0.5, 1], labels=["0", "0,5", "1"])
sec = ax.secondary_xaxis("top", functions=(lambda x: np.polyval(c, x), lambda l: (l - c[1]) / c[0]))
sec.set_xlabel(r"longitud de onda $\lambda$ [nm]")
fig.savefig(AQUI / "figuras" / "perfil_hg.png")
print("figura guardada en figuras/perfil_hg.png")
