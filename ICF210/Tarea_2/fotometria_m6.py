"""Calibración básica, fotometría de apertura e imagen RGB del cúmulo M6
(SBIG ST-8300, -20 °C, 16-10-2026 00:37 UT).

Calibración (no se tomaron flats):
    I_cal = I_cruda - B - (D_-20 - B) * t / 180
con B el bias maestro y D_-20 la mediana de los darks de 180 s a -20 °C.
El bias es de ~10 °C, así que puede quedar un corrimiento de nivel constante;
no afecta la fotometría porque el cielo se resta localmente con un anillo.
"""
import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.visualization import make_lupton_rgb
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry
from photutils.detection import DAOStarFinder
from photutils.background import Background2D

AQUI = Path(__file__).parent
# Carpeta con las imágenes FITS (no incluidas); se puede indicar otra con ICF210_DATOS.
DATOS = Path(os.environ.get("ICF210_DATOS", AQUI / "datos"))
FIGURAS = AQUI / "figuras"
SAT = 60000  # ADU: sobre esto se considera saturado

B = np.median([fits.getdata(f).astype(float) for f in sorted((DATOS / "20261016" / "bias").glob("*.fit"))], axis=0)
D = np.median([fits.getdata(f).astype(float) for f in sorted((DATOS / "20261016" / "dark-20").glob("*.fit"))], axis=0)
corriente = (D - B) / 180.0

img, cruda = {}, {}
for filtro, nombre in [("R", "01_M6_R_20s.fit"), ("G", "02_M6_G_30s.fit"), ("B", "03_M6_B_30s.fit")]:
    d = fits.getdata(DATOS / "20261015" / nombre).astype(float)
    t = fits.getheader(DATOS / "20261015" / nombre)["EXPTIME"]
    cruda[filtro] = d
    img[filtro] = (d - B - corriente * t) / t  # en ADU/s, para comparar filtros con distinto tiempo


def desplazamiento(a, b, n=4):
    """Corrimiento entero (dy, dx) de b respecto de a, por correlación cruzada con FFT."""
    a, b = a[::n, ::n], b[::n, ::n]
    a, b = a - np.median(a), b - np.median(b)
    c = np.fft.ifft2(np.fft.fft2(a) * np.conj(np.fft.fft2(b))).real
    dy, dx = np.unravel_index(np.argmax(c), c.shape)
    dy = dy - c.shape[0] if dy > c.shape[0] // 2 else dy
    dx = dx - c.shape[1] if dx > c.shape[1] // 2 else dx
    return dy * n, dx * n


for f in ("R", "B"):
    dy, dx = desplazamiento(img["G"], img[f])
    print(f"Corrimiento de {f} respecto de G: dy = {dy}, dx = {dx} px")
    img[f] = np.roll(img[f], (dy, dx), axis=(0, 1))
    cruda[f] = np.roll(cruda[f], (dy, dx), axis=(0, 1))

# Detección en G y selección de estrellas aisladas, no saturadas y lejos del borde.
_, med, std = sigma_clipped_stats(img["G"])
src = DAOStarFinder(fwhm=5, threshold=30 * std)(img["G"] - med)
pos = np.transpose([src["xcentroid"], src["ycentroid"]])
r_ap, r_in, r_out = 8, 14, 22
ny, nx = img["G"].shape
borde = (pos[:, 0] > 50) & (pos[:, 0] < nx - 50) & (pos[:, 1] > 50) & (pos[:, 1] < ny - 50)
dist = np.sqrt(((pos[:, None, :] - pos[None, :, :]) ** 2).sum(-1)) + np.eye(len(pos)) * 1e9
aislada = dist.min(axis=1) > r_out
pico = np.array([max(cruda[f][int(round(y)) - 3:int(round(y)) + 4, int(round(x)) - 3:int(round(x)) + 4].max()
                     for f in cruda) if b else 0 for (x, y), b in zip(pos, borde)])
ok = borde & aislada & (pico < SAT)
pos = pos[ok]
print(f"Estrellas detectadas: {len(src)}; aisladas y sin saturar: {len(pos)}")

ap = CircularAperture(pos, r=r_ap)
an = CircularAnnulus(pos, r_in=r_in, r_out=r_out)
mag = {}
for f, im in img.items():
    cielo = np.array([sigma_clipped_stats(m.multiply(im)[m.data > 0])[1] for m in an.to_mask()])
    neto = aperture_photometry(im, ap)["aperture_sum"] - cielo * ap.area
    mag[f] = np.where(neto > 0, -2.5 * np.log10(np.clip(neto, 1e-9, None)), np.nan)

orden = np.argsort(mag["G"])[:10]
print(f"\n{'#':>2} {'x':>7} {'y':>7} {'m_R':>7} {'m_G':>7} {'m_B':>7} {'B-R':>6}")
for i, k in enumerate(orden):
    print(f"{i + 1:2d} {pos[k, 0]:7.1f} {pos[k, 1]:7.1f} {mag['R'][k]:7.2f} {mag['G'][k]:7.2f} "
          f"{mag['B'][k]:7.2f} {mag['B'][k] - mag['R'][k]:6.2f}")
np.savetxt(AQUI / "m6_fotometria.txt",
           np.column_stack([pos, mag["R"], mag["G"], mag["B"]]), fmt="%.3f",
           header="x y m_R m_G m_B  (magnitudes instrumentales con flujo en ADU/s)")

# --- Figuras con el estilo de guia-graficos ---
mpl.rcParams.update({
    "figure.constrained_layout.use": True, "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 9,
    "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "lines.linewidth": 1.3, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
})


def norm(a):
    lo, hi = np.percentile(a, [40, 99.9])
    return np.clip((a - lo) / (hi - lo), 0, 1)


# Sin flats, cada filtro tiene un gradiente de fondo distinto: se resta un fondo suave
# (malla de 128 px) solo para la imagen en color. La fotometría no lo usa.
plano = {f: im - Background2D(im, (128, 128), filter_size=(3, 3)).background for f, im in img.items()}
rgb = make_lupton_rgb(norm(plano["R"]), norm(plano["G"]), norm(plano["B"]), stretch=0.6, Q=6)
fig, ax = plt.subplots(figsize=(4.8, 3.6))
ax.imshow(rgb, origin="lower")
for i, k in enumerate(orden):
    ax.add_patch(plt.Circle(pos[k], 30, fill=False, color="w", lw=0.6))
    ax.text(pos[k, 0] + 40, pos[k, 1] + 40, str(i + 1), color="w", fontsize=6)
ax.set_axis_off()
fig.savefig(FIGURAS / "m6_rgb.png")

fig, ax = plt.subplots(figsize=(3.35, 2.4))
color = mag["B"] - mag["R"]
ax.plot(color, mag["G"], "o", ms=2.5, color=mpl.colormaps["inferno"](0.15))
ax.invert_yaxis()
ax.set(xlabel=r"color instrumental $m_B - m_R$", ylabel=r"$m_G$ instrumental")
fig.savefig(FIGURAS / "m6_cmd.png")
print("Figuras guardadas en figuras/")
