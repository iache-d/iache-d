"""Figura de la corriente oscura de la SBIG ST-8300, con el estilo de guia-graficos.

Indicador: fracción de píxeles más de 5 veces el ruido de lectura sobre la
mediana de su propio dark (no depende del nivel absoluto del bias)."""
import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits

AQUI = Path(__file__).parent
# Carpeta con las imágenes FITS (no incluidas); se puede indicar otra con ICF210_DATOS.
DATOS = Path(os.environ.get("ICF210_DATOS", AQUI / "datos"))
SALIDA = AQUI / "figuras" / "dark_sbig.png"

bias = [fits.getdata(f).astype(float) for f in sorted((DATOS / "20261016" / "bias").glob("*.fit"))[:2]]
rn = np.std(bias[0] - bias[1]) / np.sqrt(2)
T, f = [], []
for arch in sorted((DATOS / "20261016").glob("dark*/*.fit")):
    d = fits.getdata(arch).astype(float)
    T.append(fits.getheader(arch)["CCD-TEMP"])
    f.append(np.mean(d > np.median(d) + 5 * rn))
T, f = np.array(T), 100 * np.array(f)
b, a = np.polyfit(T, np.log(f), 1)
tt = np.linspace(-22, 12, 100)

mpl.rcParams.update({
    "figure.figsize": (3.35, 2.4), "figure.constrained_layout.use": True,
    "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 9,
    "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "lines.linewidth": 1.3, "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "axes.grid": False,
})
c_dato, c_ajuste = [mpl.colormaps["inferno"](x) for x in (0.15, 0.6)]
fig, ax = plt.subplots()
ax.semilogy(tt, np.exp(a + b * tt), "--", color=c_ajuste,
            label=rf"ajuste: $\times 2$ cada {np.log(2) / b:.1f} °C".replace(".", ","))
ax.semilogy(T, f, "o", ms=4, color=c_dato, label="darks de 180 s")
ax.set(xlabel=r"temperatura del CCD $T$ [°C]", ylabel="píxeles calientes [%]",
       xlim=(-22, 12), xticks=range(-20, 11, 10), ylim=(0.08, 1))
ax.set_yticks([0.1, 0.2, 0.5, 1], labels=["0,1", "0,2", "0,5", "1"])
ax.legend(loc="upper left")
fig.savefig(SALIDA)
print("listo:", SALIDA)
