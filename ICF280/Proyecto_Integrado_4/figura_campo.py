"""Campos de plumas del PI 4: arma figuras/campo_plumas.png con las dos capturas de ParaView.

Las capturas (figuras/campo_50.png y campo_200.png, 1500 x 1500) son de out_ts_Ra1e4_r4/vtu/campos.pvd
con Transform (escala 1, -1, 1, para dejar el hielo arriba), Calculator Tprima = -Tp (positivo = agua
más tibia, porque en T* lo tibio es negativo), mapa Cool to Warm y escala fija de -0.15 a 0.15.

Este script no toca los datos: recorta el dominio de cada captura, le pone ejes en x/L y z/L, y
dibuja una sola barra de color con los colores leídos de la barra de la propia captura (así calza
exacto con lo que pintó ParaView). Las posiciones en píxeles se midieron en las capturas (07-dic);
si se rehacen con otra vista o resolución, hay que medirlas de nuevo (el script avisa si no calzan).

Uso (desde esta carpeta):
    python figura_campo.py
"""
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.image as mimg
import matplotlib.pyplot as plt
import numpy as np

AQUI = Path(__file__).resolve().parent
FIG = AQUI / "figuras"
LX, H, ESCALA = 5.0, 5.0, 0.15

# píxeles medidos en las capturas: dominio (filas, columnas) y barra de color de ParaView
DOM_F, DOM_C = (272, 1147), (97, 973)
BARRA_F, BARRA_C = (986, 1480), 1288


def estilo():
    """El mismo de figuras_nu.py (heredado de figuras_laminas.py y del PI 2)."""
    mpl.rcParams.update({
        "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight",
        "font.family": "sans-serif", "mathtext.fontset": "dejavusans", "font.size": 16,
        "axes.labelsize": 18, "axes.titlesize": 18, "xtick.labelsize": 16, "ytick.labelsize": 16,
        "axes.linewidth": 1.2, "xtick.major.width": 1.2, "ytick.major.width": 1.2,
        "xtick.major.size": 6, "ytick.major.size": 6,
    })


def recortar(nombre):
    a = mimg.imread(FIG / nombre)[:, :, :3]
    # comprobación: fuera del dominio, junto a sus bordes, tiene que haber blanco
    if not (a[DOM_F[0] - 3, DOM_C[0]:DOM_C[1]].min() > 0.97 and a[DOM_F[0]:DOM_F[1], DOM_C[1] + 3].min() > 0.97):
        raise SystemExit(f"{nombre}: el dominio no está donde se midió; medir de nuevo DOM_F y DOM_C")
    # un píxel adentro, para no arrastrar el borde gris del dominio
    return a, a[DOM_F[0] + 1:DOM_F[1], DOM_C[0] + 1:DOM_C[1]]


def mapa_de_la_captura(a):
    """Colores de la barra de ParaView, de -ESCALA (abajo) a +ESCALA (arriba)."""
    col = a[BARRA_F[0] + 2:BARRA_F[1] - 1, BARRA_C][::-1]
    return mpl.colors.LinearSegmentedColormap.from_list("paraview_cool_to_warm", col)


estilo()
a50, c50 = recortar("campo_50.png")
_, c200 = recortar("campo_200.png")
mapa = mapa_de_la_captura(a50)

fig, ax = plt.subplots(1, 2, figsize=(10.6, 4.9), sharey=True,
                       gridspec_kw={"wspace": 0.08}, layout="constrained")
for a, img, t, s in ((ax[0], c50, 50, "a"), (ax[1], c200, 200, "b")):
    a.imshow(img, extent=(0, LX, H, 0), interpolation="antialiased")
    a.set_aspect("equal")
    a.set_xticks([0, 1, 2, 3, 4, 5])
    a.set_yticks([0, 1, 2, 3, 4, 5])
    a.set_xlabel(r"$x/L$")
    a.set_title(rf"$t = {t}$")
    a.annotate(f"({s})", xy=(0, 1), xycoords="axes fraction", xytext=(-40, 8),
               textcoords="offset points", ha="left", va="bottom", fontsize=18, fontweight="bold")
    a.text(0.98 * LX, -0.12, "hielo", ha="right", va="bottom", fontsize=13, color="0.35")
ax[0].set_ylabel(r"Profundidad $z/L$")
cb = fig.colorbar(mpl.cm.ScalarMappable(mpl.colors.Normalize(-ESCALA, ESCALA), mapa), ax=ax,
                  shrink=0.92, pad=0.02, aspect=22)
cb.set_ticks([-0.15, -0.1, -0.05, 0, 0.05, 0.1, 0.15])
cb.set_ticklabels(["−0.15", "−0.1", "−0.05", "0", "0.05", "0.1", "0.15"])
cb.set_label(r"$T'/\Delta T$")
fig.savefig(FIG / "campo_plumas.png")
if os.environ.get("VISTA"):
    fig.savefig(Path(os.environ["VISTA"]) / "campo_plumas.png", dpi=80)
print("listo: figuras/campo_plumas.png")
