"""Figura de <Nu>_tau contra Ra, dos paneles, al tamaño de impresión.

(a) Free-slip: histéresis. Tres ramas de este trabajo (desde ruido, 1 pluma por continuación desde 50,
    4 plumas por continuación desde 700, subida y bajada) sobre las curvas de la literatura en
    gris (Hewitt et al.; Otero et al., ramas de 2 y 3 pares).
(b) Free-slip contra no-slip (Brinkman, Da = 1e-3), con Hewitt como referencia.

Nu es el de pared en z = 0, leído de resultados/balance/ (balance.py). Lleno: estacionario; vacío:
oscila, barra = desviación en la ventana.

Las curvas de la literatura (Hewitt et al. 2012; Otero et al. 2004) son datos digitalizados que
no se incluyen en este repositorio. Se leen de la carpeta indicada en la variable de entorno
NU_RA_LITERATURA (archivos <nombre>_x.txt y <nombre>_y.txt); si no está, la figura se dibuja
sin ellas.

Uso (en esta carpeta):  python figura_nu_ra.py
"""
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

LIT = Path(os.environ.get("NU_RA_LITERATURA", "literatura"))
CM = 1 / 2.54
# ejes con margen sobre los datos (Ra 50 a 1450, Nu hasta 14.2 con su barra)
XLIM, YLIM = (40, 1800), (1.0, 18.0)

RUIDO = [(100, "ra100"), (500, "ra500_B_malla_fina_ruido")] + \
        [(R, f"ra{R}_quiebre") for R in (550, 625, 700, 775, 850, 925)] + [(1000, "ra1000_B_largo")]
UNA = [(R, f"ra{R}_subida") for R in (50, 100, 300, 500)]
SUBIDA4 = [(700, "ra700_quiebre")] + [(R, f"ra{R}_subida_rama4") for R in (850, 1000, 1150, 1300, 1450)]
BAJADA4 = [(1000, "ra1000_subida_rama4")] + \
          [(R, f"ra{R}_bajada_rama4") for R in (850, 700, 550, 400, 300, 200, 150, 100, 50)]
NOSLIP = [(R, f"brinkman_ra{R}_da0.001_adherente") for R in (50, 100, 300, 600, 900, 1200)]

C_RUIDO, C_UNA, C_CUATRO, C_NOSLIP = "0.35", "#2B0B57", "#E35932", "#3B9AB2"


def promedio(nombre):
    """<Nu>_tau de pared y su desviacion, desde resultados/balance/<nombre>.npy.

    Ventana: si la corrida paro sola (estacionaria), la ultima foto; si no, desde t = 200 en las
    corridas de t >= 300, o los ultimos 50 en las mas cortas.
    """
    s = np.load(f"resultados/balance/{nombre}.npy")
    t, nu = s[:, 0], s[:, 5]
    if t.max() < 199 or abs(t.max() - round(t.max())) > 1e-6:  # paro sola
        return nu[-1], 0.0
    ventana = nu[t >= (200.0 if t.max() >= 300 else t.max() - 50.0)]
    return ventana.mean(), ventana.std()


def datos(corridas):
    Ra = np.array([r for r, _ in corridas], dtype=float)
    nu, desv = np.array([promedio(n) for _, n in corridas]).T
    return Ra, nu, desv


def literatura(nombre):
    """(x, y) de una curva de la literatura dentro de los ejes, o None si no esta disponible."""
    if not (LIT / f"{nombre}_x.txt").exists():
        return None
    x, y = np.loadtxt(LIT / f"{nombre}_x.txt"), np.loadtxt(LIT / f"{nombre}_y.txt")
    o = np.argsort(x)
    x, y = x[o], y[o]
    # solo lo que cae dentro de los ejes: Hewitt sigue hasta Ra ~ 1e4, fuera de este rango
    dentro = (x >= XLIM[0]) & (x <= XLIM[1]) & (y >= YLIM[0]) & (y <= YLIM[1])
    return x[dentro], y[dentro]


def serie(ax, corridas, color, marca, etiqueta, ms=5, lw=0.9):
    Ra, nu, desv = datos(corridas)
    oscila = desv > 0.02
    ax.plot(Ra, nu, color=color, lw=lw, alpha=0.7, zorder=2)
    ax.plot(Ra[~oscila], nu[~oscila], marca, color=color, ms=ms, label=etiqueta, zorder=4)
    ax.errorbar(Ra[oscila], nu[oscila], yerr=desv[oscila], fmt=marca, ms=ms, mfc="white", mec=color,
                ecolor=color, elinewidth=0.8, capsize=2, zorder=3)
    return Ra, nu


def ejes(ax):
    ax.set(xscale="log", yscale="log", xlabel=r"$Ra$", xlim=XLIM, ylim=YLIM)
    ax.set_xticks([50, 100, 200, 500, 1000], labels=["50", "100", "200", "500", "1000"])
    ax.set_yticks([1, 2, 3, 5, 10], labels=["1", "2", "3", "5", "10"])
    ax.minorticks_off()


if __name__ == "__main__":
    plt.rcParams.update({"font.size": 8, "font.family": "serif", "mathtext.fontset": "cm",
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
                         "legend.fontsize": 6.5, "legend.labelspacing": 0.3})
    # dos figuras separadas, pensadas para ir lado a lado en 13.5 cm
    tam = (6.6 * CM, 5.4 * CM)
    fig_a, a = plt.subplots(figsize=tam, constrained_layout=True)
    fig_b, b = plt.subplots(figsize=tam, constrained_layout=True)

    # (a) histéresis free-slip sobre la literatura; dos leyendas: literatura arriba a la izquierda
    # (zona vacía) y las ramas de este trabajo abajo a la derecha
    lineas = []
    # literatura como puntos (son datos, no una curva establecida), en gris y vacíos
    for nombre, marca, texto in (("hewitt", "^", "Hewitt et al."), ("otero2pair", "D", "Otero et al., 2 pares"),
                                 ("otero3pair", "o", "Otero et al., 3 pares")):
        lit = literatura(nombre)
        if lit is None:
            continue
        lineas += a.plot(*lit, marca, mfc="none", mec="0.6", mew=0.7, ms=3.2, zorder=1, label=texto)
    serie(a, RUIDO, C_RUIDO, "D", "desde ruido", ms=4)
    serie(a, UNA, C_UNA, "o", "1 par")
    serie(a, SUBIDA4, C_CUATRO, "s", r"3 pares $\uparrow$")
    serie(a, BAJADA4, C_CUATRO, "v", r"3 pares $\downarrow$", ms=4, lw=0.6)
    ejes(a)
    a.set_ylabel(r"$\langle Nu \rangle_\tau$")
    propias = [h for h in a.get_legend_handles_labels()[0] if h not in lineas]
    if lineas:
        leyenda = a.legend(handles=lineas, frameon=False, loc="upper left", handlelength=2.2)
        a.add_artist(leyenda)
    else:
        print("sin datos de literatura: ver NU_RA_LITERATURA en el docstring")
    a.legend(handles=propias, frameon=False, loc="lower right", handlelength=1.2)

    # (b) paredes: free-slip sin línea (los puntos vienen de ramas distintas, ver pie de figura)
    lit = literatura("hewitt")
    if lit is not None:
        b.plot(*lit, "^", mfc="none", mec="0.6", mew=0.7, ms=3.2, zorder=1, label="Hewitt et al.")
    for corridas, marca, etiqueta in ((RUIDO + UNA[:1], "D", "free-slip, desde ruido"),
                                      (SUBIDA4[1:] + BAJADA4[:-2], "s", "free-slip, 3 pares")):
        Ra, nu, desv = datos(corridas)
        oscila = desv > 0.02
        b.plot(Ra[~oscila], nu[~oscila], marca, color=C_CUATRO if marca == "s" else C_RUIDO,
               ms=4, label=etiqueta, zorder=4)
        b.errorbar(Ra[oscila], nu[oscila], yerr=desv[oscila], fmt=marca, ms=4, mfc="white",
                   mec=C_CUATRO if marca == "s" else C_RUIDO,
                   ecolor=C_CUATRO if marca == "s" else C_RUIDO, elinewidth=0.8, capsize=2)
    serie(b, NOSLIP, C_NOSLIP, "o", "no-slip, $Da=10^{-3}$")
    ejes(b)
    b.set_ylabel(r"$\langle Nu \rangle_\tau$")
    b.legend(frameon=False, loc="upper left", handlelength=1.8)

    Path("figuras").mkdir(exist_ok=True)
    for fig, nombre in ((fig_a, "nu_vs_ra_histeresis"), (fig_b, "nu_vs_ra_paredes_informe")):
        fig.savefig(f"figuras/{nombre}.pdf")
        fig.savefig(f"figuras/{nombre}.png", dpi=300)
        print(f"figuras/{nombre}.pdf y .png")
