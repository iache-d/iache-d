"""Figuras de Nu del PI 4.

Lee lo que deja analisis_nu.py (perfiles_ts.npz en cada carpeta, serie.npy, perfiles.npz), así que
funciona con los datos de datos/. Se corre desde esta carpeta:

    python figuras_nu.py

Figuras (carpeta figuras/):
  ts_inicial.png       T_s(z) y el Nu de conducción pura que sale de él
  nu_series.png        series de Nu en Ra = 1e3, 1e4 y 2e5, con la conducción pura de referencia
  nu_malla.png         control de malla en Ra = 1e4 y 2e5
  nu_bordes_sigma.png  free-slip contra no-slip, y sigma~ = 10 contra 60
  escalamiento.png     <Nu> y <Nu>/<Nu_1D> contra Ra
  balance_flujo.png    hacia dónde va el calor: flujo convectivo y balance de energía
"""
import os
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
PI4 = AQUI
sys.path.insert(0, str(PI4))

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

import analisis_nu as A
import nusselt

FIG = AQUI / "figuras"
FIG.mkdir(exist_ok=True)
MAPA = "inferno"
# Okabe-Ito, para casos sin orden (mallas, condiciones de borde)
OI = {"negro": "#000000", "naranja": "#E69F00", "celeste": "#56B4E9", "verde": "#009E73",
      "azul": "#0072B2", "bermellon": "#D55E00", "purpura": "#CC79A7"}
GRIS = "0.55"


def estilo():
    """Heredada de figuras_laminas.py (que a su vez viene del PI 2): figura de 9 x 4
    pulgadas, letra de 16 a 18 puntos, líneas gruesas, sin marco arriba ni a la derecha."""
    mpl.rcParams.update({
        "figure.figsize": (9.0, 4.0), "figure.dpi": 100, "figure.constrained_layout.use": True,
        "figure.constrained_layout.wspace": 0.06,
        "savefig.dpi": 200, "savefig.bbox": "tight",
        "font.family": "sans-serif", "mathtext.fontset": "dejavusans", "font.size": 16,
        "axes.labelsize": 18, "axes.titlesize": 18, "xtick.labelsize": 16, "ytick.labelsize": 16,
        "legend.fontsize": 15, "legend.frameon": False,
        "lines.linewidth": 2.8, "lines.markersize": 9, "axes.linewidth": 1.2,
        "xtick.major.width": 1.2, "ytick.major.width": 1.2, "xtick.major.size": 6,
        "ytick.major.size": 6, "axes.grid": True, "grid.alpha": 0.3, "grid.linewidth": 0.8,
        "axes.spines.top": False, "axes.spines.right": False,
    })


def colores(n):
    """Heredada de figuras_laminas.py: n colores del mapa sin los extremos."""
    return [mpl.colormaps[MAPA](x) for x in np.linspace(0.15, 0.75, n)]


def guardar(fig, nombre):
    """PNG a 200 dpi en figuras/."""
    fig.savefig(FIG / f"{nombre}.png")


def letra(ax, s, dy=8):
    """Letra del panel arriba a la izquierda, fuera de los ejes: a 48 puntos a la izquierda del eje y
    (para no pisar las marcas) y dy puntos sobre el borde de arriba."""
    ax.annotate(f"({s})", xy=(0, 1), xycoords="axes fraction", xytext=(-48, dy),
                textcoords="offset points", ha="left", va="bottom", fontsize=18, fontweight="bold")


def suave(t, y, ancho=5.0):
    """Media móvil de ancho fijo en tiempo (la serie tiene paso variable)."""
    tu = np.arange(t[0], t[-1], 0.05)
    yu = np.interp(tu, t, y)
    n = max(1, int(round(ancho / 0.05)))
    ys = np.convolve(yu, np.ones(n) / n, "valid")
    return tu[(n - 1) // 2:(n - 1) // 2 + len(ys)], ys


def fotos(c, a=None, b=None):
    """Máscara de las fotos en [a, b] (por omisión, la ventana válida del caso). Tolerancia de 0.5
    porque las fotos caen en t = 10k + 0.001 y si no la del borde queda fuera."""
    a = 0.0 if a is None else a
    b = c["t_fin"] if b is None else b
    return (c["t_f"] >= a - 0.5) & (c["t_f"] <= b + 0.5)


def media_fotos(c, a, b):
    m = fotos(c, a, b)
    return np.trapezoid(c["nu_f"][m], c["t_f"][m]) / (c["t_f"][m][-1] - c["t_f"][m][0])


estilo()
C = {n: A.cargar(n) for n in A.CASOS}
R = {n: A.resumen(C[n]) for n in A.CASOS}
COL_RA = dict(zip(("Ra1e3", "Ra1e4", "Ra2e5_tope"), colores(3)))
DT = 3.0                     # ΔT = T_c - T_m del caso (fondo a 1 °C)
# el mismo color para lo mismo en todas las figuras: Ra con inferno; free-slip y sigma~ = 10 aparte
COL_LIBRE, COL_S10, COL_S60 = OI["azul"], OI["verde"], OI["negro"]


# ------------------------------------------------------------ T_s y conducción pura
# (a) T_s en °C sobre la capa de interés. Cada curva se dibuja solo hasta su δ; bajo δ las dos valen
# T_m y se montarían una sobre otra, así que esa parte va como una sola recta gris.
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.5, 4.3), gridspec_kw={"width_ratios": [1, 1.3]})
T_hielo = nusselt.TC / DT
TM = nusselt.TC - DT                                   # 1 °C
Z_MAX = 0.4
eps_s = {}
for sig, col, ls in ((60, COL_S60, "-"), (10, COL_S10, "--")):
    eps = nusselt.epsilon_s(sig, T_hielo - 1)
    eps_s[sig] = eps
    z = np.linspace(0, eps, 400)
    Tfis = nusselt.TC - DT * nusselt.T_s_star(z, sig, T_hielo)
    a1.plot(Tfis, z, color=col, ls=ls, label=rf"$\tilde\sigma = {sig}$")
    a1.hlines(eps, -0.05, TM, color=col, lw=1.0, ls=":")
    a1.plot([TM], [eps], "o", color=col, ms=8, zorder=5)
    a1.annotate(rf"$\delta/L = {eps:.3f}$", (TM, eps), xytext=(9, 0), textcoords="offset points",
                fontsize=14, color=col, va="center")
# T_m = T_c - ΔT = 0.98 °C (las corridas usan ΔT = 3 K exacto), no 1 °C: la marca va en T_m
a1.vlines(TM, min(eps_s.values()), Z_MAX, color=GRIS, lw=2.4)
a1.text(TM + 0.04, 0.36, r"$T_s = T_m$", color="0.35", fontsize=14, va="center")
a1.set_xlim(-0.05, 1.45)
a1.set_xticks([0, 0.5, TM])
a1.set_xticklabels(["0", "0.5", f"{TM:.2f}"])
a1.set_ylim(Z_MAX, 0)
a1.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
a1.set_yticklabels(["0", "0.1", "0.2", "0.3", "0.4"])
a1.set_xlabel(r"Temperatura $T_s$ [°C]")
a1.set_ylabel(r"Profundidad $z/L$")
a1.legend(loc="lower left", bbox_to_anchor=(0.0, 0.02), handlelength=1.8)
letra(a1, "a")
x = np.logspace(-4, -1, 200)                       # t/Ra
for sig, col, ls in ((60, COL_S60, "-"), (10, COL_S10, "--")):
    n1 = A.nu_1d(1.0, sig, nusselt.TC / DT, 5.0, x)
    a2.plot(x, n1, color=col, ls=ls, label=rf"$\tilde\sigma = {sig}$")
for n in ("Ra1e3", "Ra1e4", "Ra2e5_tope"):     # ventanas de <Nu> de cada Ra, en t/Ra
    c = C[n]
    a2.axvspan(c["t_ini"] / c["Ra"], c["t_fin"] / c["Ra"], color=COL_RA[n], alpha=0.22, lw=0)
    a2.text(np.sqrt(c["t_ini"] * c["t_fin"]) / c["Ra"], 3.7,
            {"Ra1e3": r"$Ra = 10^3$", "Ra1e4": r"$Ra = 10^4$", "Ra2e5_tope": r"$Ra = 2{\times}10^5$"}[n],
            ha="center", va="top", rotation=90, fontsize=13, color="0.2")
a2.set_xscale("log")
a2.set_ylim(0.9, 3.8)
a2.set_xlabel(r"Tiempo $t/Ra$")
a2.set_ylabel(r"$Nu_{1D}$")
a2.legend(loc="upper left", bbox_to_anchor=(0.0, 0.62))
letra(a2, "b")
guardar(fig, "ts_inicial")
plt.close(fig)


# ------------------------------------------------------------ series de Nu
def panel_serie(ax, c, col, t_max=None, foto=True, rotulo_1d=True, alfa_inv=0.25):
    ts, ys = suave(c["t_s"], c["nu_s"])
    fin = c["t_fin"]
    ok = ts <= fin
    ax.plot(ts[ok], ys[ok], color=col, lw=1.8)
    ax.plot(ts[~ok], ys[~ok], color=col, lw=1.4, alpha=alfa_inv)
    if foto:
        m = fotos(c)
        ax.plot(c["t_f"][m], c["nu_f"][m], "o", color=col, ms=6, mfc="white", mew=1.6)
    t1 = np.linspace(0, t_max or c["t_s"][-1], 300)[1:]
    ax.plot(t1, A.nu_1d(c["Ra"], c["sigma"], c["T_hielo"], c["H"], t1), color="0.2", lw=1.6, ls="--")
    ax.axvspan(fin, t_max or c["t_s"][-1], color="0.85", alpha=0.6, lw=0)
    ax.hlines(R[c["nombre"]]["nu_f"], c["t_ini"], fin, color=col, lw=4, alpha=0.5)


fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.3), sharey=True)
for a, n, tmax, s in zip(ax, ("Ra1e3", "Ra1e4", "Ra2e5_tope"), (250, 320, 420), "abc"):
    c = C[n]
    panel_serie(a, c, COL_RA[n], tmax)
    a.set_xlim(0, tmax)
    a.set_title({"Ra1e3": r"$Ra = 10^3$", "Ra1e4": r"$Ra = 10^4$", "Ra2e5_tope": r"$Ra = 2\times10^5$"}[n])
    a.set_xlabel(r"Tiempo $t$")
    letra(a, s)
ax[0].set_ylabel(r"$Nu$")
ax[0].set_ylim(0.8, 4.0)
# qué cierra cada ventana (zona gris), según la revisión de cada corrida
ax[0].text(165, 1.15, "agua sobre 4 °C", fontsize=13, color="0.35", ha="center")
ax[1].text(300, 3.3, "fondo\ncontaminado", fontsize=12, color="0.35", ha="center")
ax[2].text(310, 3.3, "divergencia\nnumérica", fontsize=13, color="0.35", ha="center")
ax[1].plot([], [], color="0.2", lw=1.6, ls="--", label="conducción pura")
ax[1].plot([], [], "o", color="0.3", ms=6, mfc="white", mew=1.6, label="tres filas (fotos)")
ax[1].plot([], [], color="0.3", lw=1.8, label="primera fila (serie)")
ax[1].legend(loc="upper left", fontsize=13)
guardar(fig, "nu_series")
plt.close(fig)


# ------------------------------------------------------------ control de malla
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4.2), sharey=True)
for a, grupo, tmax in ((a1, (("Ra1e4", "razón 4", OI["negro"]), ("Ra1e4_tope", "tope", OI["naranja"]),
                             ("Ra1e4_r8", "razón 8", OI["celeste"])), 320),
                       (a2, (("Ra2e5_tope", "tope", OI["naranja"]), ("Ra2e5_r12", "razón 12", OI["azul"]),
                             ("Ra2e5_r4", "razón 4", OI["negro"])), 400)):
    for n, rot, col in grupo:
        c = C[n]
        m = fotos(c)
        a.plot(c["t_f"][m], c["nu_f"][m], "-o", color=col, ms=5, lw=1.8, label=rot)
    c0 = C[grupo[0][0]]
    t1 = np.linspace(0, tmax, 300)[1:]
    a.plot(t1, A.nu_1d(c0["Ra"], c0["sigma"], c0["T_hielo"], c0["H"], t1), color="0.2", lw=1.4, ls="--")
    a.set_xlim(0, tmax)
    a.set_xlabel(r"Tiempo $t$")
    a.legend(loc="upper left", fontsize=13, title="malla", title_fontsize=13)
a1.set_title(r"$Ra = 10^4$")
a2.set_title(r"$Ra = 2\times10^5$")
a1.set_ylabel(r"$Nu$ (tres filas)")
a1.set_ylim(0.8, 3.6)
letra(a1, "a")
letra(a2, "b")
guardar(fig, "nu_malla")
plt.close(fig)


# ------------------------------------------------------------ bordes y sigma
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4.2))
for n, rot, col in (("Ra1e4", "no-slip", OI["negro"]), ("libre", "free-slip", COL_LIBRE)):
    c = C[n]
    ts, ys = suave(c["t_s"], c["nu_s"])
    ok = ts <= c["t_fin"]
    a1.plot(ts[ok], ys[ok], color=col, lw=1.4, alpha=0.6)
    m = fotos(c)
    a1.plot(c["t_f"][m], c["nu_f"][m], "o", color=col, ms=6, mfc="white", mew=1.6)
    # sin la barra del promedio: el valor reportado va en el texto.
    # El rótulo de no-slip va un poco abajo para no cruzarse con la curva sin convección
    a1.text(c["t_fin"] + 4, R[n]["nu_f"] - (0.25 if n == "Ra1e4" else 0), rot,
            color=col, fontsize=13, va="center")
a1.plot(C["Ra1e4"]["t_1d"], C["Ra1e4"]["nu_1d"], color="0.2", lw=1.6, ls="--",
        label="sin convección")
a1.legend(loc="upper left", fontsize=13)
a1.set_xlim(0, 360)
a1.set_ylim(0.8, 5)
a1.set_xlabel(r"Tiempo $t$")
a1.set_ylabel(r"$Nu$")
a1.set_title(r"$Ra = 10^4$, $\tilde\sigma = 60$")
letra(a1, "a")
for n, rot, col in (("Ra1e4", r"$\tilde\sigma = 60$", COL_RA["Ra1e4"]), ("s10", r"$\tilde\sigma = 10$", COL_S10)):
    c = C[n]
    m = fotos(c)
    a2.plot(c["t_f"][m], c["nu_f"][m], "-", color=col, lw=2.0, label=rot)
    a2.plot(c["t_1d"], c["nu_1d"], color=col, lw=1.4, ls="--")
a2.plot([], [], color="0.2", lw=1.4, ls="--", label="sin convección")
a2.set_xlim(0, 1300)
a2.set_ylim(0.8, 2.6)
a2.set_xlabel(r"Tiempo $t$")
a2.set_title(r"$Ra = 10^4$, no-slip")
a2.legend(loc="upper left")
letra(a2, "b")
guardar(fig, "nu_bordes_sigma")
plt.close(fig)


# ------------------------------------------------------------ escalamiento
ra = np.array([1e3, 1e4, 2e5])
nus = ["Ra1e3", "Ra1e4", "Ra2e5_tope"]
nu = np.array([R[n]["nu_f"] for n in nus])
n1 = np.array([R[n]["nu_1d"] for n in nus])
# barra: dispersión entre ventanas de 20 y, en 2e5, hacia arriba la diferencia con la malla razón 4
# en la misma ventana que la tope (150-200); la razón 4 no resuelve la capa bajo el hielo
ct = C["Ra2e5_tope"]
nu_r4_igual = media_fotos(C["Ra2e5_r4"], ct["t_ini"], ct["t_fin"])
print(f"Ra 2e5 en t = {ct['t_ini']}-{ct['t_fin']}: tope {R['Ra2e5_tope']['nu_f']:.2f}, razón 4 {nu_r4_igual:.2f} "
      f"({nu_r4_igual / R['Ra2e5_tope']['nu_f'] - 1:+.0%})")
alto = np.array([R["Ra1e3"]["v_std"], max(R["Ra1e4"]["v_std"], abs(R["Ra1e4"]["nu_f"] - R["Ra1e4_tope"]["nu_f"])),
                 nu_r4_igual - R["Ra2e5_tope"]["nu_f"]])
bajo = np.array([R["Ra1e3"]["v_std"], R["Ra1e4"]["v_std"], R["Ra2e5_tope"]["v_std"]])
beta_nu, a_nu = np.polyfit(np.log(ra), np.log(nu), 1)
beta_r, a_r = np.polyfit(np.log(ra), np.log(nu / n1), 1)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4.3))
# el cuadrado de conducción va más grande y detrás: en Ra = 1e4 coincide con el punto no-slip
h_cond, = a1.plot(ra, n1, "s", color=GRIS, ms=14, mfc="none", mew=1.8, alpha=0.6, zorder=1,
                  label=r"$\langle Nu_{1D}\rangle$ conducción")
h_ns = a1.errorbar(ra, nu, yerr=[bajo, alto], fmt="o", color=OI["negro"], ms=10, capsize=5, lw=1.8,
                   zorder=3, label=r"$\langle Nu\rangle$ no-slip")
h_fs, = a1.plot([1e4], [R["libre"]["nu_f"]], "D", color=COL_LIBRE, ms=10, label="free-slip")
h_s10, = a1.plot([1.18e4], [R["s10"]["nu_f"]], "v", color=COL_S10, ms=10, label=r"$\tilde\sigma = 10$")
a1.set_xscale("log")
a1.set_ylim(0, 4.2)
a1.set_xlabel(r"$Ra$")
a1.set_ylabel(r"$\langle Nu\rangle_\tau$")
a1.legend(handles=[h_ns, h_cond, h_fs, h_s10], loc="lower center", ncol=2, fontsize=12.5, columnspacing=0.8, handletextpad=0.3)
letra(a1, "a")
rr = np.logspace(2.8, 5.5, 50)
a2.errorbar(ra, nu / n1, yerr=[bajo / n1, alto / n1], fmt="o", color=OI["negro"], ms=10, capsize=5, lw=1.8)
a2.plot(rr, np.exp(a_r) * rr**beta_r, color=OI["negro"], lw=1.4, ls="--",
        label=rf"$\propto Ra^{{{beta_r:.2f}}}$")
a2.plot([1e4], [R["libre"]["nu_f"] / R["libre"]["nu_1d"]], "D", color=COL_LIBRE, ms=10)
# sigma~ = 10 corrido a la derecha (mismo Ra) para que no tape al punto no-slip
a2.plot([1.18e4], [R["s10"]["nu_f"] / R["s10"]["nu_1d"]], "v", color=COL_S10, ms=10)
a2.axhline(1, color=GRIS, lw=1.2, ls=":")
a2.set_xscale("log")
a2.set_yscale("log")
a2.set_yticks([0.5, 1, 2, 3])
a2.set_yticklabels(["0.5", "1", "2", "3"])
a2.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
a2.set_ylim(0.5, 3.5)
a2.set_xlabel(r"$Ra$")
a2.set_ylabel(r"$\langle Nu\rangle / \langle Nu_{1D}\rangle$")
a2.legend(loc="upper left")
letra(a2, "b")
guardar(fig, "escalamiento")
plt.close(fig)
print(f"ajustes: <Nu> ~ Ra^{beta_nu:.3f};  <Nu>/<Nu_1D> ~ Ra^{beta_r:.3f}")
for n in nus + ["libre", "s10", "Ra2e5_r4", "Ra1e4_tope"]:
    print(f"  {n:11s} <Nu> {R[n]['nu_f']:.2f}  Nu_1D {R[n]['nu_1d']:.2f}  cociente {R[n]['nu_f'] / R[n]['nu_1d']:.2f}")


# ------------------------------------------------------------ hacia dónde va el calor
def flujo_medio(nombres):
    """Ra <w'T*'>/sigma~ promediado en la ventana de cada caso; con varios casos (mallas), en la z del
    primero y pesado por el número de fotos."""
    z0, suma, n_tot = C[nombres[0]]["z"], 0.0, 0
    for n in nombres:
        c = C[n]
        m = fotos(c, c["t_ini"], c["t_fin"])
        f = c["Ra"] * c["wpTp"][m].mean(0) / c["sigma"]
        suma = suma + m.sum() * np.interp(z0, c["z"], f)
        n_tot += m.sum()
    return z0, suma / n_tot


fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4.6), gridspec_kw={"width_ratios": [1.15, 1]})
# 2e5: las dos mallas finas bajo el hielo (tope y razón 12, 11 fotos); la razón 4 da un flujo espurio
# en z < 0.03 (-0.4 contra -0.1 de las finas)
for ns, rot, col, ls in ((("Ra1e3",), r"$Ra = 10^3$", COL_RA["Ra1e3"], "-"),
                         (("Ra1e4",), r"$Ra = 10^4$", COL_RA["Ra1e4"], "-"),
                         (("Ra2e5_tope", "Ra2e5_r12"), r"$Ra = 2{\times}10^5$", COL_RA["Ra2e5_tope"], "-"),
                         (("libre",), r"$10^4$, free-slip", COL_LIBRE, "--")):
    zf, f = flujo_medio(ns)
    a1.plot(f, zf, color=col, ls=ls, lw=2.2, label=rot)
zz = np.linspace(0, 5, 300)
a1.plot(-(1 - np.exp(-zz)), zz, color="0.3", lw=1.4, ls=":", label="radiación sobre $z$")
a1.axvline(0, color="0.3", lw=1.0)
a1.set_ylim(5, 0)
a1.set_xlim(-1.05, 0.4)
a1.set_xlabel(r"$Ra\,\langle w'T^{*\prime}\rangle / \tilde\sigma$")
a1.set_ylabel(r"Profundidad $z/L$")
a1.text(0.03, 4.6, "sube\nal hielo", fontsize=13, color="0.3")
a1.text(-0.55, 4.6, "baja", fontsize=13, color="0.3")
a1.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, fontsize=11.5, handlelength=1.4,
           columnspacing=0.8)
letra(a1, "a", dy=34)
casos_b = (("Ra1e3", r"$Ra = 10^3$"), ("Ra1e4", r"$Ra = 10^4$"), ("Ra2e5_tope", r"$Ra = 2{\times}10^5$"),
           ("libre", "free-slip"), ("s10", r"$\tilde\sigma = 10$"))
y = np.arange(len(casos_b))[::-1]
for yi, (n, rot) in zip(y, casos_b):
    c, r = C[n], R[n]
    hielo = r["nu_f"] * c["Fs"] / c["sigma"]
    fondo = -r["fondo"]
    alm = r["almacenado"]
    izq = 0
    for v, col, et in ((hielo, OI["celeste"], "al hielo"), (alm, colores(3)[1], "se almacena"),
                       (fondo, OI["naranja"], "sale por el fondo")):
        a2.barh(yi, v, left=izq, color=col, height=0.65, label=et if yi == y[0] else None)
        if v > 0.09:
            a2.text(izq + v / 2, yi, f"{v:.0%}".replace("%", " %"), ha="center", va="center", fontsize=12,
                    color="white" if col == colores(3)[1] else "black")
        izq += v
a2.set_yticks(y)
a2.set_yticklabels([r for _, r in casos_b])
a2.set_xlim(0, 1.08)
a2.set_xticks([0, 0.5, 1])
a2.set_xticklabels(["0", "50 %", "100 %"])
a2.set_xlabel("Fracción de la radiación absorbida")
a2.grid(False)
a2.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, fontsize=11.5, handlelength=1.2,
          columnspacing=0.8)
letra(a2, "b", dy=34)
guardar(fig, "balance_flujo")
plt.close(fig)
print("listo:", ", ".join(p.name for p in sorted(FIG.glob("*.png"))))
