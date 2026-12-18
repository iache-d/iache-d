"""Figuras complementarias del PI 4: inicio de las plumas, regiones, ondas internas, verificación
quiescente, esquema del montaje y fondo a 1 °C contra 4 °C.

Necesita las corridas largas completas (con sus campos_XXXX.h5), que no se incluyen en el
repositorio: se leen de la carpeta indicada en la variable de entorno PI4_DATOS.

Lee lo que ya guardaron las corridas (perfiles.npz, serie.npy y los campos_XXXX.h5), así que no corre
el solver. Necesita h5py y scipy, y se corre desde esta carpeta:

    python figuras_laminas.py

Corridas que usa:
  out_ref_semi     referencia, Ra = 2e5, sigma = 30, H = 5, Lx = 10, hasta t = 2200
  out_pura_prueba  agua pura, Ra = 5e5, sigma = 60, Lx = 5, malla gruesa, hasta t = 1000
  out_pura_fina    agua pura, misma corrida con la malla fina, hasta t = 1000
  out_pura         agua pura, malla fina, corrida larga; divergió en t = 2044, se usa hasta t = 2000
  out_ondas.npz    sondas del reinicio de out_ref_semi desde t = 1500 (ondas_reinicio.py)
"""
import os
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
PI4 = Path(os.environ.get("PI4_DATOS", AQUI / "datos"))
sys.path.insert(0, str(AQUI))

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

import quiescente
import tramos

FIG = AQUI / "figuras"
FIG.mkdir(exist_ok=True)
MAPA = "inferno"

# escala de tiempo L/uc en segundos: L = 1 m para la referencia, L = 2 m para agua pura
ESCALA = {"ref": 36.9, "pura": 36.9 * np.sqrt(2.0)}
# Smith et al., ec. 5.17, en horas
SMITH_T1 = {"ref": (7.3, 7.3), "pura": (13.2, 13.6)}


def estilo():
    """Heredada de pi2_calor.py del PI 2: figura de
    9 x 4 pulgadas, letra de 16 a 18 puntos, líneas gruesas, sin marco arriba ni a la derecha."""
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
    """Heredada de pi2_calor.py: n colores del mapa sin los extremos (el negro y el amarillo pálido
    se pierden)."""
    return [mpl.colormaps[MAPA](x) for x in np.linspace(0.15, 0.75, n)]


# out_pura divergió en t = 2044 (28-nov): la foto 204 ya está contaminada y desde
# t ~ 2010 hay precursores (div/max|u| sube de ~6 a 9.8, |<w>| se duplica, flujo positivo en el
# fondo): se usa hasta la foto 200 (t = 2000)
ULTIMA_FOTO = {"out_pura": 200}
T_MAX = {"out_pura": 2000.5}


def cargar(carpeta):
    d = dict(np.load(PI4 / carpeta / "perfiles.npz"))
    s = np.load(PI4 / carpeta / "serie.npy")
    if carpeta in T_MAX:
        m = d["t"] <= T_MAX[carpeta]
        for k in ("t", "T", "wrms", "wT"):
            d[k] = d[k][m]
        s = s[s[:, 0] <= T_MAX[carpeta]]
    return d, s


def t1_simulado(s):
    """Pico de d ln E_k / dt (definición de Smith), como en robustez.py."""
    g = np.gradient(np.log(s[:, 1]), s[:, 0])
    return s[np.argmax(np.where(s[:, 0] > 100, g, -np.inf)), 0]


def perfiles_h5(carpeta):
    """Promedios horizontales exactos desde los campos guardados (campos_XXXX.h5): la malla es
    estructurada, así que los nodos forman filas de z constante y el promedio en x es un trapecio
    por fila. Guarda <w>, <T>, <wT>, <w'T'> = <wT> - <w><T> y w_rms en perfiles_h5.npz.

    Hace falta porque el <wT> de perfiles.npz incluye <w><T>, y <w>(z), que con paredes debería ser
    cero, vale hasta 1e-3 (error de divergencia de la proyección): ese término
    era ~10 a 50 veces el flujo convectivo <w'T'>."""
    cache = PI4 / carpeta / "perfiles_h5.npz"
    fotos = sorted((PI4 / carpeta).glob("campos_*.h5"))
    if carpeta in ULTIMA_FOTO:
        fotos = fotos[:ULTIMA_FOTO[carpeta] + 1]
    if cache.exists() and len(np.load(cache)["t"]) == len(fotos):
        return dict(np.load(cache))
    with h5py.File(fotos[0], "r") as f:
        X = f["Mesh/mesh/geometry"][:]
    zr = np.round(X[:, 1], 7)
    zs = np.unique(zr)
    fila = np.searchsorted(zs, zr)
    peso = np.zeros(len(X))
    for j in range(len(zs)):
        m = np.where(fila == j)[0]
        o = m[np.argsort(X[m, 0])]
        dx = np.diff(X[o, 0])
        p = np.zeros(len(o))
        p[:-1] += dx / 2
        p[1:] += dx / 2
        peso[o] = p / np.ptp(X[o, 0])
    media = lambda a: np.bincount(fila, peso * a, len(zs))
    sal = {k: [] for k in ("t", "w", "T", "wT", "wpTp", "wrms")}
    for fn in fotos:
        with h5py.File(fn, "r") as f:
            k = list(f["Function/u"].keys())[0]
            w = f[f"Function/u/{k}"][:][:, 1]
            T = f[f"Function/T/{list(f['Function/T'].keys())[0]}"][:].ravel()
        mw, mT, mwT = media(w), media(T), media(w * T)
        for clave, v in (("t", float(k.replace("_", "."))), ("w", mw), ("T", mT), ("wT", mwT),
                         ("wpTp", mwT - mw * mT), ("wrms", np.sqrt(media(w * w)))):
            sal[clave].append(v)
    sal = {k: np.array(v) for k, v in sal.items()}
    sal["z"] = zs
    np.savez(cache, **sal)
    return sal


def suavizar(a, ventana=5):
    """Media móvil en el tiempo (eje 0) sobre `ventana` fotos: 50 unidades de tiempo, más que el
    período de las ondas internas (~20), para que sus oscilaciones se cancelen."""
    nucleo = np.ones(ventana) / ventana
    return np.array([np.convolve(a[:, j], nucleo, mode="same") for j in range(a.shape[1])]).T


def frente_calor(p, eps=0.1, w_min=1e-3, colchon=0.0):
    """Frente de las plumas medido con el flujo convectivo <w'T'> (suavizado en el tiempo) y no con
    w_rms: bajo las plumas hay ondas internas que mueven el agua sin transportar calor neto.
    En las plumas <w'T*'> < 0 (baja agua de T* menor, más tibia y más densa: calor hacia abajo), así
    que se usa f = -<w'T*'>. Frente = primera z bajo el máximo de f donde f cae bajo eps veces ese
    máximo y se mantiene bajo él en los siguientes `colchon` de profundidad (para que una oscilación
    de las ondas no lo arrastre al fondo). El máximo se busca bajo z = 0.2, fuera de la capa
    conductiva bajo el hielo (δ ~ 0.1), donde el flujo convectivo no es el que lleva el calor."""
    z, t = p["z"], p["t"]
    f_s = -suavizar(p["wpTp"])
    frente = np.full(len(t), np.nan)
    for k in range(len(t)):
        if p["wrms"][k].max() < w_min:
            continue
        abajo = z > 0.2
        kmax = np.where(abajo)[0][np.argmax(f_s[k][abajo])]
        umbral = eps * f_s[k][kmax]
        for i in range(kmax + 1, len(z)):
            tramo = (z >= z[i]) & (z <= z[i] + colchon)
            if np.all(f_s[k][tramo] < umbral):
                frente[k] = z[i]
                break
    return frente


def fila_h5(carpeta, n, z0):
    """w y T' = T - promedio de la fila, en la fila de nodos más cercana a z0, ordenados en x."""
    with h5py.File(PI4 / carpeta / f"campos_{n:04d}.h5", "r") as f:
        X = f["Mesh/mesh/geometry"][:]
        k = list(f["Function/u"].keys())[0]
        u = f[f"Function/u/{k}"][:]
    zs = np.unique(np.round(X[:, 1], 6))
    zr = zs[np.argmin(np.abs(zs - z0))]
    m = np.isclose(X[:, 1], zr, atol=1e-6)
    o = np.argsort(X[m, 0])
    return float(k.replace("_", ".")), zr, X[m, 0][o], u[m, 1][o]


estilo()

# ---------------------------------------------------------------- 1. inicio contra Smith
c = colores(2)
fig, eje = plt.subplots()
for (clave, carpeta, nombre), color in zip(
        [("ref", "out_ref_semi", r"$Ra = 2\times10^5$, $\sigma = 30$ ($L$ = 1 m, agua natural)"),
         ("pura", "out_pura", r"$Ra = 5\times10^5$, $\sigma = 60$ ($L$ = 2 m, agua pura)")], c):
    _, s = cargar(carpeta)
    horas = s[:, 0] * ESCALA[clave] / 3600
    m = s[:, 0] <= 1000
    eje.semilogy(horas[m], s[m, 1], color=color, label=nombre)
    t1 = t1_simulado(s[m]) * ESCALA[clave] / 3600
    eje.plot(t1, np.interp(t1, horas, s[:, 1]), "o", color=color, mec="k", zorder=5)
    a, b = SMITH_T1[clave]
    eje.axvspan(a - 0.05, b + 0.05, color=color, alpha=0.3, lw=0)
eje.plot([], [], "o", color="0.5", mec="k", label=r"$t_1$ simulado")
eje.fill_between([], [], color="0.5", alpha=0.3, label=r"$t_1$ de Smith et al. (ec. 5.17)")
eje.set(xlabel="Tiempo [h]", ylabel=r"$E_k$", xlim=(0, 15), ylim=(1e-10, 10))
eje.legend(loc="upper left", fontsize=13)
fig.savefig(FIG / "inicio_smith.pdf")
plt.close(fig)

# ---------------------------------------------------------------- 2 y 3. regiones y estado por tramos
def laminas_regiones_tramos(carpeta, sufijo, tiempos, t_claro=np.inf, t_ini=650):
    """Lámina de regiones (w_rms y flujo convectivo con el frente del calor) y lámina del estado por
    tramos, para una corrida. sufijo: "" para la referencia, "_pura" para agua pura. t_claro: desde
    ahí el ajuste de dos tramos deja de ser único y δ se dibuja como puntos."""
    d, s = cargar(carpeta)
    p = perfiles_h5(carpeta)
    frente_h5 = frente_calor(p)                 # primer cruce bajo 10 %
    frente_hondo = frente_calor(p, colchon=0.3)  # cruce sostenido en 0.3 de profundidad
    t = d["t"]
    frente = np.interp(t, p["t"], frente_h5, left=np.nan, right=np.nan)
    frente[t < p["t"][np.isfinite(frente_h5)][0]] = np.nan
    # δ por el ajuste del estado por tramos (perfil medio de perfiles.npz) hasta el frente del calor
    z = d["z"]
    sigma, T_hielo = float(d["sigma"]), float(d["T"][0, 0])
    delta, Tmez = np.full(len(t), np.nan), np.full(len(t), np.nan)
    for k in range(len(t)):
        if np.isfinite(frente[k]):
            _, delta[k], Tmez[k] = tramos.ajustar(z, d["T"][k], sigma, T_hielo, frente[k])
    np.savez(PI4 / carpeta / "tramos_frente.npz", t=t, delta=delta, T_mezcla=Tmez, frente=frente)

    fig, ejes = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
    pc = ejes[0].pcolormesh(p["t"], p["z"], p["wrms"].T, cmap=MAPA, shading="auto", rasterized=True)
    fig.colorbar(pc, ax=ejes[0], label=r"$w_\mathrm{rms}$")
    f_s = suavizar(p["wpTp"])
    lim = np.nanpercentile(np.abs(f_s), 99.5)
    pc = ejes[1].pcolormesh(p["t"], p["z"], f_s.T, cmap="RdBu_r", vmin=-lim, vmax=lim,
                            shading="auto", rasterized=True)
    cb = fig.colorbar(pc, ax=ejes[1], label=r"$\langle w'T^{*\prime} \rangle$")
    cb.formatter.set_powerlimits((0, 0))
    for e, color in zip(ejes, ("w", "k")):
        e.fill_between(p["t"], frente_h5, frente_hondo, color=color, alpha=0.25, lw=0)
        e.plot(p["t"], frente_h5, color=color, lw=2.2, label="Frente del calor")
        e.set(xlabel=r"$t$", xlim=(t_ini, p["t"].max()))
        e.grid(False)
    ejes[0].set(ylabel=r"Profundidad $z$", ylim=(float(d["H"]), 0),
                title=r"Movimiento, $w_\mathrm{rms}$")
    ejes[1].set(title="Flujo convectivo de calor")
    ejes[1].legend(loc="lower left", fontsize=13, frameon=True)
    fig.savefig(FIG / f"regiones_lamina{sufijo}.pdf")
    plt.close(fig)

    fig, ejes = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw={"width_ratios": [1.2, 1, 1.1]})
    validos = np.where(np.isfinite(delta))[0]
    elegidos = [validos[np.argmin(np.abs(t[validos] - tt))] for tt in tiempos]
    for e, zmax in zip(ejes[:2], (3.0, 0.3)):
        for k, color in zip(elegidos, colores(len(elegidos))):
            m = z <= zmax
            e.plot(d["T"][k][m], z[m], color=color, label=fr"$t$ = {t[k]:.0f}")
            mm = m & (z <= frente[k])
            e.plot(tramos.modelo(z[mm], delta[k], Tmez[k], sigma, T_hielo), z[mm], ":", color="k",
                   lw=2)
        e.set(xlabel=r"$\langle T^* \rangle$", ylim=(zmax, 0))
    ejes[0].plot([], [], ":", color="k", lw=2, label="Ajuste por tramos")
    ejes[0].set(ylabel=r"Profundidad $z$", title="Perfil medio")
    ejes[0].legend(fontsize=12, loc="lower right")
    ejes[1].set(title=r"Bajo el hielo, $z < 0.3$")
    claro = t <= t_claro
    ejes[2].plot(t[claro], delta[claro], color=colores(1)[0])
    ejes[2].plot(t[~claro], delta[~claro], "o", color=colores(1)[0], ms=4, alpha=0.4)
    ejes[2].set(xlabel=r"$t$", ylabel=r"$\delta$", xlim=(t_ini + 50, t.max()),
                title=r"Espesor $\delta$")
    fig.savefig(FIG / f"tramos_lamina{sufijo}.pdf")
    plt.close(fig)


# referencia: hasta t ~ 1700 el ajuste es único; después el perfil bajo el hielo se redondea y el
# ajuste de dos tramos queda con dos mínimos parecidos (δ salta entre 0.09 y 0.12): puntos
laminas_regiones_tramos("out_ref_semi", "", (750, 1000, 1500, 2100), t_claro=1700)
# agua pura (hasta t = 2000): δ crece sin saltos hasta t ~ 1930; después el ajuste salta a ratos
# a un segundo mínimo (δ = 0.071 y 0.058 en t = 1940 y 1980), igual que en la referencia
laminas_regiones_tramos("out_pura", "_pura", (900, 1200, 1600, 2000), t_claro=1930, t_ini=750)


# ---------------------------------------------------------------- 4. ondas internas bajo las plumas
fig, ejes = plt.subplots(1, 2, figsize=(13, 4.2), sharey=False)
for e, z0, titulo in zip(ejes, (2.5, 4.2), ("Zona de plumas", "Bajo las plumas")):
    for n, color, ls in ((150, colores(2)[0], "-"), (151, colores(2)[1], "--")):
        tt, zr, x, w = fila_h5("out_ref_semi", n, z0)
        e.plot(x, w, color=color, ls=ls, lw=2.2, label=fr"$t$ = {tt:.0f}")
    e.axhline(0, color="0.4", lw=1)
    e.set(xlabel=r"$x$", title=fr"{titulo}, $z$ = {zr:.1f}", xlim=(0, 10))
ejes[0].set(ylabel=r"$w$")
ejes[1].legend(fontsize=13)
fig.savefig(FIG / "ondas_lamina.pdf")
plt.close(fig)

# ---------------------------------------------------------------- 5. verificación quiescente
d, s = cargar("out_ref_semi")
z, t = d["z"], d["t"]
m = t <= 1200
T1 = quiescente.calor_1d(z, d["T0"], float(d["Ra"]), float(d["sigma"]), t[m])
err = np.sqrt(np.mean((d["T"][m] - T1)**2, axis=1))
cambio = np.sqrt(np.mean((T1 - d["T0"])**2, axis=1))
fig, eje = plt.subplots()
eje.semilogy(t[m][1:], err[1:], color=colores(2)[0], label=r"$\| \langle T^*\rangle_{2D} - T^*_{1D} \|$")
eje.semilogy(t[m][1:], cambio[1:], color=colores(2)[1], ls="--",
             label=r"$\| T^*_{1D} - T^*_0 \|$ (cambio por la fuente)")
t1 = t1_simulado(s)
eje.axvline(t1, color="0.3", ls=":", lw=2)
eje.text(t1 + 15, 3e-2, r"$t_1$", fontsize=16, color="0.3")
eje.set(xlabel=r"$t$", ylabel="Norma rms", xlim=(0, 1200))
eje.legend(fontsize=13, loc="center left", bbox_to_anchor=(0.02, 0.42))
fig.savefig(FIG / "quiescente_lamina.pdf")
plt.close(fig)

# ---------------------------------------------------------------- 6. convergencia en malla (agua pura)
fig, eje = plt.subplots()
for carpeta, nombre, color, ls in (("out_pura_prueba", r"Gruesa: $\Delta z_\mathrm{hielo}$ = 0.0125", colores(2)[0], "-"),
                                   ("out_pura_fina", r"Fina: $\Delta z_\mathrm{hielo}$ = 0.0071", colores(2)[1], "--")):
    _, s = cargar(carpeta)
    eje.semilogy(s[:, 0], s[:, 1], color=color, ls=ls, label=fr"{nombre}, $t_1$ = {t1_simulado(s):.0f}")
eje.set(xlabel=r"$t$", ylabel=r"$E_k$", xlim=(400, 1000), ylim=(1e-10, 1e-2))
eje.legend(fontsize=13, loc="upper left")
fig.savefig(FIG / "convergencia_pura.pdf")
plt.close(fig)

# ---------------------------------------------------------------- 7. medición de las ondas (out_ondas)
# reinicio de out_ref_semi desde t = 1500 con sondas cada 0.5 (ondas_reinicio.py); se descartan las
# primeras 10 unidades por el transitorio del reinicio
o = np.load(PI4 / "out_ondas.npz")
m = o["t"] >= float(o["t0"]) + 10
to, wo, To, xo, zo = o["t"][m], o["w"][m], o["T"][m], o["x"], o["z"]
foto = np.load(PI4 / "out_ref_semi" / "foto_0150.npz")
zr = np.round(foto["X"][:, 1], 7)
zf = np.unique(zr)
Tf = np.array([foto["T"][zr == q].mean() for q in zf])
dTdz = np.gradient(Tf, zf)
N = np.sqrt(np.interp(zo, zf, 2 * Tf * np.abs(dTdz)))   # flotación -T*^2: N^2 = 2 T* |dT*/dz|
om = 2 * np.pi * np.fft.rfftfreq(len(to), to[1] - to[0])
ventana = np.hanning(len(to))[:, None]

fig, ejes = plt.subplots(1, 3, figsize=(16, 4.6), gridspec_kw={"width_ratios": [1.3, 1, 1]})
k42 = int(np.argmin(np.abs(zo - 4.2)))
lim = np.percentile(np.abs(wo[:, k42]), 99)
pc = ejes[0].pcolormesh(xo, to, wo[:, k42], cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto",
                        rasterized=True)
cb = fig.colorbar(pc, ax=ejes[0], label=r"$w$")
cb.formatter.set_powerlimits((0, 0))
ejes[0].set(xlabel=r"$x$", ylabel=r"$t$", title=fr"$w(x, t)$ en $z$ = {zo[k42]:.1f}")
ejes[0].grid(False)
pred, medido = [], []
for k, color in zip(range(len(zo)), colores(len(zo))):
    W = np.fft.rfft((wo[:, k] - wo[:, k].mean(0)) * ventana, axis=0)
    Q = np.fft.rfft((To[:, k] - To[:, k].mean(0)) * ventana, axis=0)
    Pw, Pq = (np.abs(W)**2).mean(1), (np.abs(Q)**2).mean(1)
    ejes[1].semilogy(om[1:] / N[k], Pw[1:] / Pw[1:].max(), color=color, lw=2.2, label=fr"$z$ = {zo[k]:.1f}")
    banda = (om > 0.1) & (om < 0.3)           # el pico; sobre ~0.8 N la relación deja de valer
    pred += list(np.abs(np.interp(zo[k], zf, dTdz)) / om[banda])
    medido += list(np.sqrt(Pq[banda] / Pw[banda]))
ejes[1].axvline(1, color="0.3", ls=":", lw=2)
ejes[1].text(1.06, 1.6e-3, r"$N$", fontsize=16, color="0.3")
ejes[1].set(xlabel=r"$\omega / N$", ylabel=r"$|\hat w|^2$ (normalizada)", xlim=(0, 3), ylim=(1e-3, 1.5),
            title="Espectro en el tiempo")
ejes[1].legend(fontsize=11, loc="upper right")
ejes[2].plot([0.1, 0.55], [0.1, 0.55], color="0.4", lw=1.5)
ejes[2].plot(pred, medido, "o", color=colores(1)[0])
ejes[2].set(xlabel=r"$|\partial_z \langle T^*\rangle| / \omega$", ylabel=r"$|\hat T^{*}| / |\hat w|$",
            title=r"Polarización, desfase $-90^\circ$")
fig.savefig(FIG / "ondas_medicion.pdf")
plt.close(fig)


# ---------------------------------------------------------------- 8. las tres zonas en el tiempo
def alcance_ondas(p, frente, frac=0.05):
    """Profundidad hasta donde llega el movimiento bajo el frente: primera z bajo z_f donde w_rms
    (suavizado en 5 fotos) cae bajo frac veces su máximo. Si no cae antes del fondo, vale H (las
    ondas llenan el dominio; desde ahí el borde inferior lo pone la caja, no la física)."""
    wr = suavizar(p["wrms"])
    z = p["z"]
    alc = np.full(len(p["t"]), np.nan)
    for k in range(len(p["t"])):
        if not np.isfinite(frente[k]):
            continue
        i = np.where((z > frente[k]) & (wr[k] < frac * wr[k].max()))[0]
        alc[k] = z[i[0]] if len(i) else z[-1]
    return alc


def mediana_movil(a, n=9):
    """Para el relleno de la capa conductiva: quita los saltos de δ al segundo mínimo del ajuste."""
    b = np.full_like(a, np.nan)
    for k in range(len(a)):
        v = a[max(0, k - n // 2):k + n // 2 + 1]
        v = v[np.isfinite(v)]
        if len(v):
            b[k] = np.median(v)
    return b


# eje cortado: arriba la capa conductiva en escala propia (δ ~ 0.1), abajo el resto con las
# proporciones reales (en escala logarítmica la zona de ondas, de z ~ 2 a 5, quedaba aplastada)
Z_CORTE = 0.16
fig = plt.figure(figsize=(14, 6.2))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 2.6], hspace=0.06, wspace=0.06)
c_cond, c_plum, c_onda = colores(3)
for col, (carpeta, titulo, t_ini) in enumerate((("out_ref_semi", r"Agua natural, $Ra = 2\times10^5$", 650),
                                                ("out_pura", r"Agua pura, $Ra = 5\times10^5$", 750))):
    d, s = cargar(carpeta)
    p = perfiles_h5(carpeta)
    q = np.load(PI4 / carpeta / "tramos_frente.npz")
    H = float(d["H"])
    t = p["t"]
    # mediana móvil de 5 fotos en el frente para el dibujo: quita picos sueltos (en t ~ 2090 la
    # referencia salta al fondo una foto); la banda va entre el primer cruce y el cruce sostenido
    f1 = mediana_movil(frente_calor(p), 5)
    f2 = np.maximum(mediana_movil(frente_calor(p, colchon=0.3), 5), f1)
    delta = mediana_movil(np.interp(t, q["t"], q["delta"], left=np.nan, right=np.nan))
    alc = mediana_movil(alcance_ondas(p, frente_calor(p)), 5)
    ok = np.isfinite(delta) & np.isfinite(f1) & np.isfinite(alc)
    tt, de, fr, fh, al = t[ok], delta[ok], f1[ok], f2[ok], alc[ok]
    arriba = fig.add_subplot(gs[0, col])
    abajo = fig.add_subplot(gs[1, col], sharex=arriba)
    for e in (arriba, abajo):
        e.fill_between(tt, 0, de, color=c_cond, alpha=0.55, lw=0)
        e.fill_between(tt, de, fr, color=c_plum, alpha=0.45, lw=0)
        e.fill_between(tt, fr, al, color=c_onda, alpha=0.4, lw=0)
        e.fill_between(tt, fr, fh, color="k", alpha=0.15, lw=0)
        e.plot(tt, de, color="k", lw=2)
        e.plot(tt, fr, color="k", lw=2)
        # sin la línea del alcance de las ondas (09-dic): el borde del relleno ya lo muestra
        e.axvline(t1_simulado(s), color="0.3", ls=":", lw=2)
        e.grid(False)
    arriba.set(ylim=(Z_CORTE, 0), title=titulo, xlim=(t_ini, t.max()))
    arriba.tick_params(labelbottom=False)
    arriba.spines["bottom"].set_linestyle((0, (4, 3)))
    abajo.set(ylim=(H, Z_CORTE), xlabel=r"$t$")
    abajo.axhline(H, color="0.2", lw=3)
    abajo.text(t1_simulado(s) + 15, 0.45, r"$t_1$", fontsize=16, color="0.3")
    k = int(0.62 * len(tt))
    arriba.text(tt[k], 0.5 * de[k], "Conducción", ha="center", va="center", fontsize=14)
    abajo.text(tt[k], 0.5 * (Z_CORTE + fr[k]), "Plumas", ha="center", va="center", fontsize=15)
    abajo.text(tt[k], 0.5 * (fh[k] + H), "Ondas internas", ha="center", va="center", fontsize=15)
    abajo.text(tt[0] + 0.02 * (tt[-1] - tt[0]), 4.35, "Reposo", fontsize=13, color="0.35")
    if col == 0:
        arriba.set_ylabel(r"$z$")
        abajo.set_ylabel(r"Profundidad $z$")
    else:
        arriba.tick_params(labelleft=False)
        abajo.tick_params(labelleft=False)
abajo.plot([], [], color="k", lw=2, label=r"$\delta$ y frente del calor $z_f$")
fig.legend(loc="lower center", ncol=1, fontsize=13, bbox_to_anchor=(0.5, -0.06))
fig.savefig(FIG / "zonas_lamina.pdf")
plt.close(fig)

# ---------------------------------------------------------------- 9. esquema del montaje
# (a) dominio del caso de agua pura (adimensional, Lx = H = 5) con condiciones de borde, radiación,
# fuente e^{-z} y la malla graduada; (b) densidad del agua cerca de su máximo, la parábola de Smith
# et al. (ec. 2.1): rho = rho_c (1 - C (T - Tc)^2), C = 8.3e-6 °C^-2, Tc = 3.98 °C
from matplotlib.patches import FancyArrowPatch, Rectangle

LX_E, H_E, RAZON_E = 5.0, 5.0, 12.0
fig, (ea, eb) = plt.subplots(1, 2, figsize=(14, 6.4), gridspec_kw={"width_ratios": [1.25, 1]})
c_malla, c_fuente = "0.75", colores(3)[2]
# malla graduada como en hielo.malla_base: z = H (e^{b eta} - 1)/(e^b - 1), e^b = dz_fondo/dz_hielo
b = np.log(RAZON_E)
for eta in np.linspace(0, 1, 31)[1:-1]:
    zl = H_E * (np.exp(b * eta) - 1) / (np.exp(b) - 1)
    ea.plot([0, 0.42 * LX_E], [zl, zl], color=c_malla, lw=1)
for xl in np.linspace(0, 0.42 * LX_E, 8)[1:]:
    ea.plot([xl, xl], [0, H_E], color=c_malla, lw=1)
ea.text(0.21 * LX_E, 4.55, "Malla graduada", ha="center", fontsize=13, color="0.35",
        bbox=dict(fc="w", ec="none", pad=1))
# fuente radiativa ∝ e^{-z}, dibujada como perfil a la derecha
zf = np.linspace(0, H_E, 200)
x0, ancho = 0.62 * LX_E, 0.33 * LX_E
ea.fill_betweenx(zf, x0, x0 + ancho * np.exp(-zf), color=c_fuente, alpha=0.5, lw=0)
ea.plot(x0 + ancho * np.exp(-zf), zf, color=c_fuente, lw=2.5)
ea.plot([x0, x0], [0, H_E], color="0.4", lw=1)
ea.text(x0 + 0.25, 2.8, "Fuente\n" + r"$\propto e^{-z}$", fontsize=15, ha="left", va="center")
# caja, hielo y radiación
ea.add_patch(Rectangle((0, 0), LX_E, H_E, fill=False, lw=2.5, ec="k"))
ea.add_patch(Rectangle((0, -0.45), LX_E, 0.45, fc="#cde6f2", ec="k", lw=2.5, hatch="//"))
ea.text(LX_E / 2, -0.225, "Hielo", ha="center", va="center", fontsize=15,
        bbox=dict(fc="#cde6f2", ec="none", pad=1))
for xr in np.array([0.12, 0.32, 0.68, 0.88]) * LX_E:
    ea.add_patch(FancyArrowPatch((xr, -1.25), (xr, 0.35), arrowstyle="-|>", mutation_scale=18,
                                 color=c_fuente, lw=2.2))
ea.text(LX_E / 2, -1.4, r"Radiación solar $I_0$", ha="center", va="bottom", fontsize=15)
# condiciones de borde
ea.text(LX_E + 0.12, 0.0, r"$\mathbf{u} = 0$, $T^* = 1.33$ (0 °C)", va="center", fontsize=14)
ea.text(LX_E + 0.12, H_E, r"$\mathbf{u} = 0$, $T^* = 1$ (1 °C)", va="center", fontsize=14)
ea.text(LX_E + 0.12, H_E / 2, "Laterales:\n" + r"$\mathbf{u} = 0$, $\partial_x T^* = 0$", va="center",
        fontsize=14)
# eje z hacia abajo y dimensiones
ea.add_patch(FancyArrowPatch((-0.35, 0), (-0.35, 1.6), arrowstyle="-|>", mutation_scale=18, color="k",
                             lw=2))
ea.text(-0.5, 1.7, r"$z$", fontsize=17, ha="center", va="top")
ea.annotate("", (0, H_E + 0.35), (LX_E, H_E + 0.35), arrowprops=dict(arrowstyle="<->", lw=1.5))
ea.text(LX_E / 2, H_E + 0.45, r"$L_x = 5$ (10 m)", ha="center", va="top", fontsize=14)
ea.text(-0.12, H_E / 2 + 0.9, r"$H = 5$ (10 m)", rotation=90, ha="right", va="center", fontsize=14)
ea.set(xlim=(-0.9, LX_E + 3.3), ylim=(H_E + 1.0, -1.6), aspect="equal")
ea.axis("off")
ea.text(-0.9, -1.6, "(a)", fontsize=17, va="top")

# (b) densidad cerca del máximo
TC_E, C_E, RHO_C = 3.98, 8.3e-6, 999.97
# la curva parte en 0 °C (bajo el hielo no hay agua más fría); sin franja ni flecha (29-nov: el
# usuario encontró que el panel chocaba); tampoco frase: el mensaje se dice en voz alta
Tg = np.linspace(0, 8, 300)
drho = -RHO_C * C_E * (Tg - TC_E)**2
eb.plot(Tg, drho, color="k")
for Tm in (0.0, 1.0, TC_E):
    eb.plot(Tm, -RHO_C * C_E * (Tm - TC_E)**2, "o", color="k", ms=8)
eb.annotate("Hielo, 0 °C", (0.0, -RHO_C * C_E * TC_E**2), (0.35, -0.135), fontsize=14, va="center")
eb.annotate("Fondo, 1 °C", (1.0, -RHO_C * C_E * (1 - TC_E)**2), (1.35, -0.078), fontsize=14,
            va="center")
eb.annotate(r"Máximo, $T_c$ = 3.98 °C", (TC_E, 0), (TC_E + 0.3, 0.012), fontsize=14, va="bottom")
eb.set(xlabel="Temperatura [°C]", ylabel=r"$\rho - \rho_c$ [kg/m$^3$]", xlim=(-0.3, 8),
       ylim=(-0.15, 0.03), xticks=[0, 2, 4, 6, 8])
eb.text(-0.25, 1.02, "(b)", transform=eb.transAxes, fontsize=17, va="bottom")
fig.savefig(FIG / "esquema_montaje.pdf")
plt.close(fig)


# ---------------------------------------------------------------- 10. fondo a 1 °C contra fondo a 4 °C
def energia_lejos(p, z_min=0.15):
    """Energía de w por unidad de área en z > z_min. En out_pura4 la E_k total está contaminada antes
    del inicio por un movimiento espurio pegado al hielo (z < 0.1); lejos del
    hielo solo están las plumas."""
    m = p["z"] > z_min
    return np.array([np.trapezoid(w[m]**2, p["z"][m]) for w in p["wrms"]])


def capa_inestable_1d(d, t_max, paso=10.0):
    """Primer instante en que la solución 1D sin flujo tiene dT*/dz > 0 en alguna z (capa inestable)."""
    ts = np.arange(0.0, t_max + paso, paso)
    Ts = quiescente.calor_1d(d["z"], d["T0"], float(d["Ra"]), float(d["sigma"]), ts)
    for t_, T_ in zip(ts, Ts):
        if (np.gradient(T_, d["z"]) > 0).any():
            return t_
    return np.nan


fig, (ea, eb) = plt.subplots(1, 2, figsize=(14, 5), gridspec_kw={"width_ratios": [1.5, 1]})
casos = (("out_pura", "Fondo a 1 °C", "-"), ("out_pura4", "Fondo a 4 °C", "-"))
dt_comp = 290          # perfiles comparados a igual tiempo desde t_1 (el máximo que da out_pura4)
for (carpeta, nombre, ls), color in zip(casos, colores(2)):
    d, s = cargar(carpeta)
    p = perfiles_h5(carpeta)
    e = energia_lejos(p)
    horas = p["t"] * ESCALA["pura"] / 3600
    g_e = np.gradient(np.log(e), p["t"])
    k1 = np.argmax(np.where(p["t"] > 100, g_e, -np.inf))
    t_inest = capa_inestable_1d(d, p["t"].max())
    ea.semilogy(horas, e, color=color, ls=ls, label=nombre)
    ea.plot(horas[k1], e[k1], "o", color=color, mec="k", zorder=5)
    ea.axvline(t_inest * ESCALA["pura"] / 3600, color=color, ls="--", lw=2)
    ea.text(horas[k1] + 0.8, e[k1] * 0.25, fr"$t_1$ = {horas[k1]:.0f} h", color=color, fontsize=14,
            va="top")
    # (b) perfil medio a t_1 + dt_comp, hasta el frente; perfil inicial en delgado
    k = np.argmin(np.abs(d["t"] - (p["t"][k1] + dt_comp)))
    m = d["z"] <= 1.5
    eb.plot(d["T"][k][m], d["z"][m], color=color, label=nombre)
    eb.plot(d["T0"][m], d["z"][m], color=color, lw=1.2, ls=":")
ea.plot([], [], "o", color="0.5", mec="k", label=r"$t_1$ simulado")
ea.plot([], [], "--", color="0.4", lw=2, label="Capa inestable del 1D")
ea.set(xlabel="Tiempo [h]", ylabel=r"Energía de $w$ en $z > 0.15$", xlim=(0, 53), ylim=(1e-12, 1e-1))
ea.legend(loc="center", bbox_to_anchor=(0.62, 0.5), fontsize=12)
ea.text(-0.13, 1.02, "(a)", transform=ea.transAxes, fontsize=17, va="bottom")
eb.plot([], [], color="0.4", lw=1.2, ls=":", label="Perfil inicial")
eb.set(xlabel=r"$\langle T^* \rangle$", ylabel=r"Profundidad $z$", ylim=(1.5, 0),
       title=fr"Perfil medio en $t = t_1 + {dt_comp}$")
eb.legend(loc="lower left", fontsize=12)
eb.text(-0.2, 1.02, "(b)", transform=eb.transAxes, fontsize=17, va="bottom")
fig.savefig(FIG / "fondo_1_vs_4.pdf")
plt.close(fig)

print("figuras en", FIG)
for f in sorted(FIG.glob("*.pdf")):
    print("  ", f.name)
