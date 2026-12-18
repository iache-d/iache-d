"""PI 4: análisis final de Nu de las corridas desde T_s (07-dic).

Para cada caso junta tres cosas:
  1. Nu de la serie: columna 6 de serie.npy (flujo en el hielo con el gradiente de la primera fila
     de celdas, en cada paso de tiempo) dividido por F_s. Es la serie temporal densa.
  2. Nu de las fotos: -d<T*>/dz en z = 0 con tres filas (segundo orden, nusselt.derivada_borde)
     sobre el promedio horizontal de cada campos_XXXX.h5. Es el control de la serie.
  3. Nu de conducción pura: la ecuación del calor 1D con la fuente, sin flujo, desde el mismo T_s
     (quiescente.calor_1d). Como T_s solo es estacionario si el agua bajo δ se mantiene en T_m, la
     radiación absorbida bajo δ calienta esa agua y el flujo al hielo sube aunque no haya
     convección. Nu/Nu_1D separa lo que agregan las plumas.

Ventanas válidas: hasta donde el fondo no contamina el
dominio o la corrida no diverge. El promedio <Nu>_tau se toma desde el fin del transitorio de
inicio hasta el fin de la ventana válida.

Los perfiles horizontales de las fotos se guardan en perfiles_ts.npz en cada carpeta, para no
releer los h5 (borrar ese archivo si cambian las fotos).

Los datos se leen de datos/<carpeta>/ (serie.npy, perfiles.npz y perfiles_ts.npz de cada corrida),
o de la carpeta indicada en la variable de entorno PI4_DATOS. Sin los campos_XXXX.h5, que no se
incluyen en el repositorio, se usa directamente perfiles_ts.npz.

Uso (en esta carpeta):
    python analisis_nu.py
"""
import glob
import os
from pathlib import Path

import h5py
import numpy as np

import nusselt
import quiescente

AQUI = Path(__file__).resolve().parent
DATOS = Path(os.environ.get("PI4_DATOS", AQUI / "datos"))

# nombre: carpeta, fin de la ventana válida, inicio del promedio, rótulo
CASOS = {
    "Ra1e3":      ("out_ts_Ra1e3",              80, 40, r"$Ra = 10^3$"),
    "Ra1e4":      ("out_ts_Ra1e4_r4",           280, 100, r"$Ra = 10^4$"),
    "Ra1e4_tope": ("out_ts_Ra1e4_tope",         250, 100, r"$Ra = 10^4$, malla tope"),
    "Ra1e4_r8":   ("out_ts_Ra1e4",              300, 100, r"$Ra = 10^4$, malla razón 8"),
    "libre":      ("out_ts_Ra1e4_libre_r4",     200, 120, r"$Ra = 10^4$, free-slip"),
    "libre_r8":   ("out_ts_Ra1e4_libre",        260, 120, r"$Ra = 10^4$, free-slip, razón 8"),
    "s10":        ("out_ts_Ra1e4_s10",          1300, 300, r"$Ra = 10^4$, $\tilde\sigma = 10$"),
    "Ra2e5_r12":  ("out_ts_Ra2e5_r12_divergio", 190, 150, r"$Ra = 2\times10^5$, razón 12"),
    "Ra2e5_tope": ("out_ts_Ra2e5_tope",         200, 150, r"$Ra = 2\times10^5$, malla tope"),
    "Ra2e5_r4":   ("out_ts_Ra2e5_r4",           380, 150, r"$Ra = 2\times10^5$, razón 4"),
}


def perfiles_fotos(carpeta):
    """Promedios horizontales de cada foto: <T*>, <w'T*'> = <wT*> - <w><T*> y w_rms (pesos de
    trapecio por fila; las mallas son estructuradas en filas de z constante). Misma construcción que
    perfiles_h5 de figuras_laminas.py, que se usa con <w'T'> por el error de divergencia
    de IPCS (<w> no es exactamente cero). Cacheado en perfiles_ts.npz."""
    cache = DATOS / carpeta / "perfiles_ts.npz"
    fotos = sorted(glob.glob(str(DATOS / carpeta / "campos_*.h5")))
    if cache.exists():
        c = dict(np.load(cache))
        if (len(c["t"]) == len(fotos) or not fotos) and "wpTp" in c:
            return c
    with h5py.File(fotos[0]) as f:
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
    sal = {k: [] for k in ("t", "T", "wpTp", "wrms")}
    for fn in fotos:
        with h5py.File(fn) as f:
            k = list(f["Function/T"].keys())[0]
            Tn = f[f"Function/T/{k}"][:].ravel()
            w = f[f"Function/u/{list(f['Function/u'].keys())[0]}"][:][:, 1]
        mw, mT = media(w), media(Tn)
        sal["t"].append(float(k.replace("_", ".")))
        sal["T"].append(mT)
        sal["wpTp"].append(media(w * Tn) - mw * mT)
        sal["wrms"].append(np.sqrt(media(w * w)))
    sal = {k: np.array(v) for k, v in sal.items()}
    sal["z"] = zs
    np.savez(cache, **sal)
    return sal


def nu_1d(Ra, sigma, T_hielo, H, tiempos, n=2001):
    """Nu de conducción pura desde T_s (sin flujo), en los tiempos pedidos."""
    z = np.linspace(0.0, H, n)
    T0 = nusselt.T_s_star(z, sigma, T_hielo)
    perf = quiescente.calor_1d(z, T0, Ra, sigma, tiempos, dt=min(0.5, Ra / 2e4))
    F0 = -nusselt.derivada_borde(z, np.asarray(perf), "arriba")
    return F0 / nusselt.F_s(sigma, T_hielo - 1.0)


def cargar(nombre):
    carpeta, t_fin, t_ini, rotulo = CASOS[nombre]
    d = np.load(DATOS / carpeta / "perfiles.npz")
    Ra, sigma, H = float(d["Ra"]), float(d["sigma"]), float(d["H"])
    T_hielo = nusselt.TC / float(d["dT"])
    Fs = nusselt.F_s(sigma, T_hielo - 1.0)
    s = np.load(DATOS / carpeta / "serie.npy")
    s = s[np.argsort(s[:, 0])]
    pf = perfiles_fotos(carpeta)
    tf, z, Tf = pf["t"], pf["z"], pf["T"]
    nu_f = -nusselt.derivada_borde(z, Tf, "arriba") / Fs
    t_1d = np.linspace(0.0, s[-1, 0], 401)[1:]
    return dict(nombre=nombre, carpeta=carpeta, rotulo=rotulo, Ra=Ra, sigma=sigma, H=H,
                T_hielo=T_hielo, Fs=Fs, eps=nusselt.epsilon_s(sigma, T_hielo - 1.0),
                t_c=Ra * H / sigma, t_s=s[:, 0], nu_s=s[:, 6] / Fs, ek=s[:, 1],
                t_f=tf, nu_f=nu_f, z=z, T_f=Tf, wpTp=pf["wpTp"], wrms=pf["wrms"], t_1d=t_1d,
                nu_1d=nu_1d(Ra, sigma, T_hielo, H, t_1d), t_fin=t_fin, t_ini=t_ini)


def media_ventana(t, y, a, b):
    m = (t >= a) & (t <= b)
    return np.trapezoid(y[m], t[m]) / (t[m][-1] - t[m][0])


def ventanas(t, y, a, b, ancho=20.0):
    """Promedios en ventanas consecutivas de ancho fijo: su dispersión es la barra de <Nu>."""
    return np.array([media_ventana(t, y, x, x + ancho) for x in np.arange(a, b - ancho + 1e-9, ancho)])


def resumen(c):
    a, b = c["t_ini"], c["t_fin"]
    if a is None:
        return None
    nu_s = media_ventana(c["t_s"], c["nu_s"], a, b)
    m = (c["t_f"] >= a - 0.5) & (c["t_f"] <= b + 0.5)      # las fotos caen en t = 10k + algo
    nu_f = np.trapezoid(c["nu_f"][m], c["t_f"][m]) / (c["t_f"][m][-1] - c["t_f"][m][0])
    v = ventanas(c["t_s"], c["nu_s"], a, b)
    n1 = media_ventana(c["t_1d"], c["nu_1d"], a, b)
    # volumen de control de todo el dominio (nusselt.py): F_0 = Ra dI/dt - d<T*>/dz(H) + sigma(1 - e^-H)
    tf, Tf = c["t_f"][m], c["T_f"][m]
    I = np.trapezoid(Tf, c["z"], axis=1)
    tau = tf[-1] - tf[0]
    fondo = np.trapezoid(nusselt.derivada_borde(c["z"], Tf, "abajo"), tf) / tau
    bal = (c["Ra"] * (I[-1] - I[0]) / tau - fondo + c["sigma"] * (1 - np.exp(-c["H"]))) / c["Fs"]
    return dict(nu_s=nu_s, nu_f=nu_f, v_min=v.min(), v_max=v.max(), v_std=v.std(), nu_1d=n1,
                nu_bal=bal, almacenado=-c["Ra"] * (I[-1] - I[0]) / tau / c["sigma"],
                fondo=-fondo / c["sigma"])


if __name__ == "__main__":
    for nombre in CASOS:
        c = cargar(nombre)
        r = resumen(c)
        print(f"{nombre:11s} Ra {c['Ra']:.0e} sigma {c['sigma']:.0f}  eps {c['eps']:.4f}  "
              f"Fs {c['Fs']:.3f}  t_c {c['t_c']:7.1f}  serie hasta {c['t_s'][-1]:.0f}")
        if r:
            print(f"     <Nu> t = {c['t_ini']}-{c['t_fin']}: serie {r['nu_s']:.3f}  fotos {r['nu_f']:.3f}  "
                  f"ventanas de 20 [{r['v_min']:.2f}, {r['v_max']:.2f}] std {r['v_std']:.2f}  "
                  f"Nu_1D {r['nu_1d']:.3f}  Nu/Nu_1D {r['nu_f'] / r['nu_1d']:.2f}")
            print(f"     volumen de control: Nu {r['nu_bal']:.3f} ({abs(r['nu_bal'] - r['nu_f']) / r['nu_f']:.0%} del "
                  f"directo); fracción de la radiación almacenada {r['almacenado']:.2f}, "
                  f"al hielo {r['nu_f'] * c['Fs'] / c['sigma']:.2f}, por el fondo {r['fondo']:.2f}")
