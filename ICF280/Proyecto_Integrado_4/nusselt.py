"""PI 4: número de Nusselt en el hielo (03-dic).

Variables del curso: T* = (Tc - T)/ΔT, z hacia abajo en unidades de L, tiempo en L/uc. El hielo
(z = 0) está en T* = Tc/ΔT y el fondo (z = H) en T* = 1 (T = T_m). Ecuación del calor:

    dT*/dt + u.grad T* = (1/Ra) [lap T* - sigma e^(-z)]

FLUJO HACIA EL HIELO, en unidades de kappa ΔT / L:  F_0 = -d<T*>/dz en z = 0 (positivo: el calor sube
al hielo; <.> es el promedio horizontal).

ESTADO CONDUCTIVO-RADIATIVO, T_s(z): conducción con la fuente en 0 < z < δ y agua
mezclada a T_m bajo δ, con pendiente nula en δ:

    e^(-ε)(1 + ε) = 1 - T_m/(sigma ΔT),   ε = δ/L.

Como la pendiente es nula en δ, el calor que T_s lleva al hielo es la radiación absorbida sobre δ:
F_s = sigma (1 - e^(-ε)). Se define

    Nu = F_0 / F_s,

que vale 1 sin convección y crece cuando las plumas le traen al hielo calor absorbido bajo δ. Tope
aproximado si toda la radiación de la columna llegara al hielo: 1/(1 - e^(-ε)).

VOLUMEN DE CONTROL (verificación): promediando en x e integrando de 0 a z,

    F_0 = Ra d/dt int_0^z <T*> dz' + Ra <wT*>(z) - d<T*>/dz(z) + sigma (1 - e^(-z)).

Con z = H (todo el dominio, w = 0 en el fondo) no hay término convectivo y queda

    F_0 = Ra dI/dt - d<T*>/dz(H) + sigma (1 - e^(-H)),   I = int_0^H <T*> dz:

lo que llega al hielo es la radiación absorbida, más lo que entra por el fondo, menos lo que se
almacena (calentar baja T*, así que dI/dt < 0 es calor almacenado). Promediado en una ventana
[t1, t2] la derivada pasa a ser (I(t2) - I(t1))/τ, sin derivar datos ruidosos. Comparar F_0 directo
con F_0 del balance verifica el cálculo; su diferencia mide, entre otras cosas, el error de masa de
la proyección (el balance supone div u = 0).

Uso (en esta carpeta; lee perfiles_h5.npz, que deja figuras_laminas.py):
    python nusselt.py out_pura
"""
import sys
from pathlib import Path

import numpy as np

TC = 3.98


def epsilon_s(sigma, Tm_dT):
    """ε = δ/L de T_s: raíz de e^(-ε)(1 + ε) = 1 - T_m/(sigma ΔT). Existe si sigma > T_m/ΔT.
    Bisección (sin scipy, para que hielo.py la importe también en el entorno fenicsx de WSL):
    e^(-ε)(1 + ε) baja de 1 a 0 de forma monótona para ε > 0."""
    rhs = 1.0 - Tm_dT / sigma
    if not 0.0 < rhs < 1.0:
        raise ValueError(f"sin solución: sigma = {sigma} debe superar T_m/ΔT = {Tm_dT}")
    a, b = 0.0, 60.0
    for _ in range(200):
        m = 0.5 * (a + b)
        if np.exp(-m) * (1 + m) > rhs:
            a = m
        else:
            b = m
    return 0.5 * (a + b)


def T_s_star(z, sigma, T_hielo, T_fondo=1.0):
    """T_s en la variable T* = (Tc - T)/ΔT. T_hielo = Tc/ΔT (T = 0 °C); T_fondo = 1
    (T = T_m). En la variable física, T_s/ΔT = sigma(1 - e^-z) - sigma(1 - e^-ε) z/ε + (T_m/ΔT) z/ε."""
    Tm_dT = T_hielo - T_fondo
    eps = epsilon_s(sigma, Tm_dT)
    z = np.asarray(z, dtype=float)
    fis = np.where(z < eps,
                   sigma * (1 - np.exp(-z)) - sigma * (1 - np.exp(-eps)) * z / eps + Tm_dT * z / eps,
                   Tm_dT)
    return T_hielo - fis


def F_s(sigma, Tm_dT):
    return sigma * (1 - np.exp(-epsilon_s(sigma, Tm_dT)))


def derivada_borde(z, f, lado):
    """d f/dz en el borde con tres puntos de una malla no uniforme (segundo orden)."""
    if lado == "arriba":
        z0, z1, z2 = z[0], z[1], z[2]
        f0, f1, f2 = f[..., 0], f[..., 1], f[..., 2]
    else:
        z0, z1, z2 = z[-1], z[-2], z[-3]
        f0, f1, f2 = f[..., -1], f[..., -2], f[..., -3]
    h1, h2 = z1 - z0, z2 - z0
    return (-(h1 + h2) / (h1 * h2) * f0 + h2 / (h1 * (h2 - h1)) * f1 - h1 / (h2 * (h2 - h1)) * f2)


def flujos(carpeta):
    """F_0 directo y por balance del dominio completo, desde perfiles_h5.npz y perfiles.npz."""
    p = np.load(Path(carpeta) / "perfiles_h5.npz")
    d = np.load(Path(carpeta) / "perfiles.npz")
    Ra, sigma, H = float(d["Ra"]), float(d["sigma"]), float(d["H"])
    T_hielo = TC / float(d["dT"])
    T_fondo = float(d["T_fondo"]) if "T_fondo" in d else 1.0
    t, z, T = p["t"], p["z"], p["T"]
    F0 = -derivada_borde(z, T, "arriba")
    dTdz_H = derivada_borde(z, T, "abajo")
    I = np.trapezoid(T, z, axis=1)
    F0_bal = Ra * np.gradient(I, t) - dTdz_H + sigma * (1 - np.exp(-H))
    return dict(t=t, F0=F0, F0_bal=F0_bal, I=I, dTdz_H=dTdz_H, Ra=Ra, sigma=sigma, H=H,
                Fs=F_s(sigma, T_hielo - T_fondo), eps=epsilon_s(sigma, T_hielo - T_fondo))


def ventana(f, t1, t2):
    """Promedios en [t1, t2]: F_0 directo, y F_0 del balance con (I(t2) - I(t1))/τ."""
    t = f["t"]
    m = (t >= t1) & (t <= t2)
    i1, i2 = np.where(m)[0][[0, -1]]
    tau = t[i2] - t[i1]
    F0_dir = np.trapezoid(f["F0"][m], t[m]) / tau
    fondo = np.trapezoid(f["dTdz_H"][m], t[m]) / tau
    F0_bal = f["Ra"] * (f["I"][i2] - f["I"][i1]) / tau - fondo + f["sigma"] * (1 - np.exp(-f["H"]))
    return F0_dir, F0_bal


if __name__ == "__main__":
    carpeta = sys.argv[1] if len(sys.argv) > 1 else "out_pura"
    f = flujos(carpeta)
    print(f"{carpeta}: Ra = {f['Ra']:.0e}, sigma = {f['sigma']:.0f}, δ/L de T_s = {f['eps']:.4f}, "
          f"F_s = {f['Fs']:.3f}, tope de Nu ~ {1 / (1 - np.exp(-f['eps'])):.2f}")
    for t1 in range(0, int(f["t"].max()) - 99, 200):
        F0_dir, F0_bal = ventana(f, t1, t1 + 200)
        print(f"  t = {t1:4d} a {t1 + 200:4d}:  Nu directo = {F0_dir / f['Fs']:.3f}   "
              f"Nu balance = {F0_bal / f['Fs']:.3f}   diferencia {abs(F0_dir - F0_bal) / F0_dir:.1%}")
