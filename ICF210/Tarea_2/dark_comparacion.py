"""Corriente oscura de la SBIG ST-8300 contra la temperatura: ajuste e incertidumbre.

Indicador: fracción de píxeles calientes, es decir, píxeles más de 5 veces el
ruido de lectura sobre la mediana de su propio dark. No depende del nivel
absoluto del bias, que cambia con la temperatura y entre exposiciones.

La figura se genera con dark_sbig_figura.py.
"""
import os
from pathlib import Path

import numpy as np
from astropy.io import fits

AQUI = Path(__file__).parent
# Carpeta con las imágenes FITS (no incluidas); se puede indicar otra con ICF210_DATOS.
DATOS = Path(os.environ.get("ICF210_DATOS", AQUI / "datos"))


def ruido_lectura(archivos):
    """Desviación estándar de la resta de dos bias, dividida por raíz de 2.

    La resta elimina el patrón fijo del bias y deja solo el ruido.
    """
    b = [fits.getdata(f).astype(float) for f in archivos[:2]]
    return np.std(b[0] - b[1]) / np.sqrt(2)


def medir(darks, rn):
    """Temperatura del sensor y fracción de píxeles calientes de cada dark."""
    filas = []
    for f in darks:
        d = fits.getdata(f).astype(float)
        filas.append((fits.getheader(f)["CCD-TEMP"], np.mean(d > np.median(d) + 5 * rn)))
    return filas


rn = ruido_lectura(sorted((DATOS / "20261016" / "bias").glob("*.fit")))
filas = medir(sorted((DATOS / "20261016").glob("dark*/*.fit")), rn)
T, f = np.array(filas).T

# Ajuste exponencial: ln(f) = a + b T.
b, a = np.polyfit(T, np.log(f), 1)
# Incertidumbre de la pendiente por la dispersión de los residuos.
res = np.log(f) - (a + b * T)
sb = np.sqrt(np.sum(res**2) / (len(T) - 2) / np.sum((T - T.mean())**2))
dup = np.log(2) / b
print(f"SBIG ST-8300: ruido de lectura {rn:.1f} ADU | {len(T)} darks | "
      f"se duplica cada {dup:.1f} ± {dup * sb / b:.1f} °C")
for T_, f_ in sorted({(round(t), round(100 * x, 2)) for t, x in filas}):
    print(f"   T ≈ {T_:4d} °C: {f_:6.2f}% calientes")
