"""Condiciones de observación la noche del 10 de marzo de 2027 desde la
zona central de Chile (coordenadas aproximadas del sitio)."""
import warnings

import astropy.units as u
import numpy as np
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body, get_sun
from astropy.time import Time

warnings.filterwarnings("ignore")
sitio = EarthLocation(lat=-33.3 * u.deg, lon=-70.5 * u.deg, height=1500 * u.m)
UTC_OFFSET = -3  # Chile en marzo (horario de verano hasta abril)

# Noche local del 10 al 11 de marzo, en pasos de 10 min (UT).
t0 = Time("2027-03-10 21:00")
t = t0 + np.arange(0, 12 * 60 + 1, 10) * u.min
marco = AltAz(obstime=t, location=sitio)

alt_sol = get_sun(t).transform_to(marco).alt.deg
luna = get_body("moon", t, sitio)
alt_luna = luna.transform_to(marco).alt.deg
ilum = (1 - np.cos(get_sun(t[0]).separation(get_body("moon", t[0], sitio)).rad)) / 2

def hora(i):
    return (t[i] + UTC_OFFSET * u.hour).strftime("%H:%M")

i_ini = np.argmax(alt_sol < -18)
i_fin = len(t) - 1 - np.argmax((alt_sol < -18)[::-1])
print(f"Noche astronómica (Sol < -18°): {hora(i_ini)} a {hora(i_fin)} hora local")
print(f"Fin del crepúsculo civil (Sol < -6°): {hora(np.argmax(alt_sol < -6))} (ventana para flats de cielo)")
print(f"Luna: iluminada al {100 * ilum:.0f}%; sobre el horizonte en la noche oscura: "
      f"{np.mean(alt_luna[i_ini:i_fin + 1] > 0) * 100:.0f}% del tiempo")

campos = {
    "Cúmulo del Joyero (NGC 4755)": "12h53m42s -60d22m",
    "Pléyades del Sur (IC 2602)": "10h42m58s -64d24m",
    "NGC 3532": "11h05m39s -58d45m",
    "M41": "06h46m00s -20d46m",
    "Omega Centauri (NGC 5139)": "13h26m47s -47d28m",
    "M7": "17h53m51s -34d47m",
}
print(f"\n{'Campo':32s} {'altura máx':>10s} {'hora':>6s} {'masa de aire':>12s} {'horas > 40°':>11s}")
for nombre, coord in campos.items():
    c = SkyCoord(coord, frame="icrs")
    alt = c.transform_to(marco).alt.deg
    noche = slice(i_ini, i_fin + 1)
    k = i_ini + np.argmax(alt[noche])
    horas_altas = np.sum(alt[noche] > 40) * 10 / 60
    print(f"{nombre:32s} {alt[k]:9.1f}° {hora(k):>6s} {1 / np.sin(np.radians(alt[k])):12.2f} {horas_altas:10.1f}")
