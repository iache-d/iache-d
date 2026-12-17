"""Lab 04: datos publicados para la validacion, NACA 0012 a Re = 500.

Fuente principal:
    Gupta, S., Zhao, J., Sharma, A., Agrawal, A., Hourigan, K. y Thompson, M. C. (2023).
    Two- and three-dimensional wake transitions of a NACA0012 airfoil.
    J. Fluid Mech. 954, A26. doi:10.1017/jfm.2022.958 (acceso abierto, CC BY 4.0)

Son simulaciones 2D con elementos espectrales, dominio de 24 cuerdas hacia
adelante y a los lados (bloqueo 0.4 %), para 500 <= Re <= 5000 y 0 <= alfa <= 20.

Como se obtuvieron los numeros. El articulo no los tabula, estan en sus figuras
5(a), 6 y 18. Esas paginas se renderizaron a 400 dpi (mutool) y se digitalizo la
curva Re = 500, que es la de marcadores azules: se detecta el marco de cada
grafico, se borra la linea que une los marcadores erosionando la mascara azul,
y en cada alfa entero se toma el centroide del marcador. Los alfa salen en
enteros exactos (1.00, 2.00, 2.99...), lo que confirma la calibracion de ejes.
Cuando otra curva tapa medio marcador, el centro se reconstruye desde el borde
que sigue siendo circulo y el radio medido en los marcadores completos.

Incertidumbre de la lectura: +-0.002 en C_D, +-0.003 en C_L y +-0.004 en St.
Los marcados como "a ojo" estaban tapados del todo: +-0.01.
"""

import numpy as np

RE = 500

# alfa en grados -> valor. None donde el articulo no da dato.
CD = {0: 0.173, 1: 0.173, 2: 0.174, 3: 0.176, 4: 0.178, 5: 0.181, 6: 0.185,
      7: 0.189, 8: 0.194, 9: 0.200, 10: 0.206, 11: 0.213, 12: 0.225, 13: 0.240,
      14: 0.258, 15: 0.278, 16: 0.300, 17: 0.324, 18: 0.351, 19: 0.381, 20: 0.405}
CL = {0: 0.000, 1: 0.055, 2: 0.110, 3: 0.165, 4: 0.215, 5: 0.265, 6: 0.307,
      7: 0.345, 8: 0.377, 9: 0.403, 10: 0.429, 11: 0.435, 12: 0.465, 13: 0.507,
      14: 0.546, 15: 0.585, 16: 0.626, 17: 0.666, 18: 0.710, 19: 0.753, 20: 0.719}
# St = f c / U con la frecuencia fundamental de C_L. Bajo alfa_1 no hay oscilacion.
ST = {13: 0.623, 14: 0.615, 15: 0.604, 16: 0.592, 17: 0.581, 18: 0.565,
      19: 0.550, 20: 0.534}
A_OJO = {"CD": [15, 16], "CL": [1, 2, 3, 4, 11], "ST": [20]}

# Tasa de crecimiento del modo 2D de la estela estacionaria (estabilidad lineal,
# su figura 5a): cruza cero en alfa_1.
SIGMA = {9: -0.485, 10: -0.303, 11: -0.113}

# Umbrales a Re = 500
ALFA_1 = 11.6        # inicio del desprendimiento (Hopf supercritico), ajuste de SIGMA
ALFA_3D = 18.5       # la estela 2D periodica se vuelve inestable en 3D (Floquet, modo C)

# Otras referencias con numero, para la discusion
OTRAS = {
    "Meneghini et al. (2011), J. Fluids Struct. 27, 694-701":
        "a alfa = 20 el flujo se vuelve 3D en Re = 456 (modo C, lambda/c = 0.57)",
    "Di Ilio et al., arXiv:2006.10487":
        "a Re = 1000 el desprendimiento empieza en alfa = 8 y C_D(0) = 0.119",
    "Kurtulus (2015), Int. J. Micro Air Vehicles 7(3), 301-326":
        "C_L y C_D a Re = 1000 para alfa de 0 a 90",
    "He et al. (2017), J. Fluid Mech. 811, 701-741":
        "NACA 0015 a 18 grados: primer modo inestable en Re = 230",
}


def alfa_1_desde_sigma():
    """Recta por los tres sigma y su cruce por cero, para no fiarse del 11.6 de memoria."""
    a = np.array(sorted(SIGMA))
    s = np.array([SIGMA[k] for k in a])
    m, b = np.polyfit(a, s, 1)
    return -b / m, m


def serie(tabla):
    """(alfa, valor) como arreglos, para graficar."""
    a = np.array(sorted(tabla))
    return a, np.array([tabla[k] for k in a])
