# ICF280 — Taller de Modelamiento y Simulación de Sistemas Complejos

Laboratorios y proyectos del curso **ICF280 (Taller de Modelamiento y Simulación de Sistemas
Complejos)**, segundo semestre de 2026. Cada unidad incluye el código, las figuras y una
descripción del problema y de los resultados.

**Dependencias:** `numpy`, `scipy`, `matplotlib`, `h5py` (ver `requirements.txt` en la raíz del
repositorio).

---

## Laboratorio 2 — Retrato de fase del oscilador de Van der Pol

📓 [`Laboratorio_2/retrato_de_fase.ipynb`](./Laboratorio_2/retrato_de_fase.ipynb)

Análisis del oscilador de Van der Pol en un régimen no rígido y en uno rígido:

$$
\dot{x} = v, \qquad \dot{v} = \mu (1 - x^2) v - x, \qquad (x_0, v_0) = (1, 0), \qquad t \in [0, 100]
$$

Los datos son dos archivos HDF5 generados con el integrador GSL entregado por el curso, con salida
cada $\Delta t = 0.1$:

| Archivo | $\mu$ | Método |
|---|---|---|
| `van_der_pol_gsl_evolve.h5` | 1 | RK4 |
| `van_der_pol_gsl_evolve2.h5` | 10 | SSPRK(5,4) |

![Retrato de fase del oscilador de Van der Pol para mu igual a 1 y mu igual a 10](./Laboratorio_2/retrato_de_fase.png)

**Resultados.** En ambos casos el ciclo límite es un atractor: la trayectoria parte de $(1, 0)$,
fuera de la órbita, y converge a ella. La amplitud en $x$ prácticamente no cambia con $\mu$
(2.009 frente a 2.014), mientras que la velocidad máxima pasa de 2.68 a 14.03. Con $\mu = 10$
aparecen las oscilaciones de relajación: ramas lentas con $v \approx 0$ unidas por saltos rápidos.
Ese contraste de escalas de tiempo es lo que vuelve rígido al problema.

**Verificación de los metadatos.** Los atributos del primer archivo declaran $\mu = 10$ y
SSPRK(5,4), que son los parámetros del segundo. Para establecer el $\mu$ real de cada corrida, se
reintegra la ecuación con un solver implícito independiente (Radau) y se compara con los datos:

| Archivo | Error máximo con el $\mu$ correcto | Con los otros $\mu$ probados |
|---|---|---|
| `van_der_pol_gsl_evolve.h5` | $4.8 \times 10^{-5}$ ($\mu = 1$) | entre 6.5 y 16.6 |
| `van_der_pol_gsl_evolve2.h5` | $6.0 \times 10^{-5}$ ($\mu = 10$) | entre 14.1 y 16.6 |

La diferencia de varios órdenes de magnitud identifica sin ambigüedad el $\mu$ de cada archivo,
independientemente de lo que declare su metadata.
