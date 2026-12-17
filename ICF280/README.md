# ICF280 — Taller de Modelamiento y Simulación de Sistemas Complejos

Laboratorios y proyectos del curso **ICF280 (Taller de Modelamiento y Simulación de Sistemas
Complejos)**, segundo semestre de 2026. Cada unidad incluye el código, las figuras y una
descripción del problema y de los resultados.

**Dependencias:** `numpy`, `scipy`, `matplotlib`, `h5py` (ver `requirements.txt` en la raíz del
repositorio). Las simulaciones de elementos finitos usan además
[FEniCSx](https://fenicsproject.org) (`dolfinx` 0.10 o posterior) y `pyvista`, que se instalan
con conda: `conda install -c conda-forge fenics-dolfinx pyvista`.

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

---

## Laboratorio 3 — Elementos finitos con FEniCSx: Poisson y onda térmica en el suelo

Primeros problemas con elementos finitos, siempre contra una solución exacta para medir el error.

| Archivo | Contenido |
|---|---|
| [`lab03_poisson.py`](./Laboratorio_3/lab03_poisson.py) | Poisson en el cuadrado unitario con solución exacta cuadrática |
| [`lab03_calor.py`](./Laboratorio_3/lab03_calor.py) | Esquema $\beta$ para la ecuación del calor, con cinco verificaciones de respuesta exacta conocida |
| [`lab03_suelo.py`](./Laboratorio_3/lab03_suelo.py) | Onda térmica diaria en el suelo, con estudio de convergencia y del transiente |

Cada script se ejecuta con `python <archivo>.py` y escribe sus figuras en `figuras/`.

### Poisson con solución exacta

$$
-\nabla^2 u = -6 \quad \text{en } [0,1]^2, \qquad u = 1 + x^2 + 2y^2 \quad \text{en el borde}
$$

Con elementos P1 sobre una malla uniforme, el error $L^2$ baja como $O(h^2)$, mientras que en
los vértices la solución discreta coincide con la exacta hasta el redondeo. Ese error de
redondeo crece al refinar, en promedio un factor 4 por cada duplicación de $N$, porque el número
de condición de la matriz de rigidez va como $h^{-2}$.

![Convergencia del error L2 y del error en los vértices para Poisson](./Laboratorio_3/figuras/lab03_convergencia.png)

![Solución de Poisson sobre la malla y como superficie](./Laboratorio_3/figuras/lab03_solucion.png)

### Onda térmica diaria en el suelo

$$
\rho c \frac{\partial T}{\partial t} = \nabla \cdot (k \nabla T), \qquad
T(t, 0) = T_R + T_A \sin(\omega t), \qquad \frac{\partial T}{\partial y}\bigg|_{y = D} = 0
$$

con $k = 2.3$ W/(m K), $\rho = 1500$ kg/m³, $c = 1600$ J/(kg K), un período de 24 h y un dominio
de $D = 1.5$ m. La onda se amortigua en una profundidad característica $d = 16.2$ cm, así que al
fondo llega apenas el 0.01 % de la amplitud de superficie. El problema se resuelve en 1D con
Crank–Nicolson ($\beta = 1/2$) y se compara con la solución exacta del medio semi-infinito:

$$
T(t, y) = T_R + T_A e^{-a y} \sin(\omega t - a y), \qquad a = \sqrt{\frac{\omega \rho c}{2k}}
$$

![Perfiles de temperatura del día 3 comparados con la solución exacta](./Laboratorio_3/figuras/lab03_suelo_perfiles.png)

**Convergencia.** Partiendo de la solución exacta, el error es de orden 2 en $\Delta z$ y en
$\Delta t$. En el estudio temporal el número de Fourier llega a $s = 1413$, muy por encima del
límite $s \le 1/2$ de FTCS: ninguna de esas corridas sería estable con un esquema explícito. Con
la malla más fina, el error deja de bajar en $2.9 \times 10^{-4}$ °C y se concentra en el fondo:
ahí la solución semi-infinita no cumple la condición de flujo nulo, así que esa diferencia no
depende ni de $\Delta z$ ni de $\Delta t$.

![Orden de convergencia en el espacio y en el tiempo](./Laboratorio_3/figuras/lab03_suelo_convergencia.png)

**Transiente del dominio finito.** Partiendo de $T = T_R$, como pide el enunciado, la diferencia
con la solución exacta no viene de la discretización sino del estado inicial, que no es el
periódico. Ese desajuste solo puede salir por la superficie y decae con el modo más lento del
dominio, $\tau = 1/(\alpha (\pi / 2D)^2) = 11.0$ días; el valor medido entre los días 10 y 20 es
11.07 días. Comparar con la solución exacta durante los primeros días mide sobre todo este
transiente, no el error numérico.

![Decaimiento del transiente del dominio finito](./Laboratorio_3/figuras/lab03_suelo_transiente.png)
