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

---

## Laboratorio 4 — Calle de Von Kármán en un perfil NACA 0012

![Vorticidad detrás de un NACA 0012 a 12 grados y Re = 500](./Laboratorio_4/figuras/lab04_naca.gif)

Flujo incompresible 2D alrededor de un perfil NACA 0012 a $Re = 500$, resuelto con el método de
proyección de Chorin y elementos finitos P1/P1 en FEniCSx. La pregunta es cómo dependen del ángulo
de ataque el número de Strouhal y las oscilaciones de $C_L$ y $C_D$. La corrida de producción es a
$\alpha = 12^\circ$, apenas sobre el umbral de desprendimiento, y los casos $\alpha = 0$ y
$\alpha = 20^\circ$ sirven para la verificación.

| Archivo | Contenido |
|---|---|
| [`lab04_naca.ipynb`](./Laboratorio_4/lab04_naca.ipynb) | El modelo en cinco pasos (pregunta, sistema, escalas, resolución y condiciones), la corrida de producción y sus resultados |
| [`lab04_verificacion.ipynb`](./Laboratorio_4/lab04_verificacion.ipynb) | Geometría, caso límite $\alpha = 0$, balance de masa, convergencia en $\Delta x$ y $\Delta t$, y comparación con la literatura a $20^\circ$ |
| [`lab04_modelo.py`](./Laboratorio_4/lab04_modelo.py) | Geometría, malla (gmsh), espacios y condiciones de borde, en forma importable |
| [`lab04_chorin.py`](./Laboratorio_4/lab04_chorin.py) | El solver: paso tentativo, Poisson de presión y proyección; se ejecuta con `mpirun` |
| [`lab04_analisis.py`](./Laboratorio_4/lab04_analisis.py) | $St$ por dos caminos, tasa de crecimiento de la inestabilidad y veredicto de desprendimiento |
| [`lab04_frames.py`](./Laboratorio_4/lab04_frames.py) | Campos de vorticidad a PNG, MP4 y GIF |
| [`lab04_literatura.py`](./Laboratorio_4/lab04_literatura.py) | Datos digitalizados de Gupta et al. (2023) para la validación |
| [`lab04_cola.py`](./Laboratorio_4/lab04_cola.py) | Cola para lanzar varias corridas en paralelo desde un notebook |

La corrida de producción (58 000 pasos, $t = 60 c/U$) tarda unos 75 minutos en un núcleo. Las
seis corridas de verificación, unos 45 minutos con tres en paralelo.

![Geometría del canal y del perfil](./Laboratorio_4/figuras/lab04_geometria.png)

![Malla graduada de 67 546 triángulos](./Laboratorio_4/figuras/lab04_malla.png)

### Resultados a $12^\circ$

| | Este modelo | Gupta et al. (2023) |
|---|---|---|
| $St$ (con la cuerda) | 0.655 | 0.62 (a $13^\circ$) |
| $\overline{C_L}$ | 0.489 | 0.465 |
| $\overline{C_D}$ | 0.230 | 0.225 |

Los dos estimadores de $St$ (cruces por cero y FFT) concuerdan dentro del 1.1 %, y $C_D$ oscila a la
misma frecuencia que $C_L$, como corresponde a un caso sin simetría. Como el perfil está apenas
sobre el umbral de desprendimiento ($\alpha_1 \approx 11.6^\circ$), la inestabilidad crece despacio,
como $e^{\sigma t}$ con $\sigma = 0.117$: es la fase lineal de una bifurcación de Hopf, que después
satura en el ciclo límite. Por eso la corrida necesita llegar a $t = 60$.

![Series de C_L y C_D, espectros y reparto del arrastre](./Laboratorio_4/figuras/lab04_coeficientes.png)

### Verificación

- **Caso límite $\alpha = 0$:** $\overline{C_L} = 1.6 \times 10^{-3}$ con estela estacionaria, y la
  parte viscosa de $C_D$ da 0.115, contra 0.119 de la placa plana de Blasius.
- **Balance de masa:** cierra dentro del 0.1 % a $\alpha = 0$ y del 0.7 % a $20^\circ$.
- **Convergencia (a $20^\circ$):** de la malla gruesa a la fina, $St$, $\overline{C_L}$ y
  $\overline{C_D}$ cambian entre 2.4 y 3.5 %, y al reducir el paso de tiempo a la cuarta parte
  cambian entre 0.7 y 1.3 %. Las mallas no están del todo en el régimen asintótico, así que la
  extrapolación de Richardson solo se aplica donde el orden observado es razonable.
- **Comparación con la literatura a $20^\circ$:** $St$ queda dentro del 2 % y $\overline{C_D}$ un
  7 % por encima, pero $\overline{C_L}$ queda un 18 % por encima. Esa diferencia no se debe a la
  malla, porque $\overline{C_L}$ sube al refinar; las causas candidatas son el dominio (bloqueo de
  5.7 % contra 0.4 %) y el elemento P1/P1, y no se aislaron.

![Convergencia en el tamaño de celda y en el paso de tiempo](./Laboratorio_4/figuras/verif_convergencia.png)

*Convergencia a $20^\circ$. Arriba, en el tamaño de celda en el ala $\ell_c$, con CFL 0.2; abajo,
en el CFL (proporcional a $\Delta t$), con $\ell_c = 0.02 c$. La línea segmentada es la
extrapolación de Richardson, que solo se muestra donde el orden observado está entre 0.5 y 4.*

**Pendiente.** En dos corridas ($12^\circ$ y $0^\circ$), $C_L$ y $C_D$ dan un salto pequeño en un
solo paso durante el transitorio (en $t \approx 4.6$ y $t \approx 3.5$). No hay reinicio ni
cambio de paso de tiempo, y la serie sigue suave después; como cae en el tramo que el análisis
descarta, no afecta los resultados, pero su causa no está identificada.

**Referencia.** S. Gupta, J. Zhao, A. Sharma, A. Agrawal, K. Hourigan y M. C. Thompson (2023),
*Two- and three-dimensional wake transitions of a NACA0012 airfoil*, J. Fluid Mech. **954**, A26,
doi:[10.1017/jfm.2022.958](https://doi.org/10.1017/jfm.2022.958).
