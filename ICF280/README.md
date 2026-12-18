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

La ecuación del calor, primero con diferencias finitas y después con elementos finitos, siempre
contra una solución exacta para medir el error.

| Archivo | Contenido |
|---|---|
| [`ftcs_calor.ipynb`](./Laboratorio_3/ftcs_calor.ipynb) | Conducción de calor en una losa con FTCS (diferencias finitas explícitas) |
| [`lab03_poisson.py`](./Laboratorio_3/lab03_poisson.py) | Poisson en el cuadrado unitario con solución exacta cuadrática |
| [`lab03_calor.py`](./Laboratorio_3/lab03_calor.py) | Esquema $\beta$ para la ecuación del calor, con cinco verificaciones de respuesta exacta conocida |
| [`lab03_suelo.py`](./Laboratorio_3/lab03_suelo.py) | Onda térmica diaria en el suelo, con estudio de convergencia y del transiente |

Cada script se ejecuta con `python <archivo>.py` y escribe sus figuras en `figuras/`.

### FTCS para la ecuación del calor

Una losa inicialmente fría cuyas dos caras se mantienen calientes, en variables adimensionales:

$$
\frac{\partial T}{\partial \tau} = \frac{\partial^2 T}{\partial X^2}, \qquad T(0, X) = 0, \qquad T(\tau, 0) = T(\tau, 1) = 1
$$

El método explícito FTCS solo es estable con $s = \Delta\tau / \Delta X^2 \le 1/2$, y el cuaderno
justifica la malla desde ahí: con $s = 1/2$ el modo más corto de la malla deja de amortiguarse, y con
$s = 1/6$ se anula el término principal del error de truncamiento. Contra la solución exacta en
serie, el error es de orden 2 incluso con $s = 1/6$, porque la discontinuidad inicial entre las caras
y el interior limita el orden; partiendo de un perfil suave, ese mismo $s$ da orden 4. El costo crece
como $N^3$, que es lo que motiva el esquema implícito de `lab03_calor.py`.

![Perfiles de temperatura con FTCS y su error contra la solución exacta](./Laboratorio_3/figuras/ftcs_error.png)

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

---

## Laboratorio 5 — Convección de Rayleigh–Bénard–Darcy

![Temperatura en tres estados estacionarios a Ra = 300](./Laboratorio_5/figuras/campos_T_ra300.png)

Convección térmica en un medio poroso calentado desde abajo, en un rectángulo de $2H \times H$ con
paredes laterales impermeables y aisladas. El modelo es Darcy con la aproximación de Boussinesq,
en forma adimensional:

$$
\vec{v} = -\nabla p + \Theta \hat{z}, \qquad \nabla \cdot \vec{v} = 0, \qquad
\frac{\partial \Theta}{\partial t} - w + \vec{v} \cdot \nabla \Theta = \frac{1}{Ra} \nabla^2 \Theta
$$

con $\Theta$ la perturbación del perfil conductivo $1 - z$. Se resuelve con elementos finitos P1
en FEniCSx (temperatura con Euler implícito y SUPG) sobre una malla de gmsh refinada en las capas
límite según $Ra$.

| Archivo | Contenido |
|---|---|
| [`rbd.py`](./Laboratorio_5/rbd.py) | El solver de Darcy y la verificación a $Ra = 100$ |
| [`dominio.py`](./Laboratorio_5/dominio.py) | La malla, con refinamiento estático en tres zonas que depende de $Ra$ |
| [`estudio_malla.py`](./Laboratorio_5/estudio_malla.py) | Búsqueda de la malla más barata con error bajo una tolerancia |
| [`visualizar.py`](./Laboratorio_5/visualizar.py), [`cadena.py`](./Laboratorio_5/cadena.py) | Corridas desde ruido y continuación en $Ra$ (cada corrida parte del estado final de la anterior) |
| [`brinkman.py`](./Laboratorio_5/brinkman.py) | Darcy–Brinkman, para imponer paredes adherentes (no-slip) |
| [`balance.py`](./Laboratorio_5/balance.py) | Nu de pared y balance de varianza térmica, como posproceso de los campos |
| [`figura_nu_ra.py`](./Laboratorio_5/figura_nu_ra.py), [`figura_balance.py`](./Laboratorio_5/figura_balance.py) | Las figuras de resultados, desde [`resultados/balance/`](./Laboratorio_5/resultados/balance) |
| [`corridas/`](./Laboratorio_5/corridas) | Los scripts que lanzaron cada serie de simulaciones |

Los campos de las simulaciones (unos 9 GB) no se incluyen; las figuras de resultados se regeneran
desde los resúmenes de `resultados/balance/`.

### Verificación y malla

A $Ra = 100$, la tasa de crecimiento inicial de la perturbación es 0.293, contra 0.303 de la teoría
lineal (3 %), y el Nusselt volumétrico (2.650) coincide con el de las paredes (2.649 y 2.647) al
0.1 %. El estudio de malla busca la malla más barata con un error menor al 1 % respecto de una
referencia, que a su vez está convergida (difiere en $10^{-4}$ de otra con la mitad del tamaño de
celda). La malla elegida tiene 1 884 triángulos, es 125 veces más barata que la referencia y
queda con un error de 0.9 %. La [figura del refinamiento](./Laboratorio_5/figuras/dominio_refinamiento.png)
muestra las mallas para varios $Ra$.

![Estudio de malla: costo contra error, y perfil cerca de la pared caliente](./Laboratorio_5/figuras/estudio_malla_Ra100.png)

### Histéresis: varios estados para el mismo $Ra$

El estado final depende de la historia. Continuando en $Ra$ desde un estado de un par de rollos, el
sistema se mantiene en esa rama; partiendo de un estado con 3 pares de rollos, se mantiene en esa
otra. Las dos ramas son estacionarias en un rango común, así que para un mismo $Ra$ coexisten dos
estados con distinto transporte de calor: a $Ra = 300$, $Nu = 4.51$ con un par y $Nu = 4.96$ con 3
pares. La rama de 3 pares es estacionaria entre $Ra = 150$ y 1000, es reversible (la subida y la
bajada coinciden en 3 o 4 cifras) y pasa a oscilar entre 1000 y 1150.

![Nu contra Ra: ramas de la histéresis sobre la literatura](./Laboratorio_5/figuras/nu_vs_ra_histeresis.png)

La rama de 3 pares calza con la de Otero et al. (2004) dentro del 0.1 al 1 % entre $Ra = 150$ y
700, incluido el Nusselt bajo de $Ra = 150$, que corresponde al arranque de esa rama. La rama de un
par calza con Hewitt et al. (2012) en $Ra = 50$ y 300.

### Balance de varianza térmica

Multiplicando la ecuación de $\Theta$ por $\Theta$ e integrando se obtiene una segunda ley de
conservación: la varianza la produce el flujo de calor convectivo $\mathcal{F}$ y la destruye la
difusión $\Phi$, y en estado estacionario $\mathcal{F} = \Phi$. Medido en los campos guardados, el
balance cierra al 0.05 % en $Ra = 50$ y entre 0.7 y 1.2 % en $Ra$ de 300 a 1000. El error crece con
$Ra$ porque las capas límite se adelgazan.

![Balance de varianza: producción, disipación y su diferencia](./Laboratorio_5/figuras/balance_varianza.png)

![Disipación local de varianza en los tres estados a Ra = 300](./Laboratorio_5/figuras/campos_phi_ra300.png)

### Paredes adherentes

Darcy solo admite que la velocidad normal se anule en las paredes. Para imponer no deslizamiento se
agrega el término de Brinkman,

$$
\vec{v} - Da \nabla^2 \vec{v} = -\nabla p + \Theta \hat{z},
$$

con $Da = 10^{-3}$. Con paredes deslizantes, Brinkman recupera Darcy (2.600 contra
2.650 a $Ra = 100$), lo que verifica el código. Con paredes adherentes, la capa viscosa frena las
plumas: el transporte de calor baja un 20 % a $Ra = 100$ y casi un 45 % a $Ra = 1200$.

![Nu contra Ra con paredes deslizantes y adherentes](./Laboratorio_5/figuras/nu_vs_ra_paredes_informe.png)

**Referencias.** D. R. Hewitt, J. A. Neufeld y J. R. Lister (2012), *Ultimate regime of high
Rayleigh number convection in a porous medium*, Phys. Rev. Lett. **108**, 224503.
J. Otero, L. A. Dontcheva, H. Johnston, R. A. Worthing, A. Kurganov, G. Petrova y C. R. Doering
(2004), *High-Rayleigh-number convection in a fluid-saturated porous layer*, J. Fluid Mech.
**500**, 263–281.

El [Proyecto Integrado 3](#proyecto-integrado-3) se desarrolló sobre este mismo código: el estudio de
Nu contra Ra con los dos tipos de pared, el balance de varianza y la comparación con la literatura
son parte de ese proyecto.

---

## Proyecto Integrado 1 — Métodos para problemas de valor inicial

| Cuaderno | Contenido |
|---|---|
| [`pi1_problema1_metodos_clasicos.ipynb`](./Proyecto_Integrado_1/pi1_problema1_metodos_clasicos.ipynb) | Euler, Heun y RK4: órdenes de convergencia y sensibilidad al paso en precisión simple y doble |
| [`pi1_problema2_van_der_pol.ipynb`](./Proyecto_Integrado_1/pi1_problema2_van_der_pol.ipynb) | Oscilador de Van der Pol con los integradores de GSL, paso fijo contra paso adaptativo |

### Problema 1: truncamiento contra redondeo

Sobre $y' = (t - y)/2$, con $y(0) = 1$ y solución exacta conocida, los tres métodos muestran sus
órdenes teóricos: al partir el paso por la mitad, el error se divide por 2, 4 y 16. Al seguir
refinando con $h_k = 2^{-k}$, el error total se comporta como

$$
E(h) \approx C_T h^p + C_R \frac{\varepsilon}{h}
$$

con una rama de truncamiento, un mínimo y una rama de redondeo, ruidosa. Como el paso óptimo escala
como $h^{*} \sim \varepsilon^{1/(p+1)}$, un método de orden alto llega antes a su piso: RK4 en doble
precisión alcanza $2.2 \times 10^{-16}$ con unos 3 mil pasos, mientras Euler sigue bajando con
$10^{8}$ pasos. En precisión simple el piso sube en un factor $\sim 5 \times 10^{8}$, y las tres
regiones aparecen para los tres métodos.

![Error final contra el paso en precisión simple y doble](./Proyecto_Integrado_1/figuras/fig3_sensibilidad.png)

### Problema 2: lo que la tolerancia controla y lo que no

El oscilador de Van der Pol, adimensionalizado, depende de un solo parámetro $\mu$. Con el
`rk2` de GSL y paso fijo, las corridas con $h = 10^{-2}$ abortan: el control de error sigue activo
aunque el paso esté fijo, y como no puede achicar el paso para cumplir la tolerancia de $10^{-8}$, se
detiene. Desactivando ese control y midiendo el error contra una referencia (`rk8pd` adaptativo con
$\varepsilon = 10^{-12}$, que coincide con dos integradores de SciPy dentro de $10^{-12}$), aparecen
dos resultados:

- El `rk2` de GSL converge con orden 3, no 2 ($p$ entre 2.99 y 3.07): es un par empotrado (2,3) que
  avanza con la solución de tercer orden.
- Con $h = 10^{-4}$ y $\mu = 1$, el error ($\sim 10^{-10}$) ya es redondeo acumulado sobre $10^{6}$
  pasos, la misma rama del Problema 1.

Con el driver adaptativo ninguna corrida falla y el paso inicial deja de importar. El intervalo de
salida no cambia la integración, pero sí lo que se mide: con $\mu = 10$, muestrear cada 1.0 en vez de
cada 0.1 subestima el máximo de la velocidad en un 10 %, porque los saltos rápidos duran $\sim 1/\mu$.
Desde dos condiciones iniciales distintas, la órbita converge al mismo ciclo límite, con amplitudes
que coinciden en cinco cifras.

![Retratos de fase de Van der Pol para mu igual a 1 y 10, desde dos condiciones iniciales](./Proyecto_Integrado_1/figuras/fig4_retratos_fase.png)

El integrador `gsl_evolve`, entregado por el curso, no se incluye: el Problema 2 se publica con sus
salidas guardadas.

---

## Proyecto Integrado 2 — Onda térmica diaria bajo una inclusión conductora

![Campo de temperatura a las 10.2 h, sin inclusión y con una inclusión 100 veces más conductora](./Proyecto_Integrado_2/Problema_2/figuras/campos_10h.png)

¿Cómo cambian la amplitud y el desfase de la onda térmica diaria bajo una inclusión enterrada, al
aumentar su conductividad? El suelo ocupa el primer metro y medio, con la superficie oscilando cada
día y una inclusión cuadrada de 0.2 m cuyo techo está a 0.1 m de profundidad. La temperatura se
registra en S1, 0.1 m bajo la inclusión, y en S2, a la misma profundidad pero a un costado:

$$
\rho c \frac{\partial T}{\partial t} = \nabla \cdot (k \nabla T), \qquad T(x, z = 0, t) = T_R + T_A \sin(\omega t)
$$

con $k = k_0$ en el suelo y $k = k_I$ en la inclusión, para $k_I/k_0 = 1$, 10 y 100. Se resuelve con
elementos P1 en FEniCSx y Euler implícito.

| Archivo | Contenido |
|---|---|
| [`pi2_calor.py`](./Proyecto_Integrado_2/pi2_calor.py) | El código común: parámetros, malla conforme con la inclusión, esquema, sondas, ajuste armónico y soluciones de referencia |
| [`Modelo/pi2_modelo.ipynb`](./Proyecto_Integrado_2/Modelo/pi2_modelo.ipynb) | Construcción del modelo: supuestos, escalas y resolución |
| [`Problema_1/pi2_problema1.ipynb`](./Proyecto_Integrado_2/Problema_1/pi2_problema1.ipynb) | Forma débil y verificación contra una solución exacta |
| [`Problema_2/pi2_problema2.ipynb`](./Proyecto_Integrado_2/Problema_2/pi2_problema2.ipynb) | La inclusión: hipótesis, simulaciones, refinamientos y discusión |
| [`Problema_2/campos_paraview.py`](./Proyecto_Integrado_2/Problema_2/campos_paraview.py) | Los campos de temperatura con ParaView |

### Verificación

Contra una solución exacta, el error es de orden 2 en $h$ y de orden 1 en $\Delta t$, como
corresponde a P1 y Euler implícito. Los dos errores tienen signos opuestos y se cancelan en parte,
así que refinar solo $\Delta t$ hace *crecer* el error total: separarlos fue lo que mostró que la
implementación está bien. En el caso sin inclusión, la discretización cambia de forma calculable la
atenuación y el retraso de la onda, y esa predicción coincide con la simulación dentro del 0.1 % y
0.003 h.

### Resultados

La hipótesis se escribió antes de simular, usando como cota la inclusión reemplazada por una capa
horizontal infinita, que tiene solución exacta.

| $k_I/k_0$ | $A/T_A$ en S1 | $\tau$ en S1 | $A/T_A$ en S2 | $\tau$ en S2 |
|---|---|---|---|---|
| 1 | 0.083 | 9.3 h | 0.083 | 9.3 h |
| 10 | 0.135 | 6.9 h | 0.090 | 9.4 h |
| 100 | 0.151 | 6.4 h | 0.093 | 9.4 h |

Bajo la inclusión, la oscilación diaria llega cerca de un 80 % más grande y casi 3 horas antes. El
efecto se satura: con $k_I/k_0 = 10$ la longitud de penetración de la inclusión (0.51 m) ya supera
su tamaño, la inclusión queda casi isoterma y más conductividad agrega poco. A un costado, a unas
dos longitudes de penetración del suelo, el efecto casi desaparece. Con resolución fina, la mejor
estimación para $k_I/k_0 = 100$ es $A/T_A = 0.151 \pm 0.001$ y $\tau = 6.49 \pm 0.03$ h.

![Amplitud y retraso a lo largo del eje de la inclusión, comparados con la capa infinita](./Proyecto_Integrado_2/Problema_2/figuras/perfil_A_tau.png)

La hipótesis se cumple en casi todo, con una excepción. La capa infinita resultó ser el caso más
favorable para la amplitud, pero no del todo para el retraso: con $k_I/k_0 = 100$ la inclusión real
adelanta la onda 0.1 h más que la capa, porque también recibe calor por los costados.

---

## Proyecto Integrado 3

**Convección de Rayleigh–Bénard–Darcy.** El código, las figuras y los resultados están en el
[Laboratorio 5](./Laboratorio_5), que sirvió de base para este proyecto: Nu contra Ra entre 50 y
1200 con paredes deslizantes y adherentes, el balance de varianza térmica y la comparación con
Hewitt et al. (2012) y Otero et al. (2004). Su descripción está en la sección del Laboratorio 5,
más arriba.

---

## Proyecto Integrado 4 — Convección bajo el hielo

![Plumas de agua tibia bajo el hielo a Ra = 10^4, en t = 50 y t = 200](./Proyecto_Integrado_4/figuras/campo_plumas.png)

En invierno, la radiación solar atraviesa el hielo de un lago y calienta el agua de abajo. Entre 0 y
4 °C el agua más tibia es más densa, así que el agua que se calienta bajo el hielo se hunde en
plumas. La pregunta es cuánto calor llega al hielo (el número de Nusselt) y cómo depende del número
de Rayleigh $Ra$, de la intensidad de la radiación $\tilde\sigma$ y de la condición de pared
(no-slip o free-slip), con $Pr = 10$. El modelo es Navier–Stokes con la aproximación de Boussinesq,
con $z$ hacia abajo desde el hielo y la flotación cuadrática del agua cerca de su máximo de
densidad:

$$
\nabla \cdot \vec{u} = 0, \qquad
\frac{\partial \vec{u}}{\partial t} + (\vec{u} \cdot \nabla) \vec{u} = -\nabla p + \frac{Pr}{Ra} \nabla^2 \vec{u} - T^2 \hat{z}, \qquad
\frac{\partial T}{\partial t} + \vec{u} \cdot \nabla T = \frac{1}{Ra} \left( \nabla^2 T - \tilde\sigma e^{-z} \right)
$$

donde $T$ vale 0 en el máximo de densidad (3.98 °C) y la fuente es la radiación absorbida, que decae
con la profundidad. Se resuelve en FEniCSx con el método de proyección de Chorin, elementos de
Taylor–Hood, SUPG para la temperatura y una malla graduada que se afina bajo el hielo.

![Esquema del dominio y densidad del agua entre 0 y 8 °C](./Proyecto_Integrado_4/figuras/esquema_montaje.png)

| Archivo | Contenido |
|---|---|
| [`hielo.py`](./Proyecto_Integrado_4/hielo.py) | El solver |
| [`nusselt.py`](./Proyecto_Integrado_4/nusselt.py) | El estado conductivo-radiativo $T_s(z)$ y el cálculo de Nu en el hielo |
| [`quiescente.py`](./Proyecto_Integrado_4/quiescente.py) | La ecuación del calor 1D con la fuente, referencia sin convección |
| [`analisis_nu.py`](./Proyecto_Integrado_4/analisis_nu.py) | El análisis de Nu de cada corrida: series, promedios, volumen de control y balance de energía |
| [`figuras_nu.py`](./Proyecto_Integrado_4/figuras_nu.py) | Las figuras de Nu, desde los resúmenes de [`datos/`](./Proyecto_Integrado_4/datos) |
| [`figura_campo.py`](./Proyecto_Integrado_4/figura_campo.py) | La figura de los campos, desde dos capturas de ParaView |
| [`figuras_laminas.py`](./Proyecto_Integrado_4/figuras_laminas.py), [`tramos.py`](./Proyecto_Integrado_4/tramos.py) | Figuras complementarias; necesitan las corridas completas, que no se incluyen |

Las corridas completas ocupan unos 8 GB. En `datos/` van los resúmenes de las diez corridas del
análisis (series de tiempo y perfiles horizontales, 10 MB), con los que `figuras_nu.py` regenera sus
figuras.

### Estado inicial y número de Nusselt

Las corridas parten del estado conductivo-radiativo $T_s(z)$: conducción con la fuente hasta una
profundidad $\delta$ y agua a la temperatura del fondo debajo. Nu es el flujo al hielo dividido por
el de ese estado. $\tilde\sigma = 60$ sale de datos medidos bajo hielo (unos 50 W/m² de radiación,
un largo de absorción de 2 m y una diferencia de 3 K entre el máximo de densidad y el fondo).

Pero $T_s$ no es estacionario: la radiación absorbida bajo $\delta$ sigue calentando esa agua, y el
flujo al hielo sube aunque no haya convección. Por eso la referencia es el Nusselt de conducción
pura, $Nu_{1D}$, y el cociente $Nu/Nu_{1D}$ separa lo que agregan las plumas.

![Estado conductivo-radiativo y Nusselt de conducción pura](./Proyecto_Integrado_4/figuras/ts_inicial.png)

### Verificación

- **Antes de que nazcan las plumas**, Nu sigue a la conducción 1D.
- **Volumen de control:** el flujo al hielo calculado como radiación absorbida, menos lo que se
  almacena, menos lo que sale por el fondo, coincide con el del gradiente en el hielo dentro del 1 al
  8 % en los casos principales (16 % con $\tilde\sigma = 10$).
- **Malla:** a $Ra = 10^4$, tres mallas distintas dan ⟨Nu⟩ entre 1.48 y 1.62. A $Ra = 2 \times 10^5$
  la malla más gruesa da un 25 % más que la fina y todas terminan divergiendo, así que el estudio
  llega hasta ese valor.

### Resultados

![Series de Nu en tres Ra, con la conducción pura de referencia](./Proyecto_Integrado_4/figuras/nu_series.png)

No hay régimen estacionario estricto, porque la columna se sigue calentando. ⟨Nu⟩ se promedia en la
meseta, hasta que el agua supera los 4 °C, el fondo contamina el dominio o la corrida diverge.

| Caso | ⟨Nu⟩ | ⟨Nu₁D⟩ | ⟨Nu⟩/⟨Nu₁D⟩ |
|---|---|---|---|
| $Ra = 10^3$ | 1.81 | 2.32 | 0.78 |
| $Ra = 10^4$ | 1.53 | 1.55 | 0.98 |
| $Ra = 2 \times 10^5$ | 1.68 | 1.00 | 1.68 |
| $Ra = 10^4$, free-slip | 3.58 | 1.48 | 2.42 |
| $Ra = 10^4$, $\tilde\sigma = 10$ | 1.33 | 1.29 | 1.04 |

- **Escalamiento.** ⟨Nu⟩ casi no cambia con $Ra$ (el ajuste da $Ra^{-0.01}$), pero la conducción pesa
  cada vez menos: lo que agregan las plumas, $Nu/Nu_{1D}$, crece como $Ra^{0.15}$. Con tres valores
  de $Ra$ el exponente es indicativo.
- **Paredes.** Con free-slip el flujo llega hasta el hielo sin esfuerzo de pared y Nu es 2.4 veces el
  de conducción; con no-slip queda casi sobre la conducción.
- **Radiación débil.** Con $\tilde\sigma = 10$ la capa conductiva es 2.6 veces más gruesa y las
  plumas casi no agregan transporte.

![Nu contra Ra y el cociente con la conducción pura](./Proyecto_Integrado_4/figuras/escalamiento.png)

### ¿Cuánto calor llega al hielo?

El flujo convectivo medio es negativo bajo unos 0.2 a 0.5 largos de absorción: va hacia abajo. Las
plumas se llevan el agua más tibia, que es la más densa, lejos del hielo. Con no-slip, al hielo llega
entre un 16 y un 19 % de la radiación absorbida, y cerca de tres cuartos se almacenan en la columna.
**En agua bajo 4 °C, la convección no le trae calor al hielo: lo hunde.**

![Flujo convectivo medio y balance de la radiación absorbida](./Proyecto_Integrado_4/figuras/balance_flujo.png)

### Inicio de las plumas

Dos corridas largas con parámetros físicos completos (agua natural, con un largo de absorción de
1 m, y agua pura, con 2 m) se comparan con la fórmula de inicio de Smith et al. La energía cinética
crece varios órdenes de magnitud cuando nacen las plumas; en agua natural el inicio coincide con la
predicción dentro del 4 %, y en agua pura llega un 15 % antes.

![Energía cinética contra el tiempo y el inicio predicho por Smith et al.](./Proyecto_Integrado_4/figuras/inicio_smith.png)

**Referencias.** Smith, Yan, Wagner, Pujara y Franck (2026), *Onset of Radiatively Driven
Convection in Ice-Covered Freshwater Lakes*, arXiv:2610.42089 (preprint). Ulloa, Wüest y Bouffard
(2018), *Mechanical energy budget and mixing efficiency for a radiatively heated
ice-covered waterbody*, J. Fluid Mech. **852**, R1, doi:[10.1017/jfm.2018.587](https://doi.org/10.1017/jfm.2018.587).
