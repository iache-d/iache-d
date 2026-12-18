# ICF230 — Procesos de Transferencia de Materia y Energía

Proyectos integrados del curso **ICF230 (Procesos de Transferencia de Materia y Energía)**. Cada
proyecto incluye el código, los datos necesarios para regenerar las figuras y una descripción del
problema y de los resultados.

**Dependencias:** `numpy`, `scipy`, `matplotlib` y `h5py` (ver `requirements.txt` en la raíz del
repositorio). Las simulaciones del Proyecto Integrado 1 usan [Basilisk](http://basilisk.fr).

---

## Proyecto Integrado 1 — Mezcla de un contaminante en la estela de un cilindro

📓 [`Proyecto_Integrado_1/PI1_transporte_advectivo_difusivo.ipynb`](./Proyecto_Integrado_1/PI1_transporte_advectivo_difusivo.ipynb)

![Vorticidad y concentración en la calle de von Kármán, con el volumen de control](./Proyecto_Integrado_1/figuras/fig_campos.png)

Un contaminante entra por la mitad inferior de un canal y es arrastrado por la calle de von Kármán
que se forma detrás de un cilindro, a $Re = 160$. El flujo resuelve Navier–Stokes incompresible y el
contaminante, un trazador pasivo, sigue la ecuación de advección-difusión:

$$
\frac{\partial c}{\partial t} + \vec{u} \cdot \nabla c = D \nabla^2 c
$$

La pregunta es **cómo escala la tasa de mezcla con el número de Péclet**, $Pe = U_0 L_c / D$. Para
responderla, la ecuación se promedia sobre un volumen de control aguas abajo del cilindro: con el
teorema de transporte de Reynolds se obtienen ecuaciones globales para la concentración media y para
su segundo momento, cuyo término de disipación $\langle |\nabla c|^2 \rangle_v$ mide la tasa de
mezcla.

| Archivo | Contenido |
|---|---|
| [`PI1_transporte_advectivo_difusivo.ipynb`](./Proyecto_Integrado_1/PI1_transporte_advectivo_difusivo.ipynb) | Derivación, montaje numérico, resultados y verificación |
| [`karman_medicion.c`](./Proyecto_Integrado_1/karman_medicion.c) | La simulación en Basilisk, instrumentada para medir las cantidades globales |
| `global_D*_L*.dat` | Las series de tiempo globales de cada corrida (difusividad $D$, nivel de malla $L$) |
| [`campos/`](./Proyecto_Integrado_1/campos) | Campos de concentración y velocidad del caso base, cada 2 unidades de tiempo |

`karman_medicion.c` es una versión instrumentada del código entregado por el curso, que a su vez
adapta el ejemplo `karman.c` de Basilisk (licencia GPL). Sus cambios son la medición: un evento que
integra las cantidades globales, un volcado opcional de campos y la parametrización por línea de
comandos; el solver, la malla y las condiciones de borde son los del original.

### Resultados

El sistema alcanza un régimen estacionario estadístico en $t \approx 8$, un tiempo que fija el
llenado advectivo del volumen de control y que casi no depende de la difusividad. Se barrió $D$
manteniendo el flujo idéntico (el trazador es pasivo), para $Pe$ entre 37.5 y 2400.

![Tasa de mezcla contra Pe y su cociente con la difusión pura](./Proyecto_Integrado_1/figuras/fig_escalamiento.png)

**No hay una sola ley de potencia.** El rango barrido atraviesa un cruce entre dos mecanismos:

- **$Pe \lesssim 300$:** una interfaz que se difunde mientras el flujo la arrastra. Un modelo
  analítico sin parámetros ajustados predice $\langle |\nabla c|^2 \rangle_v = 0.185 \sqrt{Pe}$, y
  reproduce lo medido dentro del 5 %, exponente y prefactor incluidos.
- **$Pe \gtrsim 600$:** la mezcla aumentada por el estiramiento y el plegado que producen los
  vórtices. A $Pe = 2400$, la calle de von Kármán multiplica por 1.5 la tasa de mezcla respecto de la
  difusión sola.

La hipótesis inicial, que a $Pe$ alto la tasa de mezcla se vuelve independiente de la difusividad,
apunta en la dirección correcta: el exponente local de $\langle \Phi \rangle_v$ pasa de −0.54 a
−0.14. Pero en el rango simulado todavía no llega a cero.

### Verificación y validación

- **Conservación de masa:** en régimen estacionario, el flujo de contaminante por la cara de entrada
  debe valer exactamente $0.5 Pe$; lo medido se aparta como máximo un 0.024 % en los siete $Pe$.
- **Malla:** al duplicar la resolución, el observable más sensible cambia un 0.67 % en el caso base.
- **Dos rutas de cálculo:** las integrales calculadas dentro de Basilisk y en Python sobre los campos
  volcados coinciden dentro del 2 %, con la diferencia que se espera por interpolar.
- **Balance de varianza:** la producción y la disipación de varianza cierran dentro del 3 % a $Pe$
  bajo y se separan a $Pe$ alto (hasta 25 %). Esa diferencia mide la disipación numérica del
  esquema de advección, que crece con $Pe$.
- **Validación del flujo:** el número de Strouhal medido, $St = 0.193 \pm 0.003$, queda un 2 % sobre
  el rango experimental de 0.185–0.19 para un cilindro a $Re = 160$, en la dirección que predice el
  sesgo de una simulación bidimensional.

---

## Proyecto Integrado 2 — Respuesta térmica de un intercambiador geotérmico de pozo

📓 [`Proyecto_Integrado_2/PI2_BHE.ipynb`](./Proyecto_Integrado_2/PI2_BHE.ipynb)

[![Temperatura en los tubos y el grout a los 22.5 min](./Proyecto_Integrado_2/figuras/cuadro_22.5min.png)](./Proyecto_Integrado_2/animacion_bhe.mp4)

*Cuadro de la [animación](./Proyecto_Integrado_2/animacion_bhe.mp4) de los primeros 90 min: el frente caliente baja por el pipe-in.*

Un intercambiador geotérmico de pozo (BHE, *borehole heat exchanger*) en configuración U-single: el
fluido baja por un tubo, da la vuelta en el fondo y sube por el otro, intercambiando calor con el
relleno de la perforación (*grout*), que a su vez lo intercambia con el suelo. Se estudia la
respuesta del sistema cuando la temperatura de entrada sube en un escalón de 10 K.

Cada componente se describe con una temperatura por profundidad, y la conservación de la energía da
tres ecuaciones acopladas de advección-difusión con intercambio lateral; para el pipe-in,

$$
C_f \frac{\partial T_i}{\partial t} + M \frac{\partial T_i}{\partial z} = K_f \frac{\partial^2 T_i}{\partial z^2} + G_i (T_g - T_i)
$$

El sistema se resuelve **por análisis espectral**: la transformada de Laplace en el tiempo, con
$s = \sigma + i\omega$, convierte cada frecuencia en un problema de borde complejo en $z$, que se
discretiza con diferencias centradas (una matriz dispersa de 6147 incógnitas). Se resuelven las 2049
frecuencias y la temperatura en el tiempo se recupera con una FFT inversa.

| Archivo | Contenido |
|---|---|
| [`PI2_BHE.ipynb`](./Proyecto_Integrado_2/PI2_BHE.ipynb) | Modelo, sistema lineal, reconstrucción, resultados y verificación |
| [`prueba_qi_igual_qo.py`](./Proyecto_Integrado_2/prueba_qi_igual_qo.py) | Comparación de dos condiciones de borde en el fondo del pozo |
| [`animacion_bhe.py`](./Proyecto_Integrado_2/animacion_bhe.py) | Genera la animación a partir de los resultados que guarda el cuaderno |

### Resultados

![Perfiles de temperatura de las tres componentes a 22.5, 45 y 90 min](./Proyecto_Integrado_2/figuras/fig_perfiles.png)

- **El frente avanza por advección:** baja a velocidad constante (3.697 × 10⁻⁴ m/s, a 0.07 % de la
  rapidez del fluido) y llega al fondo a los 45 min. En ese tiempo la difusión lo ensancha apenas
  unos 2 cm, porque el número de Péclet del pozo es del orden de 4000.
- **El grout hace de intermediario:** recibe calor del pipe-in y lo entrega al suelo. El pipe-out
  cambia de papel según la profundidad: cerca de la superficie gana calor del grout y, donde ya
  llegó el fluido caliente de vuelta, se lo cede.
- **Contra la solución analítica de van Genuchten,** que supone el medio alrededor del tubo a
  temperatura fija, el pipe-in queda siempre por encima: 0.10 K a 22.5 min y 0.55 K a 90 min. Como
  en el modelo el grout se calienta, el fluido pierde menos calor, y la diferencia crece con el
  tiempo.

![Pipe-in contra la solución de van Genuchten](./Proyecto_Integrado_2/figuras/fig_comparacion.png)

**La condición en el fondo.** Como el fluido da la vuelta, la continuidad del flujo de energía es
$q_i = -q_o$ (los flujos se definen en el sentido de cada tubo). La alternativa $q_i = q_o$ deja la
temperatura absoluta en la condición, y se probó: el fondo queda a −6.7 °C con la temperatura en
°C y a −437.6 °C, bajo el cero absoluto, con la temperatura en K.

![Perfiles de los tubos con las dos condiciones de borde en el fondo](./Proyecto_Integrado_2/figuras/fig_condicion_fondo.png)

### Verificación

- **Escalón de entrada:** se recupera en $z = 0$ con un error de a lo más 0.021 K después de los
  primeros 5 min. La oscilación que queda es el truncamiento de la serie de Fourier de una señal con
  un salto; un filtro de Lanczos la elimina sin cambiar el interior en más de 0.008 K.
- **Convergencia en la malla:** el error baja con orden 2, el de las diferencias centradas. Con la
  malla de trabajo es menor que 0.01 K, unas 60 veces menos que la diferencia con van Genuchten: esa
  diferencia es física, no numérica.
- **Verificación independiente:** las mismas ecuaciones integradas directamente en el tiempo con
  Crank-Nicolson, sin transformada ni FFT, coinciden con la solución espectral dentro de 0.007 K.
