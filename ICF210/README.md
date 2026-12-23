# ICF210 — Instrumentación en Astroingeniería

Tareas con análisis de datos del curso **ICF210 (Instrumentación en Astroingeniería)**. Cada tarea
incluye los scripts, las figuras y una descripción del método y de los resultados.

> ⚠️ **Sobre los datos:** las imágenes FITS de la Tarea 2 **no están incluidas** en el repositorio
> por su tamaño. Los scripts que las leen se publican como referencia del método de análisis; la
> tabla de fotometría y las figuras que producen sí están incluidas. `plan_10marzo.py` no usa
> imágenes y se ejecuta tal cual.

**Dependencias:** `numpy`, `matplotlib`, `astropy` y `photutils` (ver `requirements.txt` en la raíz
del repositorio).

---

## Tarea 2 — Caracterización de una cámara CCD y fotometría de M6

![Imagen en color del cúmulo M6 con las diez estrellas más brillantes medidas](./Tarea_2/figuras/m6_rgb.png)

Una imagen CCD cruda no mide solo la luz de los objetos: cada píxel suma un nivel fijo de la
electrónica (*bias*) y una señal térmica que crece con la temperatura del sensor y con el tiempo de
exposición (corriente oscura). Aquí se mide cómo depende de la temperatura la corriente oscura de una
cámara SBIG ST-8300, se planifica una noche de observación y se calibran imágenes del cúmulo abierto
M6 para hacer fotometría de apertura.

| Archivo | Contenido |
|---|---|
| [`dark_comparacion.py`](./Tarea_2/dark_comparacion.py) | Ruido de lectura y píxeles calientes contra la temperatura, con la incertidumbre del ajuste |
| [`dark_sbig_figura.py`](./Tarea_2/dark_sbig_figura.py) | Figura de la corriente oscura |
| [`plan_10marzo.py`](./Tarea_2/plan_10marzo.py) | Noche astronómica, Luna y altura de seis cúmulos para una noche de observación |
| [`fotometria_m6.py`](./Tarea_2/fotometria_m6.py) | Calibración, fotometría de apertura e imagen en color de M6 |
| [`m6_fotometria.txt`](./Tarea_2/m6_fotometria.txt) | Posición y magnitudes instrumentales de las 38 estrellas medidas |

### Corriente oscura

Restar a cada dark un bias tomado a otra temperatura falsea la medición, porque el nivel de base de la
imagen también cambia y se confunde con corriente oscura. Por eso se usa un indicador que no depende de
ese nivel: la **fracción de píxeles calientes**, los que superan la mediana de su propio dark en más de
5 veces el ruido de lectura. Ese ruido se obtiene de la resta de dos bias y vale 26 ADU.

![Fracción de píxeles calientes contra la temperatura del sensor](./Tarea_2/figuras/dark_sbig.png)

En 14 darks de 180 s, la fracción pasa de 0.11 % a −20 °C a 0.57 % a 10 °C. Un ajuste exponencial da
que **se duplica cada 11.7 ± 0.5 °C**. La incertidumbre es solo la estadística del ajuste: el punto de
−20 °C queda algo por sobre la recta, así que la ley exponencial es una aproximación en este rango.

### Planificación de la observación

Con las efemérides de `astropy` se calculan la noche astronómica, la posición de la Luna y la altura de
seis cúmulos durante una noche de marzo. El Cúmulo del Joyero (NGC 4755) pasa unas 7 horas sobre los
40° de altura y alcanza los 63°, con masa de aire 1.12 y sin Luna en el cielo. Las coordenadas del sitio
son aproximadas.

### Fotometría de M6

Se usó una exposición por filtro: 20 s en rojo y 30 s en verde y azul, con el sensor a −20 °C. A cada
imagen se le resta el bias maestro y la corriente oscura escalada a su tiempo de exposición; luego se
alinean los filtros y se mide cada estrella con una apertura de 8 píxeles y un anillo de cielo de 14 a
22 píxeles. De las 44 estrellas detectadas se conservan 38, sin las saturadas, las cercanas al borde ni
las que tienen una vecina demasiado próxima.

![Diagrama color-magnitud instrumental de las 38 estrellas](./Tarea_2/figuras/m6_cmd.png)

El color $m_B - m_R$ va de 0.1 a 2.8, y las estrellas más rojas aparecen entre las más débiles.

**Limitaciones.** Las magnitudes son instrumentales: no se observaron estrellas estándar, así que solo
sirven para comparar las estrellas entre sí. Tampoco se tomaron *flats*, y por eso en la imagen en color
se ven sombras circulares de polvo; una estrella que cae sobre una de ellas aparece más débil de lo que
es. Los filtros se alinean en pasos de 4 píxeles: afinar el alineado a 1 píxel cambia las magnitudes a lo
más en 0.01 en las diez estrellas más brillantes y hasta en 0.16 en las demás.
