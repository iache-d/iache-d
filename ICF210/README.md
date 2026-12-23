# ICF210 — Instrumentación en Astroingeniería

Tareas con análisis de datos del curso **ICF210 (Instrumentación en Astroingeniería)**. Cada tarea
incluye los scripts, las figuras y una descripción del método y de los resultados.

> ⚠️ **Sobre los datos:** las imágenes FITS de la Tarea 2 **no están incluidas** en el repositorio
> por su tamaño. Los scripts que las leen se publican como referencia del método de análisis; la
> tabla de fotometría y las figuras que producen sí están incluidas. `plan_10marzo.py` no usa
> imágenes y se ejecuta tal cual. La Tarea 3 sí incluye la foto que analiza.

**Dependencias:** `numpy`, `scipy`, `matplotlib`, `pillow`, `astropy` y `photutils` (ver
`requirements.txt` en la raíz del repositorio).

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

---

## Tarea 3 — Espectrógrafo de rendija con red de difracción

**Autores:** Ignacio Díaz · Flavia Pedraza

Construcción y calibración de un espectrógrafo de bajo costo: un tubo de cartón de 17.7 cm con una
rendija de 1.18 mm en un extremo, una red de transmisión de 1000 líneas/mm en el otro y la cámara de un
teléfono como detector. Con incidencia normal, la red desvía cada longitud de onda en un ángulo distinto,

$$
d \sin\theta = m \lambda
$$

y en primer orden ($m = 1$) la relación entre píxel y longitud de onda es casi lineal, así que basta con
unas pocas líneas conocidas para calibrar la imagen.

| Archivo | Contenido |
|---|---|
| [`perfil_hg.py`](./Tarea_3/perfil_hg.py) | Perfil del espectro de mercurio, ajuste de las líneas y calibración |
| [`datos/hg2.jpg`](./Tarea_3/datos/hg2.jpg) | Foto del espectro de mercurio que analiza el script |

### Resultados

![Perfil del espectro de mercurio con las cuatro líneas de calibración](./Tarea_3/figuras/perfil_hg.png)

- **Calibración:** las cuatro líneas del mercurio (404.7, 435.8, 546.1 y 577/579 nm) dan una dispersión de
  0.738 nm/px en una imagen de 1600 px de ancho, con residuos rms de 1.3 nm.
- **Resolución:** las líneas tienen un ancho a media altura de 6 a 10 nm, es decir, $R = \lambda / \Delta\lambda$
  entre 45 y 63. El ancho de la rendija por sí solo daría entre 5.4 y 6.1 nm; el resto se atribuye al
  desenfoque y a las aberraciones de la cámara. Por eso el doblete amarillo, separado en 2.1 nm, aparece
  como una sola línea.
- **La relación no es exactamente lineal:** los residuos siguen el patrón −, +, +, − en vez de repartirse
  al azar. Un término cuadrático los baja a 0.11 nm, pero con cuatro puntos y tres parámetros ese valor no
  mide el error real de la calibración.

**Limitaciones.** El teléfono se sostuvo a mano y en modo automático, de modo que la calibración solo vale
para esta foto y las intensidades relativas no son confiables. No se tomaron imágenes con la fuente
apagada, por lo que el fondo se estima en la misma imagen.
