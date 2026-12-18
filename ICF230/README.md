# ICF230 — Procesos de Transferencia de Materia y Energía

Proyectos integrados del curso **ICF230 (Procesos de Transferencia de Materia y Energía)**. Cada
proyecto incluye el código, los datos necesarios para regenerar las figuras y una descripción del
problema y de los resultados.

**Dependencias:** `numpy`, `matplotlib` y `h5py` (ver `requirements.txt` en la raíz del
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
