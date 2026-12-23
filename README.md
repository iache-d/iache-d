# Ignacio Díaz

**Estudiante de Ingeniería Civil Física — Universidad Técnica Federico Santa María**

Trabajo en **simulación computacional aplicada a problemas de física**. Actualmente mi
foco está en **propulsión por plasma**: mi investigación actual modela la **erosión iónica**
en propulsores **AF-MPD** (magnetoplasmadinámicos con campo aplicado) y evalúa el uso de
**bobinas superconductoras de alta temperatura (HTS)** como blindaje magnético para
extender la vida útil del motor.

> 🇬🇧 *English version at the bottom.*

---

## 🔬 Investigación actual

**Erosión iónica y blindaje magnético en propulsores AF-MPD**

Los propulsores magnetoplasmadinámicos son candidatos serios para propulsión eléctrica de
alta potencia en misiones espaciales, pero su vida útil está limitada por el desgaste que el
plasma produce sobre los electrodos. Mi trabajo apunta a:

- Predecir el desgaste iónico sobre los electrodos mediante simulación.
- Evaluar bobinas HTS como blindaje magnético para desviar el flujo iónico.
- Estimar el impacto de ese blindaje en la duración de vida del propulsor.

🪧 Presentado como póster en el **XXV Simposio Chileno de Física (SOCHIFI 2026)**, Santiago,
noviembre de 2026 · [ver póster](https://github.com/iache-d/AF-MPD/tree/main/Poster)

📂 Repositorio: [**AF-MPD**](https://github.com/iache-d/AF-MPD) *(en desarrollo activo)*

---

## 🧭 Intereses

**Foco actual:** propulsión por plasma · física de plasmas · métodos numéricos

**Intereses más amplios:** sistemas caóticos · gravitación · resistencia de materiales ·
modelación física en general

Me interesa desarrollarme como físico computacional de forma transversal, más que
especializarme prematuramente en un solo dominio.

---

## 🛠️ Herramientas

| Nivel | Herramientas |
|---|---|
| **Uso en investigación** | `Python` — simulación numérica, análisis de datos, visualización científica, propagación de errores |
| **Cálculo y análisis** | `MATLAB` · `Mathematica` — integración numérica, manipulación simbólica, gráficos |
| **Documentación técnica** | `LaTeX` — informes, apuntes y presentaciones matemáticas |
| **Nociones** | `C++` · `Java` · `Scheme` — estructuras de datos y programación estructurada |
| **Básico** | `HTML` · `CSS` · `JavaScript` — desarrollo web puntual |

---

## 📁 Proyectos

| Proyecto | Descripción | Estado |
|---|---|---|
| [**AF-MPD**](https://github.com/iache-d/AF-MPD) | Modelo de erosión iónica y blindaje magnético con bobinas HTS en propulsores magnetoplasmadinámicos. Investigación en curso. | 🔬 En desarrollo |
| [**guia-graficos**](https://github.com/iache-d/guia-graficos) | Guía de buenas prácticas para gráficos de calidad de publicación con matplotlib: tamaño final, tipografía, mapas de color perceptualmente uniformes y reproducibilidad. Licencia CC BY 4.0. | 📘 Publicada |
| [**cecfa-web**](https://github.com/iache-d/cecfa-web) | Sitio web para el CECFA, asociación estudiantil de la que formo parte. | 🌐 Activo |
| [**malla-interactiva-icf**](https://github.com/iache-d/malla-interactiva-icf) | Malla curricular interactiva de Ingeniería Civil Física. Descontinuada: otro estudiante desarrolló una herramienta más completa, que cubre todas las carreras y agrega más funciones. | 📦 Archivado |

---

## 📚 Códigos de curso

Mantengo un archivo abierto de los códigos que desarrollé durante la carrera, documentados
con su contexto físico y sus ecuaciones. Los publico porque a varios compañeros les han
servido como referencia.

<details>
<summary><b>Ver ramos disponibles</b></summary>

<br>

| Código | Asignatura | Contenido publicado |
|---|---|---|
| [**FIS200**](./FIS200) | Física Experimental | Análisis de datos de las siete experiencias de laboratorio: constante elástica, dinámica con roce, coeficiente de difusión, viscosidad por ley de Stokes, equivalente eléctrico del calor, oscilaciones amortiguadas y secciones de Poincaré. Con propagación de errores. |
| [**FIS205**](./FIS205) | Física Computacional | Modelo de Ising cuántico y escalamiento del espacio de Hilbert, DFT frente a FFT, dinámica molecular de un gas ideal, problemas inversos resueltos con aprendizaje automático, y transporte de protones en agua (Bethe–Bloch y pico de Bragg). |
| [**FIS223**](./FIS223) | Óptica Moderna y Espectroscopía | Reflectancia de un espejo multicapa Mo/Si para EUV (13.5 nm) mediante matrices de transferencia, con datos ópticos del CXRO y estudio de saturación con el número de bicapas. |
| [**FIS230**](./FIS230) | Termodinámica y Mecánica Estadística | Modelado estadístico de intervalos entre microsismos (Gamma vs exponencial), ajuste granulométrico de Weibull, energía media de un sistema de tres niveles con temperaturas negativas, y espectro de tiempo de vuelo de xenón. |
| [**ICF130**](./ICF130) | Fundamentos de la Termodinámica | Proyecto de simulación de conducción de calor transitoria en 2D (solución analítica frente a diferencias finitas explícitas, con estudio de convergencia). Además: ciclos termodinámicos con gas de Van der Waals, análisis de experiencias de laboratorio y tareas numéricas. |
| [**ICF140**](./ICF140) | Mecánica de Fluidos | Proyecto en tres fases sobre la inestabilidad de Rayleigh–Taylor en medios porosos, aplicada a la disolución de CO₂ en acuíferos: adimensionalización, formulación corriente–vorticidad, método híbrido espectral con diferencias compactas de alto orden, y ley de escalamiento del tiempo crítico validada contra la literatura. |
| [**ICF210**](./ICF210) | Instrumentación en Astroingeniería | Caracterización de una cámara CCD (corriente oscura en función de la temperatura), planificación de una noche de observación, y calibración y fotometría de apertura del cúmulo M6. Además, construcción y calibración en longitud de onda de un espectrógrafo de rendija con red de difracción. |
| [**ICF230**](./ICF230) | Procesos de Transferencia de Materia y Energía | Dos proyectos integrados: la mezcla de un contaminante en la estela de un cilindro (Basilisk), con el escalamiento de la tasa de mezcla con el número de Péclet a partir de balances globales; y la respuesta térmica de un intercambiador geotérmico de pozo, resuelta por análisis espectral (transformada de Laplace y FFT) y verificada con Crank-Nicolson. |
| [**ICF280**](./ICF280) | Taller de Modelamiento y Simulación de Sistemas Complejos | Laboratorios y proyectos de simulación: oscilador de Van der Pol rígido y no rígido, métodos para problemas de valor inicial, ecuación del calor con diferencias finitas y elementos finitos (FEniCSx), calle de von Kármán tras un perfil NACA 0012, convección de Rayleigh–Bénard–Darcy, onda térmica diaria bajo una inclusión conductora y convección bajo el hielo de un lago. |
| [**INF230**](./INF230) | Programación Avanzada para las Ciencias | Cuatro tareas en tres lenguajes: gestión de archivos binarios y de texto en C++, polinomios implementados con lista enlazada y con árbol binario de búsqueda, jerarquía de figuras geométricas con herencia e interfaces en Java, y programación funcional en Scheme. |

</details>

---

## 📬 Contacto

**Correo:** [idiazi@usm.cl](mailto:idiazi@usm.cl)

Si te interesa colaborar, comentar algún proyecto o usar parte del código para un curso,
escríbeme.

---
---

<details>
<summary><h2>🇬🇧 English version</h2></summary>

<br>

# Ignacio Díaz

**Engineering Physics student — Universidad Técnica Federico Santa María (Chile)**

I work on **computational simulation applied to physics problems**. My current focus is
**plasma propulsion**: my current research models **ion erosion** in **AF-MPD** (applied-field
magnetoplasmadynamic) thrusters and evaluates **high-temperature superconducting (HTS)
coils** as magnetic shielding to extend engine lifetime.

### 🔬 Current research

**Ion erosion and magnetic shielding in AF-MPD thrusters**

Magnetoplasmadynamic thrusters are strong candidates for high-power electric propulsion in
space missions, but their operational lifetime is limited by plasma-induced electrode wear.
My work aims to:

- Predict ion-induced electrode erosion through simulation.
- Evaluate HTS coils as magnetic shielding to deflect ion flux.
- Estimate the resulting impact on thruster lifetime.

🪧 Presented as a poster at the **XXV Simposio Chileno de Física (SOCHIFI 2026)**, Santiago,
November 2026 · [see poster](https://github.com/iache-d/AF-MPD/tree/main/Poster)

📂 Repository: [**AF-MPD**](https://github.com/iache-d/AF-MPD) *(active development)*

### 🧭 Interests

**Current focus:** plasma propulsion · plasma physics · numerical methods

**Broader interests:** chaotic systems · gravitation · strength of materials · physical
modelling in general

I aim to develop as a computational physicist across domains, rather than specialising
prematurely in a single one.

### 🛠️ Tools

| Level | Tools |
|---|---|
| **Research use** | `Python` — numerical simulation, data analysis, scientific visualisation, error propagation |
| **Computation & analysis** | `MATLAB` · `Mathematica` — numerical integration, symbolic manipulation, plotting |
| **Technical writing** | `LaTeX` — reports, lecture notes, mathematical presentations |
| **Working knowledge** | `C++` · `Java` · `Scheme` — data structures and structured programming |
| **Basic** | `HTML` · `CSS` · `JavaScript` — occasional web development |

### 📁 Projects

| Project | Description | Status |
|---|---|---|
| [**AF-MPD**](https://github.com/iache-d/AF-MPD) | Ion erosion model and HTS-coil magnetic shielding for magnetoplasmadynamic thrusters. Ongoing research. | 🔬 In progress |
| [**guia-graficos**](https://github.com/iache-d/guia-graficos) | Guidelines for publication-quality figures with matplotlib (in Spanish): final size, typography, perceptually uniform colour maps and reproducibility. CC BY 4.0. | 📘 Published |
| [**cecfa-web**](https://github.com/iache-d/cecfa-web) | Website for CECFA, a student association I am part of. | 🌐 Active |
| [**malla-interactiva-icf**](https://github.com/iache-d/malla-interactiva-icf) | Interactive curriculum map for Engineering Physics. Discontinued: another student built a more complete tool covering every degree programme, with additional features. | 📦 Archived |

### 📚 Coursework

I keep an open archive of the code I wrote throughout my degree, documented with its
physical context and equations. Links are in the collapsible section above.

| Code | Course | Published content |
|---|---|---|
| [**FIS200**](./FIS200) | Experimental Physics | Data analysis for seven laboratory sessions: spring constant, motion with friction, diffusion coefficient, viscosity via Stokes' law, electrical equivalent of heat, damped oscillations and Poincaré sections. With error propagation. |
| [**FIS205**](./FIS205) | Computational Physics | Quantum Ising model and Hilbert-space scaling, DFT vs FFT, molecular dynamics of an ideal gas, inverse problems solved with machine learning, and proton transport in water (Bethe–Bloch and the Bragg peak). |
| [**FIS223**](./FIS223) | Modern Optics and Spectroscopy | Reflectance of a Mo/Si multilayer EUV mirror (13.5 nm) via the transfer-matrix method, using CXRO optical data, with a saturation study versus the number of bilayers. |
| [**FIS230**](./FIS230) | Thermodynamics and Statistical Mechanics | Statistical modelling of microseismic waiting times (Gamma vs exponential), Weibull grain-size fitting, mean energy of a three-level system with negative temperatures, and a xenon time-of-flight spectrum. |
| [**ICF130**](./ICF130) | Fundamentals of Thermodynamics | Simulation project on 2D transient heat conduction (analytical solution vs explicit finite differences, with a convergence study). Also: thermodynamic cycles with a Van der Waals gas, laboratory data analysis and numerical assignments. |
| [**ICF140**](./ICF140) | Fluid Mechanics | Three-phase project on the Rayleigh–Taylor instability in porous media, applied to CO₂ dissolution in saline aquifers: non-dimensionalisation, streamfunction–vorticity formulation, hybrid spectral method with high-order compact finite differences, and a critical-time scaling law validated against the literature. |
| [**ICF210**](./ICF210) | Astronomical Instrumentation | Characterisation of a CCD camera (dark current versus temperature), planning of an observing night, and calibration and aperture photometry of the M6 cluster. Also, construction and wavelength calibration of a slit spectrograph with a diffraction grating. |
| [**ICF230**](./ICF230) | Mass and Energy Transfer Processes | Two integrated projects: mixing of a contaminant in the wake of a cylinder (Basilisk), with the scaling of the mixing rate with the Péclet number derived from global balances; and the thermal response of a borehole heat exchanger, solved by spectral analysis (Laplace transform and FFT) and verified against Crank–Nicolson. |
| [**ICF280**](./ICF280) | Workshop on Modelling and Simulation of Complex Systems | Simulation labs and projects: stiff and non-stiff Van der Pol oscillator, initial-value problem methods, the heat equation with finite differences and finite elements (FEniCSx), a von Kármán vortex street behind a NACA 0012 airfoil, Rayleigh–Bénard–Darcy convection, the daily thermal wave beneath a conducting inclusion, and convection under lake ice. |
| [**INF230**](./INF230) | Advanced Programming for the Sciences | Four assignments across three languages: binary and text file handling in C++, polynomials implemented with both a linked list and a binary search tree, a geometric-shape hierarchy with inheritance and interfaces in Java, and functional programming in Scheme. |

### 📬 Contact

**Email:** [idiazi@usm.cl](mailto:idiazi@usm.cl)

Feel free to reach out about collaboration, questions on any project, or reusing code for
a course.

</details>
