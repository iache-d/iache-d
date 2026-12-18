# -*- coding: utf-8 -*-
"""PI 2, seccion 4 del Problema 2: los campos de temperatura con ParaView.

Muestra T para k_I/k0 = 1 y 100 lado a lado, en el mismo instante y con la misma escala de color.
Guarda una imagen por instante en figuras/:

- campos_06h, _12h, _18h y _24h: las cuatro fases del ultimo dia (maximo de la superficie, paso por
  T_R bajando, minimo y paso por T_R subiendo), con una escala comun de 0 a 20 C, el rango completo
  de la superficie, para que ningun color se sature y las cuatro se puedan comparar.
- campos_10h: el respaldo, a las 10.2 h, cuando la inclusion mas calienta S1, con escala 9.5 a 15.5 C.

Guarda ademas un estado de ParaView (campos/campos.pvsm) para abrir la escena en la interfaz.

Se corre con pvbatch, que viene con ParaView y dibuja sin abrir ventanas:

    pvbatch campos_paraview.py

o desde ParaView, en View > Python Shell > Run Script. Los datos los escribe el notebook del
Problema 2 (seccion 4) en campos/. Probado con ParaView 6.2.0.
"""
import math
import os

from paraview.simple import *

# La carpeta del script (pvbatch define __file__); si no, la carpeta actual.
CARPETA = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()
FASES = [   # (hora del ultimo dia, escala de color en C, archivo)
    (6.0, (0.0, 20.0), "campos_06h.png"),
    (12.0, (0.0, 20.0), "campos_12h.png"),
    (18.0, (0.0, 20.0), "campos_18h.png"),
    (24.0, (0.0, 20.0), "campos_24h.png"),
    (61 * 600 / 3600.0, (9.5, 15.5), "campos_10h.png"),
]
MAPA = "Inferno"                   # el mismo mapa de las figuras de matplotlib
PROFUNDIDAD = 0.8                  # m, hasta donde se muestra el dominio
INCLUSION = (0.4, 0.6, 0.1, 0.3)   # m, x0, x1, z0, z1
SONDAS = {"S1": (0.5, 0.4), "S2": (0.1, 0.4)}
RESOLUCION = [2400, 1000]          # pixeles de la imagen final, dos vistas de 1200 x 1000
DELANTE = -0.05                    # z de lo que se dibuja sobre el campo (la camara mira desde z < 0)
LETRA = {"titulo": 60, "ejes": 52, "marcas": 44}   # en pixeles de la imagen final


def ruta(*partes):
    return os.path.join(CARPETA, *partes)


def blanco(display, opacidad=1.0):
    display.AmbientColor = [1.0, 1.0, 1.0]
    display.DiffuseColor = [1.0, 1.0, 1.0]
    display.Opacity = opacidad


def texto(vista, contenido, **posicion):
    """Un texto en la vista, en negro y con la letra de los ejes."""
    d = Show(Text(Text=contenido), vista)
    d.Color = [0.0, 0.0, 0.0]
    d.FontSize = LETRA["ejes"]
    for nombre, valor in posicion.items():
        setattr(d, nombre, valor)
    return d


# Sin esto, ParaView reubica la camara la primera vez que dibuja y se pierde la que fijamos abajo.
_DisableFirstRenderCameraReset()

# ---- dos vistas lado a lado, del tamano de la imagen final para que la letra no se reescale
layout = CreateLayout("campos")
vistas = [CreateView("RenderView"), CreateView("RenderView")]
layout.SplitHorizontal(0, 0.5)
layout.AssignView(1, vistas[0])
layout.AssignView(2, vistas[1])
layout.SetSize(*RESOLUCION)

lut = GetColorTransferFunction("T")
lut.ApplyPreset(MAPA, True)
titulos = {}

for vista, r in zip(vistas, (1, 100)):
    SetActiveView(vista)
    vista.UseColorPaletteForBackground = 0     # si no, el fondo sale de la paleta (gris)
    vista.BackgroundColorMode = "Single Color"
    vista.Background = [1.0, 1.0, 1.0]
    vista.OrientationAxesVisibility = 0

    # El campo, recortado a los primeros PROFUNDIDAD metros.
    lector = Xdmf3ReaderT(registrationName=f"T_k{r}", FileName=[ruta("campos", f"T_k{r}.xdmf")])
    recorte = Clip(registrationName=f"hasta_{PROFUNDIDAD}m_k{r}", Input=lector)
    recorte.ClipType = "Plane"
    recorte.ClipType.Origin = [0.0, PROFUNDIDAD, 0.0]
    recorte.ClipType.Normal = [0.0, 1.0, 0.0]
    recorte.Invert = 1
    campo = Show(recorte, vista)
    ColorBy(campo, ("POINTS", "T"))
    campo.Ambient, campo.Diffuse = 1.0, 0.0        # colores del mapa, sin sombreado
    campo.SetScalarBarVisibility(vista, r == 100)

    # Ejes en metros: x abajo en las dos vistas y z solo en la de la izquierda, porque es el mismo.
    # Los nombres de los ejes van como textos aparte, porque los de la grilla se montan en los numeros.
    ejes = campo.DataAxesGrid
    ejes.GridAxesVisibility = 1
    ejes.XTitle = ejes.YTitle = " "
    ejes.AxesToLabel = 17 if r == 1 else 16       # 1: borde x minimo (z); 16: borde z maximo (x)
    texto(vista, "$x$ [m]", WindowLocation="Lower Center")
    if r == 1:
        texto(vista, "$z$ [m]", WindowLocation="Any Location", Position=[0.10, 0.86])
    ejes.XAxisUseCustomLabels = ejes.YAxisUseCustomLabels = 1
    ejes.XAxisLabels = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
    ejes.YAxisLabels = [0.0, 0.2, 0.4, 0.6, 0.8]
    for eje in ("X", "Y"):
        setattr(ejes, f"{eje}AxisNotation", "Fixed")
        setattr(ejes, f"{eje}AxisPrecision", 1)
        setattr(ejes, f"{eje}TitleColor", [0.0, 0.0, 0.0])
        setattr(ejes, f"{eje}LabelColor", [0.0, 0.0, 0.0])
        setattr(ejes, f"{eje}TitleFontSize", LETRA["ejes"])
        setattr(ejes, f"{eje}LabelFontSize", LETRA["marcas"])
    ejes.GridColor = [0.0, 0.0, 0.0]

    # Contorno de la inclusion (tenue en el caso homogeneo, donde no hay inclusion) y sondas.
    x0, x1, z0, z1 = INCLUSION
    borde = PolyLineSource(registrationName=f"inclusion_k{r}",
                           Points=[x0, z0, DELANTE, x1, z0, DELANTE, x1, z1, DELANTE, x0, z1, DELANTE],
                           Closed=1)
    d = Show(borde, vista)
    blanco(d, 1.0 if r == 100 else 0.45)
    d.LineWidth = 5.0
    for nombre, (x, z) in SONDAS.items():
        punto = PointSource(registrationName=f"{nombre}_k{r}", Center=[x, z, DELANTE],
                            NumberOfPoints=1, Radius=0.0)
        d = Show(punto, vista)
        blanco(d)
        d.RenderPointsAsSpheres = 1
        d.PointSize = 22.0
        etiqueta = Transform(registrationName=f"etiqueta_{nombre}_k{r}",
                             Input=a3DText(registrationName=f"texto_{nombre}_k{r}", Text=nombre))
        etiqueta.Transform.Scale = [0.05, -0.05, 1.0]      # -y: el texto queda derecho con z hacia abajo
        etiqueta.Transform.Translate = [x + 0.025, z - 0.02, DELANTE]
        d = Show(etiqueta, vista)
        blanco(d)

    # Titulo de cada vista; la hora se escribe en cada fase.
    titulos[r] = Text(registrationName=f"titulo_k{r}")
    d = Show(titulos[r], vista)
    d.Color = [0.0, 0.0, 0.0]
    d.FontSize = LETRA["titulo"]
    d.WindowLocation = "Upper Center"

    # Camara paralela, con la profundidad hacia abajo y x hacia la derecha. La vista de la izquierda
    # deja lugar para el eje z, y la de la derecha para la barra de color.
    centro_x = 0.42 if r == 1 else 0.62
    vista.CameraParallelProjection = 1
    vista.CameraPosition = [centro_x, PROFUNDIDAD / 2, -5.0]
    vista.CameraFocalPoint = [centro_x, PROFUNDIDAD / 2, 0.0]
    vista.CameraViewUp = [0.0, -1.0, 0.0]
    vista.CameraParallelScale = 0.6

# ---- la barra de color, una sola para las dos vistas (comparten el mapa de T)
lut.AutomaticRescaleRangeMode = "Never"           # la escala no cambia sola con el tiempo
barra = GetScalarBar(lut, vistas[1])
barra.Title, barra.ComponentTitle = "$T$ [°C]", ""
barra.TitleColor = barra.LabelColor = [0.0, 0.0, 0.0]
barra.TitleFontSize, barra.LabelFontSize = LETRA["ejes"], LETRA["marcas"]
barra.WindowLocation = "Any Location"
barra.Position = [0.80, 0.14]
barra.ScalarBarLength = 0.72
barra.ScalarBarThickness = 36
barra.AddRangeLabels = 0
barra.UseCustomLabels = 1
barra.AutomaticLabelFormat = 0
barra.LabelFormat = "{:.0f}"

# ---- una imagen por fase
escena = GetAnimationScene()
escena.UpdateAnimationUsingDataTimeSteps()
os.makedirs(ruta("figuras"), exist_ok=True)
for i, (hora, (t_min, t_max), archivo) in enumerate(FASES):
    lut.RescaleTransferFunction(t_min, t_max)
    GetOpacityTransferFunction("T").RescaleTransferFunction(t_min, t_max)
    paso = 5.0 if t_max - t_min > 10.0 else 1.0      # marcas cada 5 C en la escala ancha, cada 1 C en la otra
    primera = paso * math.ceil(t_min / paso)
    barra.CustomLabels = [primera + k * paso for k in range(int((t_max - primera) / paso) + 1)]
    for r in titulos:
        titulos[r].Text = f"$k_I/k_0 = {r}$, {round(hora, 1):g} h"
    escena.AnimationTime = hora
    for vista in vistas:
        vista.ViewTime = hora
        Render(vista)
    SaveScreenshot(ruta("figuras", archivo), layout, SaveAllViews=1, ImageResolution=RESOLUCION,
                   FontScaling="Do not scale fonts", SeparatorWidth=0, SeparatorColor=[1.0, 1.0, 1.0])
    if i == 0:
        SaveState(ruta("campos", "campos.pvsm"))    # el estado queda en la primera fase
    print("listo:", archivo)
