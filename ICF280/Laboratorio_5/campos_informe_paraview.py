# -*- coding: utf-8 -*-
"""Campos de theta y log10 Phi* en ParaView, tres estados a Ra = 300.

Dos figuras separadas, una por cantidad, cada una con los tres estados en fila (free-slip con 1
pluma, free-slip con 4 plumas, no-slip) y una barra de color común a la derecha:
    figuras/campos_T_ra300.png      T, para la sección de histéresis y paredes
    figuras/campos_phi_ra300.png    log10 Phi*, para la sección del balance F = Phi
Todos estacionarios, última foto.

Los datos los escribe phi_campo.py en campos/phi/. Se corre con pvbatch, el Python de ParaView,
desde esta carpeta:

    pvbatch campos_informe_paraview.py
"""
import os

from paraview.simple import *

# La carpeta del script (pvbatch define __file__); si no, la carpeta actual.
CARPETA = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()
ESTADOS = [("ra300_subida", "free-slip, 1 par"),
           ("ra300_bajada_rama4", "free-slip, 3 pares"),
           ("brinkman_ra300_da0.001_adherente", "no-slip")]
# (campo, archivo, título de la barra, escala, marcas interiores, formato, centro)
FIGURAS = [("theta", "campos_T_ra300.png", "$T$", (0.0, 1.0), [0.5], "{:.1f}", "POINTS"),
           ("log10_phi", "campos_phi_ra300.png", "$\\log_{10}\\Phi^*$", (-4.0, -1.0), [-3, -2],
            "{:.0f}", "CELLS")]
MAPA = "Inferno"
# 13.5 cm de ancho a 300 ppp; letra en píxeles de la imagen final (9 pt a 300 ppp ~ 37 px)
RESOLUCION = [1600, 330]
FRACCION_CAMPOS = 0.87        # el resto, a la derecha, es para la barra de color
LETRA = {"titulo": 34, "marcas": 30}


def ruta(*partes):
    return os.path.join(CARPETA, *partes)


def fondo_blanco(vista):
    vista.UseColorPaletteForBackground = 0
    vista.BackgroundColorMode = "Single Color"
    vista.Background = [1.0, 1.0, 1.0]
    vista.OrientationAxesVisibility = 0


_DisableFirstRenderCameraReset()
lectores = {n: Xdmf3ReaderS(registrationName=n, FileName=[ruta("campos", "phi", n + ".xdmf")])
            for n, _ in ESTADOS}
os.makedirs(ruta("figuras"), exist_ok=True)

for campo, archivo, titulo, (a, b), marcas, formato, centro in FIGURAS:
    # árbol binario del layout (hijos de i: 2i+1, 2i+2): 1 = campos, 2 = barra; 1 -> 3 | 4 -> 9 | 10
    layout = CreateLayout(campo)
    layout.SplitHorizontal(0, FRACCION_CAMPOS)
    layout.SplitHorizontal(1, 1.0 / 3.0)
    layout.SplitHorizontal(4, 0.5)
    layout.SetSize(*RESOLUCION)

    lut = GetColorTransferFunction(campo)
    lut.ApplyPreset(MAPA, True)
    lut.AutomaticRescaleRangeMode = "Never"

    for celda, (nombre, etiqueta) in zip((3, 9, 10), ESTADOS):
        vista = CreateView("RenderView")
        layout.AssignView(celda, vista)
        fondo_blanco(vista)
        d = Show(lectores[nombre], vista)
        ColorBy(d, (centro, campo))
        d.LookupTable = lut
        d.Ambient, d.Diffuse = 1.0, 0.0
        d.SetScalarBarVisibility(vista, False)
        t = Show(Text(Text=etiqueta), vista)
        t.Color = [0.0, 0.0, 0.0]
        t.FontSize = LETRA["titulo"]
        t.WindowLocation = "Upper Center"
        # cámara paralela sobre el dominio 2 x 1, con lugar arriba para el título
        vista.CameraParallelProjection = 1
        vista.CameraPosition = [1.0, 0.56, 5.0]
        vista.CameraFocalPoint = [1.0, 0.56, 0.0]
        vista.CameraViewUp = [0.0, 1.0, 0.0]
        vista.CameraParallelScale = 0.72

    # la barra vive en su propia vista: el campo se muestra transparente y solo queda la barra
    vista = CreateView("RenderView")
    layout.AssignView(2, vista)
    fondo_blanco(vista)
    d = Show(lectores[ESTADOS[0][0]], vista)
    ColorBy(d, (centro, campo))
    d.LookupTable = lut
    d.Opacity = 0.0
    d.SetScalarBarVisibility(vista, True)
    barra = GetScalarBar(lut, vista)
    barra.Title, barra.ComponentTitle = titulo, ""
    barra.TitleColor = barra.LabelColor = [0.0, 0.0, 0.0]
    barra.TitleFontSize, barra.LabelFontSize = LETRA["titulo"], LETRA["marcas"]
    barra.WindowLocation = "Any Location"
    barra.Position = [0.12, 0.08]
    barra.ScalarBarLength = 0.68
    barra.ScalarBarThickness = 14
    barra.AddRangeLabels = 1
    barra.RangeLabelFormat = formato
    barra.UseCustomLabels = 1
    barra.CustomLabels = marcas
    barra.AutomaticLabelFormat = 0
    barra.LabelFormat = formato

    # Show reescala el mapa al rango de los datos: la escala se fija al final
    lut.RescaleTransferFunction(a, b)
    GetOpacityTransferFunction(campo).RescaleTransferFunction(a, b)
    SaveScreenshot(ruta("figuras", archivo), layout, SaveAllViews=1, ImageResolution=RESOLUCION,
                   FontScaling="Do not scale fonts", SeparatorWidth=0,
                   SeparatorColor=[1.0, 1.0, 1.0])
    print("listo: figuras/" + archivo)

SaveState(ruta("campos", "phi", "campos_ra300.pvsm"))
