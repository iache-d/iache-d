"""Continuación en Ra: cada corrida parte del estado final de la anterior, sin ruido.

Solo la primera parte de una perturbación (no hay estado anterior), salvo que se dé --desde. El
Theta final se interpola a la malla del Ra siguiente (cada Ra tiene su malla). Theta es la
perturbación de 1 - z, que no depende de Ra, así que se puede pasar tal cual.

Recorre los Ra en el orden dado; con --bajar, después vuelve por los mismos valores hacia abajo
(rama de bajada), para buscar histéresis. Cada corrida para sola si llega a estado estacionario.

Salidas, con nombre "subida" o "bajada":
    campos/ra<Ra>_<nombre>.xdmf       para ParaView
    resultados/ra<Ra>_<nombre>.npz    serie y costo
    estados/ra<Ra>_<nombre>.npz       Theta final, para retomar con --desde

El estado guarda los valores de Theta y los tamaños de la malla; al retomar se vuelve a crear la
misma malla (gmsh es determinista en serie) y se revisa que el número de nodos coincida.

Uso (en esta carpeta; requiere dolfinx 0.10 o posterior):
    python cadena.py --Ra 50 100 500
    python cadena.py --Ra 900 1200 --desde estados/ra500_subida.npz
"""
import argparse
from pathlib import Path

import numpy as np

import visualizar
from dominio import sugerencia


def tamanos_receta(Ra, h2):
    """Receta B: interior fino h''; en Ra bajo la capa sugerida es más gruesa que h'', se recorta."""
    sug = sugerencia(Ra)
    return {"h": min(sug["h"], h2), "h1": min(sug["h1"], h2), "h2": h2}


def guardar_estado(archivo, Ra, tamanos, Th):
    Path(archivo).parent.mkdir(exist_ok=True)
    np.savez(archivo, Ra=Ra, theta=Th.x.array, **{f"tam_{k}": v for k, v in tamanos.items()})


def cargar_estado(archivo):
    """Rehace la malla del estado guardado y devuelve su Theta como función de dolfinx."""
    from dolfinx import fem

    from dominio import crear_dominio

    d = np.load(archivo)
    tamanos = {k[4:]: float(d[k]) for k in d.files if k.startswith("tam_")}
    msh, _, _ = crear_dominio(float(d["Ra"]), tamanos=tamanos)
    Th = fem.Function(fem.functionspace(msh, ("Lagrange", 1)))
    if Th.x.array.size != d["theta"].size:
        raise RuntimeError(f"{archivo}: la malla rehecha no coincide con la guardada")
    Th.x.array[:] = d["theta"]
    return Th


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--Ra", type=float, nargs="+", default=[],
                   help="Ra de la subida; puede faltar si solo se baja (--Ra-bajada con --desde)")
    p.add_argument("--bajar", action="store_true", help="volver por los mismos Ra hacia abajo")
    p.add_argument("--t-final", type=float, default=300.0)
    p.add_argument("--h2", type=float, default=0.015)
    p.add_argument("--primera", choices=("modo", "ruido"), default="ruido",
                   help="condición inicial de la primera corrida, si no se da --desde")
    p.add_argument("--desde", default=None, help="estado guardado del que parte la primera corrida")
    p.add_argument("--Ra-bajada", type=float, nargs="+", default=[],
                   help="Ra de la rama de bajada, en orden, después de la subida")
    p.add_argument("--sufijo", default="", help="se agrega al nombre de los archivos, ej. _fino")
    p.add_argument("--tol", type=float, default=1e-4,
                   help="cambio relativo de Nu y ||Theta|| en 5 de tiempo bajo el cual se para")
    p.add_argument("--ruido", type=float, default=0.0,
                   help="amplitud del ruido que se suma al estado heredado en cada paso")
    a = p.parse_args()

    tramos = [(R, "_subida") for R in a.Ra]
    if a.bajar:
        tramos += [(R, "_bajada") for R in reversed(a.Ra[:-1])]
    tramos += [(R, "_bajada") for R in a.Ra_bajada]
    tramos = [(R, nombre + a.sufijo) for R, nombre in tramos]

    inicial = cargar_estado(a.desde) if a.desde else a.primera
    for i, (Ra, nombre) in enumerate(tramos):
        tamanos = tamanos_receta(Ra, a.h2)
        # semilla distinta en cada paso: el ruido de un paso no repite el del anterior
        res = visualizar.simular(Ra, t_final=a.t_final, cada_foto=1.0, tamanos=tamanos,
                                 inicial=inicial, nombre=nombre, parar_estacionario=True,
                                 ruido_extra=a.ruido, semilla=i, tol_estacionario=a.tol)
        guardar_estado(f"estados/ra{Ra:g}{nombre}.npz", Ra, tamanos, res["Theta"])
        print(f"   Nu final {res['serie'][-1, 2]:.4f}, estacionario {res['estacionario']} "
              f"en t = {res['serie'][-1, 0]:.1f}", flush=True)
        inicial = res["Theta"]
