"""Densidad local de disipación, Phi* = (1/Ra) grad theta . grad theta, para ParaView.

Toma la última foto de cada .h5 dado y escribe campos/phi/<nombre>.xdmf (+ .h5) con:
    theta        T = 1 - z + Theta en los nodos (como en los campos originales)
    log10_phi    log10 Phi* por triángulo (Theta es P1, su gradiente es constante en cada celda)
    velocidad    la velocidad guardada (por celda o por nodo, según la corrida)

theta en el enunciado es la perturbación T - (1 - z); Phi* se calcula con ella, así su integral es
Phi_scalar (balance.py). Se usa log10 porque Phi* varía en varios órdenes entre las capas límite y
el interior de las celdas.

Uso (en esta carpeta):
    python phi_campo.py campos/cadena_sin_ruido/ra300_subida.h5 ...
"""
import re
import sys
from pathlib import Path

import h5py
import numpy as np

from balance import geometria

XDMF = """<?xml version="1.0"?>
<!DOCTYPE Xdmf SYSTEM "Xdmf.dtd" []>
<Xdmf Version="3.0">
  <Domain>
    <Grid Name="{nombre}" GridType="Uniform">
      <Time Value="{t}" />
      <Topology TopologyType="Triangle" NumberOfElements="{nc}" NodesPerElement="3">
        <DataItem Dimensions="{nc} 3" NumberType="Int" Format="HDF">{h5}:/topologia</DataItem>
      </Topology>
      <Geometry GeometryType="XY">
        <DataItem Dimensions="{nn} 2" Format="HDF">{h5}:/geometria</DataItem>
      </Geometry>
      <Attribute Name="theta" AttributeType="Scalar" Center="Node">
        <DataItem Dimensions="{nn}" Format="HDF">{h5}:/theta</DataItem>
      </Attribute>
      <Attribute Name="log10_phi" AttributeType="Scalar" Center="Cell">
        <DataItem Dimensions="{nc}" Format="HDF">{h5}:/log10_phi</DataItem>
      </Attribute>
      <Attribute Name="velocidad" AttributeType="Vector" Center="{centro_v}">
        <DataItem Dimensions="{nv} 3" Format="HDF">{h5}:/velocidad</DataItem>
      </Attribute>
    </Grid>
  </Domain>
</Xdmf>
"""


def escribir(archivo):
    Ra = float(re.search(r"ra(\d+)", Path(archivo).name).group(1))
    with h5py.File(archivo, "r") as f:
        malla = f["Mesh"][next(iter(f["Mesh"]))]
        xy, tri = malla["geometry"][:, :2], malla["topology"][:]
        clave = max(f["Function/theta"], key=lambda k: float(k.replace("_", ".")))
        T = f["Function/theta"][clave][:].ravel()
        vel = f["Function/velocidad"][clave][:]
    t = float(clave.replace("_", "."))
    _, B = geometria(xy, tri)
    grad = np.einsum("ni,nij->nj", (T - (1.0 - xy[:, 1]))[tri], B)
    phi = np.sum(grad**2, 1) / Ra
    log_phi = np.log10(np.maximum(phi, 1e-12))

    # sin with_suffix: nombres como da0.001 tienen un punto que no es extensión
    nombre = Path(archivo).stem
    carpeta = Path("campos/phi")
    carpeta.mkdir(parents=True, exist_ok=True)
    with h5py.File(carpeta / f"{nombre}.h5", "w") as g:
        g["geometria"], g["topologia"] = xy, tri.astype(np.int64)
        g["theta"], g["log10_phi"], g["velocidad"] = T, log_phi, vel
    (carpeta / f"{nombre}.xdmf").write_text(XDMF.format(
        nombre=nombre, t=t, nc=len(tri), nn=len(xy), nv=len(vel), h5=nombre + ".h5",
        centro_v="Node" if len(vel) == len(xy) else "Cell"), encoding="utf-8")
    print(f"{carpeta / nombre}.xdmf: t = {t:.1f}, log10 Phi* de {log_phi.min():.1f} a "
          f"{log_phi.max():.1f}")


if __name__ == "__main__":
    for archivo in sys.argv[1:]:
        escribir(archivo)
