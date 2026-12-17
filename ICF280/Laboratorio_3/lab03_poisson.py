"""Lab 03, parte 1: ecuacion de Poisson con solucion exacta conocida.

    -lap(u) = f = -6   en  Omega = [0,1] x [0,1]
          u = u_D      en  todo el borde,    u_D = 1 + x^2 + 2y^2

La solucion exacta es u = 1 + x^2 + 2y^2. Con elementos P1 sobre una malla
uniforme se comprueban dos afirmaciones distintas:

  - el error L2 baja como O(h^2), porque la solucion discreta es lineal por
    pedazos y la exacta es cuadratica;
  - en los vertices la solucion discreta coincide con la exacta hasta el
    redondeo, para cualquier malla.

El codigo parte del demo de Poisson de FEniCSx; cada diferencia con el demo
esta marcada como CAMBIO.

Uso: python lab03_poisson.py   (requiere dolfinx 0.10 o posterior y pyvista)
"""

from pathlib import Path

from mpi4py import MPI

import numpy as np

import ufl
from dolfinx import default_scalar_type, fem, io, mesh, plot
from dolfinx.fem.petsc import LinearProblem

OUT = Path("figuras")


def u_exacta(x):
    """u(x,y) = 1 + x^2 + 2y^2, la solucion exacta del enunciado."""
    return 1.0 + x[0] ** 2 + 2.0 * x[1] ** 2


def resolver(N):
    """Resuelve en una malla de N x N con elementos P1. Devuelve los dos errores."""

    # --- CAMBIO 1: el dominio es el cuadrado unitario.
    # El demo usa create_rectangle sobre [0,2]x[0,1]; aca es el mismo llamado
    # con las esquinas del cuadrado unitario, para que el dominio quede escrito.
    # diagonal=right da la triangulacion uniforme, con todas las diagonales en
    # la misma direccion; de eso depende que los vertices salgan exactos.
    msh = mesh.create_rectangle(
        comm=MPI.COMM_WORLD,
        points=((0.0, 0.0), (1.0, 1.0)),
        n=(N, N),
        cell_type=mesh.CellType.triangle,
        diagonal=mesh.DiagonalType.right,
    )
    V = fem.functionspace(msh, ("Lagrange", 1))

    # --- CAMBIO 2: Dirichlet en TODO el borde, no en dos lados.
    # El demo filtra con un marker sobre x=0 y x=2 porque tiene Neumann arriba
    # y abajo. Aca no hay Neumann, asi que se toman todas las facetas externas.
    tdim = msh.topology.dim
    fdim = tdim - 1
    msh.topology.create_connectivity(fdim, tdim)
    facetas = mesh.exterior_facet_indices(msh.topology)
    dofs = fem.locate_dofs_topological(V, fdim, facetas)

    # --- CAMBIO 3: el valor del borde depende de la posicion.
    # El demo pone ScalarType(0), una constante, y por eso ahi se le debe pasar
    # V=. Aca el valor es una funcion, asi que se interpola en V y NO se pasa V.
    uD = fem.Function(V)
    uD.interpolate(u_exacta)
    bc = fem.dirichletbc(uD, dofs)

    # --- CAMBIO 4: f es constante y desaparece el termino de superficie.
    # El demo tiene L = inner(f,v)*dx + inner(g,v)*ds. El ds venia de la
    # condicion de Neumann; sin Neumann ese termino no existe.
    u = ufl.TrialFunction(V)
    v = ufl.TestFunction(V)
    f = fem.Constant(msh, default_scalar_type(-6.0))
    a = ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
    L = ufl.inner(f, v) * ufl.dx

    problema = LinearProblem(
        a,
        L,
        bcs=[bc],
        petsc_options_prefix="lab03_",
        petsc_options={
            "ksp_type": "preonly",
            "pc_type": "lu",
            "ksp_error_if_not_converged": True,
        },
    )
    uh = problema.solve()
    assert isinstance(uh, fem.Function)

    # --- error L2 sobre todo el dominio.
    # La exacta se interpola en P2, donde se representa sin error porque es
    # cuadratica. Si se interpolara en P1 se estaria midiendo otra cosa.
    V2 = fem.functionspace(msh, ("Lagrange", 2))
    uex = fem.Function(V2)
    uex.interpolate(u_exacta)
    forma = fem.form(ufl.inner(uh - uex, uh - uex) * ufl.dx)
    err_L2 = np.sqrt(msh.comm.allreduce(fem.assemble_scalar(forma), op=MPI.SUM))

    # --- error en los vertices.
    # uD ya tiene los valores nodales exactos, y uh los calculados. Los dos son
    # P1, asi que sus arreglos de dofs son valores en los vertices.
    err_vert = msh.comm.allreduce(np.max(np.abs(uD.x.array - uh.x.array)), op=MPI.MAX)

    return msh, V, uh, err_L2, err_vert


# ====================================================================
# Estudio de refinamiento: es lo que separa las dos afirmaciones
# ====================================================================
MALLAS = (4, 8, 16, 32, 64, 128)

print("Lab 03: Poisson en el cuadrado unitario con solucion exacta cuadratica.")
print()
print(f"{'N':>5s} {'h = 1/N':>9s} {'error L2':>12s} {'razon':>7s}"
      f" {'max err vertices':>18s} {'razon':>7s}")
print("-" * 66)

errores_L2, errores_vert = [], []
for N in MALLAS:
    _, _, _, eL2, ev = resolver(N)
    errores_L2.append(eL2)
    errores_vert.append(ev)
    r_L2 = f"{errores_L2[-2]/eL2:.2f}" if len(errores_L2) > 1 else "--"
    r_ev = f"{ev/errores_vert[-2]:.2f}" if len(errores_vert) > 1 else "--"
    print(f"{N:5d} {1/N:9.5f} {eL2:12.4e} {r_L2:>7s} {ev:18.4e} {r_ev:>7s}")

print()
print("El error L2 se divide por 4 al duplicar N, o sea es O(h^2), porque u_h es")
print("lineal por pedazos y la exacta es cuadratica: difieren ENTRE los vertices.")
print()
print("El error en los vertices se queda en el nivel de redondeo, que es la")
print("afirmacion del enunciado. No baja: sube, en promedio un factor ~4 por cada")
print("duplicacion de N. Eso NO es error de discretizacion, que bajaria: es el")
print("redondeo del solver LU creciendo con el numero de condicion de la matriz")
print("de rigidez, que para el laplaciano en 2D va como h^-2.")

# ====================================================================
# La malla con la que se grafica y se exporta
# ====================================================================
N_FIG = 100
msh, V, uh, eL2, ev = resolver(N_FIG)
OUT.mkdir(parents=True, exist_ok=True)

print()
print(f"malla de la figura: N = {N_FIG}")
print(f"   celdas = {msh.topology.index_map(msh.topology.dim).size_global}")
print(f"   dofs   = {V.dofmap.index_map.size_global}")
print(f"   error L2 = {eL2:.4e}   max err vertices = {ev:.4e}")

with io.XDMFFile(msh.comm, OUT / "lab03_poisson.xdmf", "w") as archivo:
    archivo.write_mesh(msh)
    archivo.write_function(uh)

# ---- figura de convergencia (matplotlib)
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

hs = np.array([1.0 / N for N in MALLAS])
fig, ax = plt.subplots(figsize=(6.4, 4.6))
ax.loglog(hs, errores_L2, "o-", lw=1.8, label=r"error $L^2$")
ax.loglog(hs, errores_vert, "s-", lw=1.8, label="max error en vértices")
ax.loglog(hs, errores_L2[0] * (hs / hs[0]) ** 2, "k--", lw=0.9, label=r"pendiente 2")
ax.set_xlabel("$h = 1/N$")
ax.set_ylabel("error")
ax.set_title("P1 sobre malla uniforme, solución exacta cuadrática")
ax.legend(fontsize=9)
ax.grid(alpha=0.3, which="both")
fig.tight_layout()
fig.savefig(OUT / "lab03_convergencia.pdf")
fig.savefig(OUT / "lab03_convergencia.png", dpi=150)

# ---- figura de la solución (pyvista)
import pyvista

celdas, tipos, coords = plot.vtk_mesh(V)
grid = pyvista.UnstructuredGrid(celdas, tipos, coords)
grid.point_data["u"] = uh.x.array.real
grid.set_active_scalars("u")

barra = {
    "title": "u",
    "vertical": True,
    "position_x": 0.88,
    "position_y": 0.25,
    "height": 0.5,
    "width": 0.05,
    "title_font_size": 18,
    "label_font_size": 14,
}

plotter = pyvista.Plotter(shape=(1, 2), window_size=(1400, 620),
                          off_screen=pyvista.OFF_SCREEN)

# panel izquierdo: el campo sobre la malla, visto de frente
plotter.subplot(0, 0)
plotter.add_text("u_h sobre la malla", font_size=11)
# Con N = 100 las aristas negras tapan los colores; se dibujan en gris claro.
plotter.add_mesh(grid, show_edges=True, edge_color="#d0d0d0", line_width=0.5,
                 cmap="viridis", lighting=False, scalar_bar_args=barra)
plotter.view_xy()
plotter.camera.zoom(1.3)

# panel derecho: la misma solucion como superficie, sin aristas y con
# sombreado para que se lea la forma. factor=1 deja la altura en las unidades
# de u, sin exagerar el relieve.
plotter.subplot(0, 1)
plotter.add_text("u_h como superficie", font_size=11)
plotter.add_mesh(grid.warp_by_scalar(factor=1.0), show_edges=False,
                 cmap="viridis", smooth_shading=True, ambient=0.6, diffuse=0.5,
                 specular=0.0, show_scalar_bar=False)
plotter.view_isometric()
plotter.camera.zoom(1.4)

if pyvista.OFF_SCREEN:
    plotter.screenshot(OUT / "lab03_solucion.png")
else:
    plotter.show()

print()
print("archivos escritos en", OUT.resolve())
for p in sorted(OUT.iterdir()):
    print(f"   {p.name}  ({p.stat().st_size} bytes)")
