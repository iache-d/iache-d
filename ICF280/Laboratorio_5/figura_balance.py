"""Series de tiempo de F_heat y Phi_scalar, y el balance dE/dt = F - Phi, para tres casos.
Al tamaño de impresión (13.5 cm de ancho), con el mismo estilo que figura_nu_ra.py.

Lee resultados/balance/<nombre>.npy (de balance.py). dE/dt se saca por diferencias centradas entre
fotos (cada 1 unidad de tiempo), así que en las que oscilan rápido es solo aproximado.

Uso (en esta carpeta):  python figura_balance.py
"""
import matplotlib.pyplot as plt
import numpy as np

CM = 1 / 2.54
CASOS = [("ra100", r"$Ra=100$, estacionario"),
         ("ra700_quiebre", r"$Ra=700$, estacionario"),
         ("ra1000_B_largo", r"$Ra=1000$, oscilante")]

plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "cm",
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
                     "legend.fontsize": 7.5})
fig, ejes = plt.subplots(2, 3, figsize=(13.5 * CM, 5.8 * CM), sharex="col", constrained_layout=True)
for j, (nombre, titulo) in enumerate(CASOS):
    t, E, F, Phi = np.load(f"resultados/balance/{nombre}.npy")[:, :4].T
    arriba, abajo = ejes[0, j], ejes[1, j]
    arriba.plot(t, F, color="#E35932", lw=1.1, label=r"$\mathcal{F}_\mathrm{heat}$")
    arriba.plot(t, Phi, color="#2B0B57", lw=0.9, ls="--", label=r"$\Phi_\mathrm{scalar}$")
    arriba.set_yscale("log")
    arriba.set_title(titulo, fontsize=8.5)
    abajo.plot(t, np.gradient(E, t), color="0.3", lw=1.1, label=r"$\mathrm{d}E/\mathrm{d}t$")
    abajo.plot(t, F - Phi, color="#3B9AB2", lw=0.9, ls="--",
               label=r"$\mathcal{F}_\mathrm{heat}-\Phi_\mathrm{scalar}$")
    abajo.axhline(0, color="0.8", lw=0.6, zorder=0)
    abajo.set_xlabel(r"$t$")
ejes[0, 0].legend(frameon=False, loc="lower right")
# la leyenda del balance va en el panel del medio, donde la zona de arriba a la derecha está vacía
# (en el de la izquierda chocaba con la curva)
ejes[1, 1].legend(*ejes[1, 0].get_legend_handles_labels(), frameon=False, loc="upper right")
ejes[0, 0].set_ylabel(r"$\mathcal{F}_\mathrm{heat}$, $\Phi_\mathrm{scalar}$")
ejes[1, 0].set_ylabel(r"balance de $E$")
fig.savefig("figuras/balance_varianza.pdf")
fig.savefig("figuras/balance_varianza.png", dpi=300)
print("figuras/balance_varianza.pdf y .png")
