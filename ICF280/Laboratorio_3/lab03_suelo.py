"""Lab 03: onda termica diaria en los primeros metros de suelo, caso homogeneo.

    rho c dT/dt = div(k grad T)   en  0 <= y <= D
    T(t, 0) = T_R + T_A sin(omega t)     superficie
    grad T . n = 0                        en y = D
    T = T_R                               en t = 0

Exacta del semi-infinito homogeneo, la del enunciado:

    T(t, y) = T_R + T_A exp(-a y) sin(omega t - a y),   a = sqrt(omega rho c / (2 k))

Se resuelve en 1D. El problema no depende de x, y en 2D con dz mucho menor que
dx los triangulos se vuelven agujas: medido, el orden en el espacio cae de 2.00
a 1.1. Refinando dx junto con dz se recupera el 2, pero a costa de dofs que no
aportan nada. Por eso va en un intervalo.

Todo en SI: metros, segundos. Los tiempos se reportan en horas.

Uso: python lab03_suelo.py   (requiere dolfinx 0.10 o posterior; importa
lab03_calor.py, que debe estar en la misma carpeta)
"""

from pathlib import Path

import numpy as np

from mpi4py import MPI

from dolfinx import default_scalar_type, fem, mesh

from lab03_calor import BETA, constantes, evolucionar

OUT = Path("figuras")
H = 3600.0                         # segundos por hora
DIA = 24.0 * H

# ---- parametros del enunciado
T_R = 10.0                         # C, referencia y condicion inicial
T_A = 10.0                         # C, amplitud en la superficie
K0 = 2.3                           # W/(m K), conductividad del suelo
RHO = 1500.0                       # kg/m^3
CE = 1600.0                        # J/(kg K)
OMEGA = (2.0 * np.pi / 24.0) / H   # 1/s, ciclo diario
D_DOM = 1.5                        # m, profundidad del dominio

# ---- escalas derivadas
ALPHA = K0 / (RHO * CE)                            # difusividad, m^2/s
A_ONDA = np.sqrt(OMEGA * RHO * CE / (2.0 * K0))    # 1/m, la a del enunciado
D_AMORT = 1.0 / A_ONDA                             # profundidad de amortiguamiento
LAMBDA = 2.0 * np.pi * D_AMORT                     # longitud de onda termica
PERIODO = 2.0 * np.pi / OMEGA                      # s
TAU_LENTO = 1.0 / (ALPHA * (np.pi / (2.0 * D_DOM)) ** 2)   # modo mas lento del dominio


def T_superficie(t):
    """T_0(t) = T_R + T_A sin(omega t).

    En t = 0 vale T_R, o sea coincide con la condicion inicial. Por eso no hay
    salto en la esquina y Crank-Nicolson no tiene con que oscilar.
    """
    return T_R + T_A * np.sin(OMEGA * t)


def exacta(y, t):
    """La solucion del semi-infinito HOMOGENEO.

    En y = 0 se reduce a T_superficie(t); cuando y crece tiende a T_R, que es
    la condicion en el infinito. No vale para dos materiales.
    """
    return T_R + T_A * np.exp(-A_ONDA * y) * np.sin(OMEGA * t - A_ONDA * y)


def corre(nz, dt_h, t_final_h, desde_exacta, guardar_h=()):
    """Una corrida en 1D. Devuelve (y, T_final, err_max, salidas).

    desde_exacta  True   parte de la exacta en t=0, asi el error medido es solo
                         de discretizacion y sirve para medir el orden
                  False  parte de T = T_R, que es lo que pide el enunciado
    """
    msh = mesh.create_interval(MPI.COMM_WORLD, nz, [0.0, D_DOM])
    V = fem.functionspace(msh, ("Lagrange", 1))
    y = V.tabulate_dof_coordinates()[:, 0]        # en 1D la coordenada es x[0]

    par = constantes(msh, RHO, CE, K0, BETA, dt_h * H)

    # Dirichlet solo en y = 0. En 1D el borde son puntos, o sea entidades dim 0.
    # El fondo queda con flujo nulo, que es la condicion natural y no se escribe.
    ent = mesh.locate_entities_boundary(msh, 0, lambda x: np.isclose(x[0], 0.0))
    dofs = fem.locate_dofs_topological(V, 0, ent)
    T0 = fem.Constant(msh, default_scalar_type(T_superficie(0.0)))
    bc = fem.dirichletbc(T0, dofs, V)

    inicial = exacta(y, 0.0) if desde_exacta else T_R
    t_final = t_final_h * H
    T_fin, salidas = evolucionar(
        V, par, inicial, t_final, T_sup=T_superficie, bc=bc, T0=T0,
        guardar=[h * H for h in guardar_h],
    )
    err = np.max(np.abs(T_fin.x.array - exacta(y, t_final)))
    return y, T_fin.x.array.copy(), err, salidas


# ====================================================================
print("Onda termica diaria en el suelo, caso homogeneo, 1D")
print("=" * 64)
print(f"T_R = {T_R} C    T_A = {T_A} C    k = {K0} W/(m K)")
print(f"rho = {RHO} kg/m3    c = {CE} J/(kg K)    D = {D_DOM} m")
print(f"omega = 2pi/24 h^-1    periodo = {PERIODO/H:.0f} h")
print()
print("escalas derivadas")
print(f"   alpha = k/(rho c)          = {ALPHA:.4e} m2/s")
print(f"   a = sqrt(omega rho c/(2k)) = {A_ONDA:.4f} 1/m")
print(f"   d = 1/a                    = {D_AMORT:.4f} m = {D_AMORT*100:.1f} cm")
print(f"   lambda = 2 pi d            = {LAMBDA:.4f} m")
print(f"   D/d                        = {D_DOM/D_AMORT:.2f}")
print()
print("Por que D = 1.5 m alcanza: el flujo nulo del fondo reemplaza la condicion")
print(f"en el infinito, y solo vale si la onda no llega. Con {D_DOM/D_AMORT:.1f}")
print(f"profundidades de amortiguamiento al fondo llega exp(-D/d) = "
      f"{np.exp(-D_DOM/D_AMORT):.2e}")
print("de la amplitud de superficie, o sea el 0.01 %.")

# ====================================================================
print()
print("=" * 64)
print("ORDEN EN dz. dt fijo en 0.0625 h (384 pasos por periodo), un dia,")
print("arrancando de la exacta para que el transiente no contamine.")
print("=" * 64)
print(f"{'nz':>5s} {'dz [cm]':>9s} {'PPW':>7s} {'max err [C]':>13s} {'razon':>7s} {'orden':>7s}")
print("-" * 54)

MALLAS_Z = (30, 60, 120, 240, 480)
errs_dz, prev = [], None
for nz in MALLAS_Z:
    _, _, e, _ = corre(nz, 0.0625, 24.0, desde_exacta=True)
    errs_dz.append(e)
    r = f"{prev/e:.2f}" if prev else "--"
    o = f"{np.log2(prev/e):.2f}" if prev else "--"
    dz = D_DOM / nz
    print(f"{nz:5d} {dz*100:9.3f} {LAMBDA/dz:7.1f} {e:13.3e} {r:>7s} {o:>7s}")
    prev = e

print()
print("Orden 2 limpio hasta nz = 240. En 480 la razon cae porque el error ya")
print("toco el piso del dominio finito, no el de dt: el maximo pasa a estar en")
print("el fondo, y = D, donde la exacta semi-infinita no cumple el flujo nulo.")
print("Esa diferencia (~3e-4 C) no depende de dz ni de dt: con nz = 480 o 960")
print("y dt hasta 16 veces menor, el error se queda en 2.87e-4 en y = D.")

# ====================================================================
print()
print("=" * 64)
print("ORDEN EN dt. nz fijo en 480 (dz = 0.31 cm), un dia.")
print("=" * 64)
print(f"{'ptos/periodo':>13s} {'dt [h]':>9s} {'s':>9s} {'max err [C]':>13s} {'razon':>7s} {'orden':>7s}")
print("-" * 66)

PASOS_T = (6, 12, 24, 48, 96)
dz_fino = D_DOM / 480
errs_dt, prev = [], None
for ppp in PASOS_T:
    dt_h = 24.0 / ppp
    _, _, e, _ = corre(480, dt_h, 24.0, desde_exacta=True)
    errs_dt.append(e)
    r = f"{prev/e:.2f}" if prev else "--"
    o = f"{np.log2(prev/e):.2f}" if prev else "--"
    s = ALPHA * dt_h * H / dz_fino**2
    print(f"{ppp:13d} {dt_h:9.4f} {s:9.1f} {e:13.3e} {r:>7s} {o:>7s}")
    prev = e

print()
print("Orden 2 en dt, que es lo que promete beta = 1/2. El numero de Fourier s = alpha dt/dz^2")
print(f"llega a {ALPHA*4.0*H/dz_fino**2:.0f}, cuando FTCS exigiria s <= 1/2. Ninguna de")
print("estas corridas seria estable con beta = 0. Ahi se ve la ventaja de haber")
print("elegido 1/2.")

# ====================================================================
print()
print("=" * 64)
print("EL TRANSIENTE DEL DOMINIO FINITO, arrancando de T = T_R")
print("=" * 64)
print("La condicion T = T_R no es el estado periodico. El desajuste tiene")
print(f"promedio -T_A/(2 a D) = {-T_A/(2*A_ONDA*D_DOM):.4f} C, y ese promedio solo")
print("puede salir por la superficie. El modo mas lento del dominio, con")
print("Dirichlet arriba y flujo nulo abajo, tiene k = pi/(2D), asi que")
print(f"   tau = 1/(alpha (pi/2D)^2) = {TAU_LENTO/H:.1f} h = {TAU_LENTO/DIA:.2f} dias")
print()
print(f"{'dias':>6s} {'max err [C]':>13s} {'razon vs anterior':>18s}")
print("-" * 40)
DIAS = (1, 2, 3, 5, 10, 20)
errs_t, prev = [], None
for dias in DIAS:
    _, _, e, _ = corre(240, 0.25, dias * 24.0, desde_exacta=False)
    errs_t.append(e)
    r = f"{prev/e:.2f}" if prev else "--"
    print(f"{dias:6d} {e:13.3e} {r:>18s}")
    prev = e

tau_medido = (DIAS[-1] - DIAS[-2]) / np.log(errs_t[-2] / errs_t[-1])
print()
print(f"Entre el dia {DIAS[-2]} y el {DIAS[-1]} el error decae con tiempo")
print(f"caracteristico {tau_medido:.2f} dias, contra los {TAU_LENTO/DIA:.2f} predichos.")
print()
print("Conclusion metodologica: hay DOS errores distintos que deben separarse.")
print("El de discretizacion baja al refinar dz y dt, con orden 2 en los dos. El")
print("del dominio finito baja al simular mas tiempo, y no tiene nada que ver")
print("con la malla. Comparar contra la exacta semi-infinita en el primer dia")
print("mide sobre todo el segundo, no el primero.")

# ====================================================================
# Figuras
# ====================================================================
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT.mkdir(parents=True, exist_ok=True)

NZ, DT_H, DIAS_FIG = 240, 0.25, 3
FASES = [(DIAS_FIG - 1) * 24.0 + f for f in (0.0, 6.0, 12.0, 18.0)]
y, T_num, _, salidas = corre(NZ, DT_H, DIAS_FIG * 24.0, desde_exacta=False,
                             guardar_h=FASES)
orden = np.argsort(y)

fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.0, 5.0))
colores = plt.cm.viridis(np.linspace(0.05, 0.85, len(FASES)))

for (t, campo), col in zip(salidas, colores):
    horas = (t / H) - (DIAS_FIG - 1) * 24.0
    a1.plot(campo[orden], y[orden], color=col, lw=2.0, label=f"t = {horas:.0f} h")
    a1.plot(exacta(y[orden], t), y[orden], color="k", lw=0.9, ls="--")
    a2.semilogx(np.abs(campo[orden] - exacta(y[orden], t)), y[orden],
                color=col, lw=1.5, label=f"t = {horas:.0f} h")

a1.plot([], [], color="k", lw=0.9, ls="--", label="exacta semi-infinita")
a1.axhline(D_AMORT, color="crimson", lw=0.8, ls=":")
a1.text(0.5, D_AMORT - 0.04, f"$d$ = {D_AMORT*100:.1f} cm", color="crimson", fontsize=8)
a1.set_xlabel("$T$ [$^\\circ$C]")
a1.set_ylabel("profundidad $y$ [m]")
a1.set_ylim(D_DOM, 0.0)
a1.set_xlim(-0.5, 20.5)
a1.set_title(f"Perfiles del día {DIAS_FIG}, nz = {NZ}, dt = {DT_H} h")
a1.legend(fontsize=8, loc="lower right")
a1.grid(alpha=0.3)

a2.set_xlabel("$|T_{\\rm num} - T_{\\rm exacta}|$ [$^\\circ$C]")
a2.set_ylabel("profundidad $y$ [m]")
a2.set_ylim(D_DOM, 0.0)
a2.set_title("Diferencia con la exacta (transiente, no discretización)")
a2.legend(fontsize=8)
a2.grid(alpha=0.3, which="both")

fig.tight_layout()
fig.savefig(OUT / "lab03_suelo_perfiles.pdf")
fig.savefig(OUT / "lab03_suelo_perfiles.png", dpi=150)

# --- convergencia y transiente
fig2, (b1, b2) = plt.subplots(1, 2, figsize=(11.0, 4.6))

dzs = np.array([D_DOM / n for n in MALLAS_Z])
dts = np.array([24.0 / p for p in PASOS_T])
b1.loglog(dzs * 100, errs_dz, "o-", lw=1.8, label="vs $\\Delta z$ (dt fijo)")
b1.loglog(dzs * 100, errs_dz[0] * (dzs / dzs[0]) ** 2, "k--", lw=0.9,
          label="pendiente 2")
b1.set_xlabel("$\\Delta z$ [cm]")
b1.set_ylabel("max error [$^\\circ$C]")
b1.set_title("Orden en el espacio")
b1.legend(fontsize=9)
b1.grid(alpha=0.3, which="both")
# las etiquetas de menor del eje log se pisan, asi que se ponen a mano
b1.set_xticks(dzs * 100)
b1.set_xticklabels([f"{v:.3g}" for v in dzs * 100])
b1.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())

b2.loglog(dts, errs_dt, "s-", color="darkorange", lw=1.8,
          label="vs $\\Delta t$ (nz fijo)")
b2.loglog(dts, errs_dt[0] * (dts / dts[0]) ** 2, "k--", lw=0.9, label="pendiente 2")
b2.set_xlabel("$\\Delta t$ [h]")
b2.set_ylabel("max error [$^\\circ$C]")
b2.set_title("Orden en el tiempo, Crank-Nicolson")
b2.legend(fontsize=9)
b2.grid(alpha=0.3, which="both")
b2.set_xticks(dts)
b2.set_xticklabels([f"{v:.3g}" for v in dts])
b2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())

fig2.tight_layout()
fig2.savefig(OUT / "lab03_suelo_convergencia.pdf")
fig2.savefig(OUT / "lab03_suelo_convergencia.png", dpi=150)

# --- el transiente
fig3, ax = plt.subplots(figsize=(6.4, 4.4))
dias_arr = np.array(DIAS, dtype=float)
ax.semilogy(dias_arr, errs_t, "o-", lw=1.8, label="error contra la exacta")
# La recta de referencia se ancla en el ultimo punto: al principio todavia
# decaen modos mas rapidos, y solo a tiempos largos domina el modo lento.
ax.semilogy(dias_arr, errs_t[-1] * np.exp(-(dias_arr - dias_arr[-1]) * DIA / TAU_LENTO),
            "k--", lw=1.0, label=f"$e^{{-t/\\tau}}$, $\\tau$ = {TAU_LENTO/DIA:.1f} d")
ax.set_xlabel("tiempo simulado [días]")
ax.set_ylabel("max error [$^\\circ$C]")
ax.set_title("Transiente del dominio finito, arrancando de $T = T_R$")
ax.legend(fontsize=9)
ax.grid(alpha=0.3, which="both")
fig3.tight_layout()
fig3.savefig(OUT / "lab03_suelo_transiente.pdf")
fig3.savefig(OUT / "lab03_suelo_transiente.png", dpi=150)

print()
print("archivos escritos en", OUT.resolve())
for p in sorted(OUT.glob("lab03_suelo*")):
    print(f"   {p.name}  ({p.stat().st_size} bytes)")
