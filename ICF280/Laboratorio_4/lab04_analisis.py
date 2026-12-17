"""Lab 04: la respuesta a la pregunta del Paso 1, desde la serie de C_L y C_D.

Lee out_lab04/coeficientes.csv y entrega:

  - St, por dos caminos independientes (FFT y cruces por cero)
  - la amplitud RMS de C_L, que es el parametro de orden de la bifurcacion
  - el chequeo de que C_D oscila a un armonico (f o 2f) de la frecuencia de C_L
  - el reparto del arrastre entre presion y viscoso

Uso (requiere dolfinx 0.10 o posterior):

    python lab04_analisis.py
    python lab04_analisis.py --descartar 0.5
"""

import argparse
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SALIDA = Path("out_lab04")
# Referencia: Gupta et al. (2023), Re = 500, St con la cuerda (ver lab04_literatura.py)
ST_LITERATURA = "0.62 a 13 grados, 0.53 a 20 grados (Gupta et al. 2023, Re = 500)"


def st_por_cruces(t, x):
    """St contando cruces por cero de la senal centrada.

    Mas preciso que el pico de la FFT: la resolucion de la FFT es 1/T, que con
    T = 18 c/U son 0.055, o sea un 9 % sobre St ~ 0.6. Contando cruces sobre N
    semiperiodos el error va como 1/N y no como 1/T.

    Devuelve (St, numero de cruces). Si hay menos de 4 cruces no hay oscilacion
    que medir y devuelve nan.
    """
    y = x - x.mean()
    signos = np.sign(y)
    cruces = np.where(np.diff(signos) != 0)[0]
    if len(cruces) < 4:
        return np.nan, len(cruces)
    # interpolacion lineal del instante exacto de cada cruce
    t_c = []
    for i in cruces:
        f = -y[i] / (y[i + 1] - y[i])
        t_c.append(t[i] + f * (t[i + 1] - t[i]))
    t_c = np.array(t_c)
    # entre el primer y el ultimo cruce hay (n-1) semiperiodos
    semi = (t_c[-1] - t_c[0]) / (len(t_c) - 1)
    return 1.0 / (2.0 * semi), len(t_c)


def st_por_fft(t, x):
    """St del pico del periodograma, con interpolacion parabolica del maximo.

    La interpolacion parabolica sobre los tres puntos alrededor del pico da
    precision por debajo del ancho de bin, que es lo que hace usable una FFT
    con solo unos pocos periodos.
    """
    y = x - x.mean()
    dt = np.median(np.diff(t))
    Y = np.abs(np.fft.rfft(y * np.hanning(len(y))))
    f = np.fft.rfftfreq(len(y), dt)
    k = int(np.argmax(Y[1:]) + 1)
    if 1 <= k < len(Y) - 1:
        a, b, c = Y[k - 1], Y[k], Y[k + 1]
        corr = 0.5 * (a - c) / (a - 2 * b + c) if (a - 2 * b + c) != 0 else 0.0
    else:
        corr = 0.0
    return float(f[k] + corr * (f[1] - f[0])), f, Y


def crecimiento(t, cl, t_desde=3.0):
    """Tasa de crecimiento sigma de la oscilacion de C_L, en su fase lineal.

    Es la parte real del autovalor inestable del jacobiano en el punto fijo
    (la estela estacionaria), que es lo que la seccion "Herramientas" del
    enunciado llama bifurcacion: un autovalor que cruza al semiplano inestable.

    Se quita la tendencia lenta con una media movil, se toman los maximos
    locales de lo que queda, y se ajusta una recta a log(amplitud) SOLO
    mientras la amplitud es menor que la mitad de la final. Mas alla de eso la
    no linealidad frena el crecimiento y el ajuste exponencial ya no vale.

    Devuelve un dict, o None si no hay suficientes maximos.
    """
    dt = np.median(np.diff(t))
    v = max(3, int(3.0 / dt))
    osc = cl - np.convolve(cl, np.ones(v) / v, mode="same")
    ok = (t > t_desde) & (t < t[-1] - 1.5)
    tv, ov = t[ok], osc[ok]
    im = np.where((ov[1:-1] > ov[:-2]) & (ov[1:-1] > ov[2:]))[0] + 1
    tp, ap = tv[im], ov[im]
    s = ap > 0
    tp, ap = tp[s], ap[s]
    if len(tp) < 4:
        return None

    # Estado de la amplitud: se compara el promedio de los dos ultimos maximos
    # contra los dos anteriores. En fase lineal esa razon es exp(sigma * 2T): con
    # sigma ~ 0.1 y T ~ 1.6 da ~1.4 si crece y ~0.7 si decae; saturada da ~1.
    # (Un criterio del tipo "hay maximos sobre la mitad del maximo" NO sirve:
    # en una exponencial los ultimos maximos siempre estan sobre la mitad.)
    razon = float(ap[-2:].mean() / ap[-4:-2].mean())
    a_final = float(ap[-2:].mean())
    if razon < 0.87:
        # bajo el umbral: el transitorio del arranque decae. Se ajusta la cola,
        # desde que la amplitud bajo de la mitad de la primera (antes es no lineal)
        estado = "decae"
        lineal = ap < 0.5 * ap[0]
    elif razon < 1.15:
        estado = "saturada"
        lineal = ap < 0.5 * a_final
    else:
        estado = "creciendo"
        lineal = np.ones(len(ap), dtype=bool)
    saturo = estado == "saturada"

    res = {"n_max": len(tp), "a_final": a_final, "razon": razon, "saturo": saturo,
           "estado": estado, "periodo": float(np.median(np.diff(tp[-6:])))}
    if lineal.sum() >= 3:
        p = np.polyfit(tp[lineal], np.log(ap[lineal]), 1)
        res["sigma"] = float(p[0])
        res["r"] = float(np.corrcoef(tp[lineal], np.log(ap[lineal]))[0, 1])
        res["n_lineal"] = int(lineal.sum())
    return res


def ciclo_limite(t, cl, cd, t_desde=10.0):
    """St y estadisticas de C_L y C_D sobre un numero ENTERO de periodos.

    Promediar sobre una ventana cualquiera sesga la media. En la malla gruesa
    a 20 grados, las medias de C_L en tramos de 5 c/U saltaban entre 0.815 y
    0.839 solo porque cada tramo cortaba un pedazo distinto de periodo, y eso
    es del orden de las diferencias entre mallas que se quieren medir. Aca la
    ventana va del primer cruce ascendente de C_L por su media (despues de
    t_desde) al ultimo, o sea n periodos exactos.

    Devuelve un dict, o None si no hay al menos dos periodos completos.
    """
    s = t >= t_desde
    tt, l, d = t[s], cl[s], cd[s]
    y = l - l.mean()
    sube = np.where((y[:-1] < 0) & (y[1:] >= 0))[0]
    if len(sube) < 3:
        return None
    # instante interpolado de cada cruce
    tc = tt[sube] - y[sube] * (tt[sube + 1] - tt[sube]) / (y[sube + 1] - y[sube])
    per = np.diff(tc)
    v = slice(sube[0] + 1, sube[-1] + 1)
    return {"St": 1.0 / per.mean(),
            # error estandar de St a partir de la dispersion de los periodos
            "St_err": per.std() / np.sqrt(len(per)) / per.mean()**2,
            "n_periodos": len(per),
            "CL_medio": l[v].mean(), "CL_rms": l[v].std(),
            "CD_medio": d[v].mean(), "CD_rms": d[v].std()}


def orden_observado(f1, f2, f3, r):
    """Orden observado p y extrapolacion de Richardson con tres resoluciones.

    f1 es la mas fina y r la razon de refinamiento, constante. Si el error va
    como C h^p, las diferencias sucesivas cumplen (f3-f2)/(f2-f1) = r^p. Con p
    se extrapola el valor para h -> 0. Si las dos diferencias tienen signo
    distinto la convergencia no es monotona y p no se puede definir.

    La extrapolacion solo se devuelve si 0.5 <= p <= 4. Fuera de ese rango (por
    ejemplo p < 0, cuando las diferencias no bajan al refinar) las mallas no
    estan en el regimen asintotico, y extrapolar daria un numero sin sentido.
    """
    e21, e32 = f2 - f1, f3 - f2
    if e21 == 0 or e32 / e21 <= 0:
        return np.nan, np.nan
    p = np.log(e32 / e21) / np.log(r)
    if not 0.5 <= p <= 4.0:
        return p, np.nan
    return p, f1 - e21 / (r**p - 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--descartar", type=float, default=0.4,
                    help="fraccion inicial descartada como transitorio")
    ap.add_argument("--csv", type=Path, default=SALIDA / "coeficientes.csv")
    args = ap.parse_args()

    if not args.csv.exists():
        raise SystemExit(f"no encuentro {args.csv}. Corre primero lab04_chorin.py")

    d = np.loadtxt(args.csv, delimiter=",", skiprows=1)
    t, cl, cd, cd_p, cd_v = d.T
    i0 = int(args.descartar * len(t))
    tt, cll, cdd = t[i0:], cl[i0:], cd[i0:]

    print("=" * 66)
    print("RESPUESTA A LA PREGUNTA DEL PASO 1")
    print("=" * 66)
    print(f"serie: {len(t)} puntos, t de {t[0]:.3f} a {t[-1]:.2f} c/U")
    print(f"se descarta el primer {100*args.descartar:.0f} % como transitorio,")
    print(f"o sea se analiza t de {tt[0]:.2f} a {tt[-1]:.2f} ({tt[-1]-tt[0]:.1f} c/U)")
    print()

    # ---- el parametro de orden
    cl_rms = cll.std()
    cd_rms = cdd.std()
    print("PARAMETRO DE ORDEN")
    print(f"   C_L medio = {cll.mean():+.4f}")
    print(f"   C_L rms   = {cl_rms:.5f}")
    print(f"   C_D medio = {cdd.mean():+.4f}   (positivo: el arrastre va aguas abajo)")
    print(f"   C_D rms   = {cd_rms:.5f}")
    print()

    # ---- St por dos caminos
    st_c, n_cruces = st_por_cruces(tt, cll)
    st_f, f_cl, Y_cl = st_por_fft(tt, cll)
    st_d, f_cd, Y_cd = st_por_fft(tt, cdd)

    print("NUMERO DE STROUHAL, por dos caminos independientes")
    print(f"   cruces por cero de C_L: St = {st_c:.4f}   ({n_cruces} cruces)")
    print(f"   pico de la FFT de C_L : St = {st_f:.4f}   (bin = {f_cl[1]-f_cl[0]:.4f})")
    disc = 100*abs(st_c-st_f)/st_c if np.isfinite(st_c) and st_c > 0 else np.inf
    if np.isfinite(disc):
        print(f"   discrepancia entre los dos: {disc:.1f} %")
    print(f"   referencia: St = {ST_LITERATURA}")
    print()

    razon = st_d/st_f if (np.isfinite(st_f) and st_f > 0) else np.nan
    print("CHEQUEO DE CONSISTENCIA FISICA")
    print(f"   pico de la FFT de C_D : {st_d:.4f}")
    print(f"   razon C_D / C_L       : {razon:.3f}   <- tiene que dar ~1 o ~2")
    print("   Las dos fuerzas vienen del mismo ciclo, asi que C_D tiene que oscilar")
    print("   a un armonico de la frecuencia de C_L. En un cuerpo simetrico (alfa = 0,")
    print("   un cilindro) es 2f: los dos vortices son espejo y la parte a f se anula.")
    print("   Con angulo de ataque no son espejo y domina f.")
    print()

    # ---- EL VEREDICTO, que exige las tres cosas a la vez.
    # Que C_L rms sea distinto de cero NO alcanza: una deriva lenta tambien da
    # rms > 0. Para afirmar que hay un ciclo limite se exige ademas que
    # los dos estimadores de St concuerden (si no concuerdan, no hay una
    # frecuencia que medir) y que C_D oscile a un armonico de C_L.
    #
    # El tercer criterio acepta f o 2f. Exigir solo 2f vale unicamente con
    # simetria: a 20 grados C_D pica exactamente a f (razon 1.000, medido en la
    # malla gruesa) con un ciclo limite limpio, y un criterio de solo 2f
    # declararia que no hay desprendimiento.
    c1 = cl_rms > 5.0e-3
    c2 = np.isfinite(disc) and disc < 20.0
    c3 = np.isfinite(razon) and (0.9 < razon < 1.1 or 1.8 < razon < 2.2)
    print("VEREDICTO")
    print(f"   [{'X' if c1 else ' '}] amplitud:     C_L rms = {cl_rms:.5f} > 5e-3")
    print(f"   [{'X' if c2 else ' '}] coherencia:   los dos St concuerdan dentro del 20 %")
    print(f"   [{'X' if c3 else ' '}] firma fisica: C_D oscila a f o a 2f de C_L")
    if c1 and c2 and c3:
        print(f"   -> HAY calle de Von Karman, con St = {st_c:.4f}")
    else:
        print("   -> NO hay desprendimiento periodico establecido.")
        print("      La estela quedo estacionaria o el transitorio es mas largo")
        print("      que la corrida. Las salidas de arriba NO son un St valido.")
    print()

    # ---- la bifurcacion: tasa de crecimiento y saturacion
    cr = crecimiento(t, cl)
    print("CRECIMIENTO DE LA INESTABILIDAD (seccion Herramientas del enunciado)")
    if cr is None:
        print("   no hay suficientes maximos para medir nada")
    else:
        if "sigma" in cr:
            print(f"   sigma = {cr['sigma']:+.4f} por c/U   (r = {cr['r']:.4f},"
                  f" sobre {cr['n_lineal']} maximos de la fase lineal)")
            print(f"   tiempo de duplicacion = {np.log(2)/cr['sigma']:.2f} c/U")
            print("   sigma es la parte real del autovalor inestable del jacobiano")
            print("   en el punto fijo: la estela estacionaria.")
        elif cr["saturo"]:
            print("   sin fase lineal que ajustar: el arranque impulsivo dejo la")
            print("   oscilacion directo en el ciclo limite, sin pasar por amplitud chica.")
        leyenda = {"saturada": "SATURADA: llego al ciclo limite",
                   "creciendo": "todavia creciendo",
                   "decae": "DECAE: bajo el umbral, la estela vuelve a estacionaria"}
        print(f"   amplitud final de C_L = {cr['a_final']:.4f}   {leyenda[cr['estado']]}")
        per = cr["periodo"]
        malla_npz = SALIDA / "campos_npy" / "malla.npz"
        if malla_npz.exists():
            a = np.radians(float(np.load(malla_npz)["alfa"]))
            h_proy = np.sin(a) + 0.12 * np.cos(a)
            print(f"   periodo = {per:.4f} c/U   St_cuerda = {1/per:.4f}   "
                  f"St_altura_proyectada = {h_proy/per:.4f}  (alfa = {np.degrees(a):.1f})")
    print()

    pres, visc = abs(cd_p[i0:].mean()), abs(cd_v[i0:].mean())
    print("REPARTO DEL ARRASTRE")
    print(f"   presion {100*pres/(pres+visc):.1f} %,  viscoso {100*visc/(pres+visc):.1f} %")
    print("   Con P1 el gradiente es constante por celda, asi que la parte")
    print("   viscosa es la menos precisa. Cuanto mas domine la presion, mejor.")

    # ================================================ figura
    fig, (a1, a2, a3) = plt.subplots(3, 1, figsize=(9.5, 9.0))

    a1.plot(t, cl, lw=0.9, color="#2b4c7e", label="$C_L$")
    a1.plot(t, cd, lw=0.9, color="crimson", label="$C_D$")
    a1.axvspan(t[0], t[i0], color="0.9", zorder=0)
    # El arranque impulsivo mete un pico de C_L de orden 100 en los primeros
    # pasos: es la esquina incompatible entre la inicial u = (U,0) y el no
    # deslizamiento del ala. Con escala automatica ese pico aplasta todo lo
    # demas y la figura no muestra nada, asi que se acota al rango de lo que
    # pasa DESPUES del transitorio.
    lo = min(cll.min(), cdd.min())
    hi = max(cll.max(), cdd.max())
    pad = 0.30 * (hi - lo) if hi > lo else 0.1
    a1.set_ylim(lo - pad, hi + pad)
    # El rotulo va entre las dos curvas, con fondo, para que no se pise con ellas.
    a1.text(t[i0]/2, 0.5 * (cll.mean() + cdd.mean()),
            "transitorio descartado\n(el pico del arranque queda fuera de escala)",
            ha="center", va="center", fontsize=8, color="0.4",
            bbox=dict(fc="0.9", ec="none", pad=1.5))
    a1.set_xlabel("$t\\ [c/U]$")
    a1.set_ylabel("coeficiente")
    a1.set_title("Series temporales")
    a1.legend(fontsize=9)
    a1.grid(alpha=0.3)

    a2.semilogy(f_cl, Y_cl / Y_cl[1:].max(), lw=1.1, color="#2b4c7e", label="$C_L$")
    a2.semilogy(f_cd, Y_cd / Y_cd[1:].max(), lw=1.1, color="crimson", label="$C_D$")
    if np.isfinite(st_f):
        a2.axvline(st_f, color="#2b4c7e", ls="--", lw=0.9)
        a2.axvline(2*st_f, color="crimson", ls="--", lw=0.9)
        a2.text(st_f, 1.4, f"$St$ = {st_f:.3f}", color="#2b4c7e",
                fontsize=10, ha="center")
        a2.text(2*st_f, 1.4, f"$2St$", color="crimson", fontsize=10, ha="center")
    a2.set_xlim(0, max(1.0, 6*st_f if np.isfinite(st_f) else 1.0))
    a2.set_ylim(1e-4, 3.0)
    a2.set_xlabel("$f\\ [U/c]$")
    a2.set_ylabel("espectro normalizado")
    a2.set_title("Espectros: $C_D$ pica en $St$ (con ángulo) o en $2St$ (simétrico)")
    a2.legend(fontsize=9)
    a2.grid(alpha=0.3, which="both")

    a3.plot(t, cd_p, lw=0.9, label="presión", color="darkgreen")
    a3.plot(t, cd_v, lw=0.9, label="viscoso", color="darkorange")
    lo3 = min(cd_p[i0:].min(), cd_v[i0:].min())
    hi3 = max(cd_p[i0:].max(), cd_v[i0:].max())
    a3.set_ylim(lo3 - 0.3*(hi3 - lo3 + 1e-9), hi3 + 0.3*(hi3 - lo3 + 1e-9))
    a3.set_xlabel("$t\\ [c/U]$")
    a3.set_ylabel("aporte a $C_D$")
    a3.set_title("Reparto del arrastre")
    a3.legend(fontsize=9)
    a3.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(SALIDA / "lab04_coeficientes.pdf")
    fig.savefig(SALIDA / "lab04_coeficientes.png", dpi=150)
    print()
    print(f"figura escrita en {SALIDA}/lab04_coeficientes.png")


if __name__ == "__main__":
    main()
