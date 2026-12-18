"""Estudio de malla: la malla más barata cuyo error queda bajo una tolerancia.

Minimizar solo el error lleva siempre a la malla más fina. Aquí se minimiza el costo de cómputo
con la restricción error <= tol, medido contra una malla fina de referencia.

1. Piloto con la malla sugerida para Ra: mide delta = 1/(2 Nu), el espesor de la capa límite.
2. Referencia: el primer nivel (el más fino) de cada parámetro de NIVELES, con los cortes en
   unidades del delta medido.
3. Engrosamiento ávido. En cada ronda se engrosa un nivel cada parámetro por separado. Los que
   cumplen la tolerancia se prueban todos juntos: si la combinación cumple y es más barata, se
   acepta; si no, se acepta el más barato de los que cumplieron solos. Un parámetro que falla
   queda congelado. Termina cuando ninguno cumple.
4. Figura de error contra costo, con el frente de Pareto y el camino recorrido.

Error de una corrida = el mayor entre |Nu - Nu_ref|/Nu_ref y max_z |theta(z) - theta_ref(z)|
(el perfil promedio horizontal).
Costo = tiempo de CPU del proceso. Las corridas de una ronda son independientes y se lanzan en
paralelo, cada una en su proceso y con un solo hilo; con varias corridas a la vez el tiempo de
pared depende de la carga del computador y el de CPU no. Se guarda también triángulos x pasos.

Es una búsqueda local: encuentra una buena malla, no necesariamente la óptima.
Cada corrida queda en estudio/Ra<Ra>/<clave>.npz y en resumen.csv; si ya existe, no se repite, así
que el script se puede cortar y volver a lanzar.

Uso (en esta carpeta; requiere dolfinx 0.10 o posterior):
    python estudio_malla.py --Ra 100 --verificar-referencia
    python estudio_malla.py --Ra 1300 --t-final 150 --t-promedio 75     (flujo que oscila)
    python estudio_malla.py --Ra 100 --procesos 4
"""
import os

# Un hilo por proceso: OpenBLAS abre por omisión un hilo por núcleo, que la LU dispersa casi no usa
# y que compiten con las otras corridas. Tiene que ir antes de importar numpy o dolfinx.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_var] = "1"

import argparse  # noqa: E402
import csv  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

VERSION = 2   # entra en la clave: la versión 1 medía el costo en tiempo de pared

# Niveles de cada parámetro, del más fino al más grueso.
#   n_capa: celdas a lo ancho de delta (h = delta/n_capa)
#   alpha:  h' = alpha h
#   h2:     h'' (se fuerza h'' >= h')
#   f1:     z1 = f1 delta, fin de la zona de tamaño h
#   f2:     z2 = z1 + f2 delta, fin de la transición a h'
#   w3:     z3 = z2 + w3, fin de la transición a h''
#   cfl:    número de Courant celda por celda
NIVELES = {
    "n_capa": [16, 12, 8, 6, 4],
    "alpha": [1.5, 2.0, 3.0, 4.0],
    "h2": [0.02, 0.03, 0.05, 0.08, 0.12],
    "f1": [1.5, 1.0, 0.75, 0.5],
    "f2": [3.0, 2.0, 1.0, 0.5],
    "w3": [0.3, 0.2, 0.1, 0.05],
    "cfl": [0.25, 0.5, 1.0, 2.0],
}


def a_malla(idx, delta):
    """Índices de NIVELES -> (cortes, tamanos, cfl), con los cortes acotados a la mitad del dominio."""
    v = {k: NIVELES[k][i] for k, i in idx.items()}
    h = delta / v["n_capa"]
    h1 = v["alpha"] * h
    h2 = max(v["h2"], h1)
    z1 = min(v["f1"] * delta, 0.45)
    z2 = min(z1 + v["f2"] * delta, 0.5)
    z3 = min(z2 + v["w3"], 0.5)
    return (z1, z2, z3), {"h": h, "h1": h1, "h2": h2}, v["cfl"]


def correr_una(Ra, cortes, tamanos, cfl, t_final, t_promedio, archivo, clave):
    """Una corrida completa. Va en un proceso aparte: importa dolfinx ahí y guarda el .npz."""
    import rbd

    res = rbd.simular(Ra, t_final=t_final, cfl=cfl, cortes=cortes, tamanos=tamanos,
                      parar_estacionario=t_promedio is None, t_promedio=t_promedio)
    d = rbd.analizar(res)
    r = {"clave": clave, "z1": cortes[0], "z2": cortes[1], "z3": cortes[2], "cfl": cfl,
         **{k: tamanos[k] for k in ("h", "h1", "h2")},
         **{k: res[k] for k in ("triangulos", "pasos", "trabajo", "tiempo", "cpu", "estacionario")},
         "t_fin": res["serie"][-1, 0],
         **{k: d[k] for k in ("Nu", "ruido", "Nu_abajo", "Nu_arriba", "delta_Nu", "delta_tan",
                              "z95", "z", "perfil")}}
    np.savez(archivo, **r)
    return archivo


def leer(archivo):
    r = dict(np.load(archivo, allow_pickle=True))
    return {k: (x.item() if x.ndim == 0 else x) for k, x in r.items()}


class Estudio:
    def __init__(self, args):
        self.args = args
        self.carpeta = Path(f"estudio/Ra{args.Ra:g}")
        self.carpeta.mkdir(parents=True, exist_ok=True)
        self.filas = []
        self.ref = None
        self.pool = ProcessPoolExecutor(args.procesos, mp_context=mp.get_context("spawn"))

    def lanzar(self, cortes, tamanos, cfl, en_curso=()):
        """Manda una corrida al grupo de procesos. Devuelve (archivo, futuro); el futuro es None si
        la corrida ya está en disco o en `en_curso`."""
        a = self.args
        datos = {"Ra": a.Ra, "cortes": [round(c, 6) for c in cortes],
                 "tamanos": {k: round(x, 7) for k, x in sorted(tamanos.items())}, "cfl": cfl,
                 "t_final": a.t_final, "t_promedio": a.t_promedio, "version": VERSION}
        clave = hashlib.md5(json.dumps(datos, sort_keys=True).encode()).hexdigest()[:10]
        archivo = self.carpeta / f"{clave}.npz"
        if archivo.exists() or archivo in en_curso:
            return archivo, None
        return archivo, self.pool.submit(correr_una, a.Ra, cortes, tamanos, cfl, a.t_final,
                                         a.t_promedio, archivo, clave)

    def lote(self, pedidos):
        """Corre en paralelo una lista de (cortes, tamanos, cfl, etiqueta) y devuelve sus filas en
        el mismo orden. Las que ya están en disco se leen sin correr."""
        archivos, futuros = [], {}
        for cortes, tamanos, cfl, _ in pedidos:
            # una configuración repetida dentro del lote se corre una sola vez
            archivo, futuro = self.lanzar(cortes, tamanos, cfl, en_curso=set(futuros.values()))
            if futuro is not None:
                futuros[futuro] = archivo
            archivos.append(archivo)
        if futuros:
            print(f"  ... {len(futuros)} corridas nuevas en {self.args.procesos} procesos",
                  flush=True)
        for futuro in as_completed(futuros):
            futuro.result()   # si una corrida falló, el error aparece aquí
        return [self.registrar(archivo, etiqueta)
                for archivo, (_, _, _, etiqueta) in zip(archivos, pedidos)]

    def registrar(self, archivo, etiqueta):
        """Lee una corrida terminada, le calcula el error si ya hay referencia y la agrega a la
        tabla."""
        r = leer(archivo)
        r["etiqueta"] = etiqueta
        if self.ref is not None:
            self.medir_error(r)
        self.filas.append(r)
        error = f"error {r['error']:.2e}" if "error" in r else ""
        print(f"  {etiqueta:<30} {r['triangulos']:>7} tri  {r['cpu']:7.1f} s CPU  "
              f"Nu {r['Nu']:.4f}  {error}", flush=True)
        self.guardar_csv()
        return r

    def medir_error(self, r):
        r["e_Nu"] = abs(r["Nu"] - self.ref["Nu"]) / self.ref["Nu"]
        r["e_perfil"] = np.abs(r["perfil"] - self.ref["perfil"]).max()
        r["error"] = max(r["e_Nu"], r["e_perfil"])

    def guardar_csv(self):
        columnas = ["etiqueta", "clave", "h", "h1", "h2", "z1", "z2", "z3", "cfl", "triangulos",
                    "pasos", "trabajo", "cpu", "tiempo", "t_fin", "estacionario", "Nu", "ruido",
                    "Nu_abajo", "Nu_arriba", "delta_Nu", "delta_tan", "z95", "e_Nu", "e_perfil",
                    "error"]
        with open(self.carpeta / "resumen.csv", "w", newline="", encoding="utf-8") as f:
            escritor = csv.DictWriter(f, columnas, extrasaction="ignore")
            escritor.writeheader()
            escritor.writerows(self.filas)

    def pedido(self, idx, etiqueta):
        return (*a_malla(idx, self.delta), etiqueta)

    def ejecutar(self):
        from dominio import sugerencia

        a = self.args
        print(f"Ra = {a.Ra:g}, tolerancia {a.tol:g}, {a.procesos} procesos")
        print("1. piloto con la malla sugerida")
        sug = sugerencia(a.Ra)
        piloto, = self.lote([(sug["cortes"], {k: sug[k] for k in ("h", "h1", "h2")}, 0.5,
                              "piloto")])
        self.delta = piloto["delta_Nu"]
        print(f"   delta medido = {self.delta:.4f} (sugerencia de la correlación: {sug['delta']:.4f})")

        actual = {k: 0 for k in NIVELES}
        # La verificación (la corrida más larga) se lanza primero y se recoge al final, para que
        # no frene las rondas: ocupa un proceso y las rondas usan los demás.
        verificacion = None
        if a.verificar_referencia:
            cortes, tamanos, cfl = a_malla(actual, self.delta)
            fina = {k: x / 2 for k, x in tamanos.items()}
            verificacion = self.lanzar(cortes, fina, cfl / 2)
            print("2. verificación de la referencia (h/2, cfl/2) lanzada aparte")

        # La referencia y los candidatos de la primera ronda solo dependen de delta: un lote.
        print("3. referencia y primera ronda")
        candidatos = self.candidatos(actual, set(), 1)
        filas = self.lote([self.pedido(actual, "referencia")]
                          + [self.pedido(c, e) for _, c, e in candidatos])
        self.ref = filas[0]
        for f in self.filas:       # recién ahora hay referencia
            self.medir_error(f)
            print(f"  {f['etiqueta']:<30} error {f['error']:.2e}")
        resultados = filas[1:]

        print("4. engrosamiento ávido")
        congelados, camino, ronda = set(), [("referencia", self.ref)], 1
        while True:
            pasaron = []
            for (k, cand, _), r in zip(candidatos, resultados):
                if r["error"] <= a.tol:
                    pasaron.append((k, cand, r))
                else:
                    congelados.add(k)
            if not pasaron:
                break
            nombre, elegido, r_el = min(pasaron, key=lambda x: x[2]["cpu"])
            if len(pasaron) > 1:
                comb = dict(actual, **{k: actual[k] + 1 for k, _, _ in pasaron})
                rc, = self.lote([self.pedido(comb, f"ronda {ronda}: combinación")])
                if rc["error"] <= a.tol and rc["cpu"] < r_el["cpu"]:
                    nombre, elegido, r_el = "+".join(k for k, _, _ in pasaron), comb, rc
            actual = elegido
            camino.append((nombre, r_el))
            print(f"   ronda {ronda}, aceptado: {nombre}")
            ronda += 1
            candidatos = self.candidatos(actual, congelados, ronda)
            if not candidatos:
                break
            resultados = self.lote([self.pedido(c, e) for _, c, e in candidatos])

        if verificacion is not None:
            print("5. esperando la verificación de la referencia")
            archivo, futuro = verificacion
            if futuro is not None:
                futuro.result()              # si falló, el error aparece aquí
            ver = self.registrar(archivo, "verificación (h/2, cfl/2)")
            print(f"   la referencia difiere de la malla con h/2 en {ver['error']:.2e} "
                  f"(tiene que ser bastante menor que tol = {a.tol:g})")
        self.pool.shutdown()
        self.cerrar(actual, camino)

    @staticmethod
    def candidatos(actual, congelados, ronda):
        """(parámetro, índices, etiqueta) de cada engrosamiento posible de un nivel."""
        lista = []
        for k in NIVELES:
            if k in congelados or actual[k] + 1 >= len(NIVELES[k]):
                continue
            cand = dict(actual, **{k: actual[k] + 1})
            lista.append((k, cand, f"ronda {ronda}: {k} -> {NIVELES[k][cand[k]]:g}"))
        return lista

    def cerrar(self, actual, camino):
        a = self.args
        final = camino[-1][1]
        v = {k: NIVELES[k][i] for k, i in actual.items()}
        print("\nmalla elegida:")
        print(f"  h = {final['h']:.5f} (delta/{v['n_capa']}), h' = {final['h1']:.5f}, "
              f"h'' = {final['h2']:.4f}")
        print(f"  cortes z1 = {final['z1']:.4f} ({final['z1'] / self.delta:.2f} delta), "
              f"z2 = {final['z2']:.4f} ({final['z2'] / self.delta:.2f} delta), z3 = {final['z3']:.4f}")
        print(f"  cfl = {final['cfl']:g}; {final['triangulos']} triángulos, {final['cpu']:.1f} s CPU "
              f"(referencia {self.ref['cpu']:.1f} s), error {final['error']:.2e}")
        with open(self.carpeta / "elegida.json", "w", encoding="utf-8") as f:
            json.dump({"Ra": a.Ra, "tol": a.tol, "delta": self.delta, "niveles": v,
                       "cortes": [final["z1"], final["z2"], final["z3"]],
                       "tamanos": {k: final[k] for k in ("h", "h1", "h2")},
                       "cpu": final["cpu"], "cpu_referencia": self.ref["cpu"],
                       "error": final["error"], "camino": [n for n, _ in camino]},
                      f, indent=1, ensure_ascii=False)
        self.dibujar(camino)

    def dibujar(self, camino):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        plt.rcParams.update({"font.size": 11, "axes.spines.top": False,
                             "axes.spines.right": False})
        a = self.args
        filas = [f for f in self.filas if f["etiqueta"] != "referencia"
                 and not f["etiqueta"].startswith("verificación")]
        piso = 1e-5   # para poder dibujar en escala logarítmica
        t = np.array([f["cpu"] for f in filas])
        e = np.maximum([f["error"] for f in filas], piso)

        fig, (ax, bx) = plt.subplots(1, 2, figsize=(13, 5.2), constrained_layout=True,
                                     gridspec_kw={"width_ratios": [1.5, 1]})
        ax.scatter(t, e, s=25, color="0.65", label="corridas", zorder=2)
        # frente de Pareto: ninguna corrida más barata tiene menos error
        frente, mejor = [], np.inf
        for i in np.argsort(t):
            if e[i] < mejor:
                frente.append(i)
                mejor = e[i]
        ax.step(t[frente], e[frente], where="post", color="#A82E5F", lw=1.5,
                label="frente de Pareto", zorder=3)
        ct = [r["cpu"] for _, r in camino[1:]]
        ce = [max(r["error"], piso) for _, r in camino[1:]]
        ax.plot(ct, ce, "o-", color="#2B0B57", lw=1.5, ms=6, label="camino aceptado", zorder=4)
        for n, (x, y) in enumerate(zip(ct, ce), 1):
            ax.annotate(str(n), (x, y), textcoords="offset points", xytext=(5, 5), fontsize=9)
        ax.plot(ct[-1:], ce[-1:], "*", color="#F98E09", ms=18, zorder=5, label="elegida")
        ax.axhline(a.tol, color="#F98E09", ls="--", lw=1.5, label=f"tolerancia {a.tol:g}")
        ax.axvline(self.ref["cpu"], color="0.3", ls=":", lw=1.2, label="costo de la referencia")
        ax.set(xscale="log", yscale="log", xlabel="tiempo de CPU [s]",
               ylabel="error contra la referencia", title=f"(a) costo y error, Ra = {a.Ra:g}")
        ax.legend(frameon=False, fontsize=9, loc="lower left")

        elegida = camino[-1][1]
        piloto = next(f for f in self.filas if f["etiqueta"] == "piloto")
        z = self.ref["z"]
        bx.plot(self.ref["perfil"], z, color="#2B0B57", lw=2.5, label="referencia")
        bx.plot(elegida["perfil"], z, "--", color="#F98E09", lw=2, label="elegida")
        bx.plot(piloto["perfil"], z, ":", color="#A82E5F", lw=2, label="piloto (sugerencia)")
        bx.axhline(self.delta, color="0.5", lw=1, label=rf"$\delta$ = {self.delta:.3f}")
        bx.set(xlabel=r"$\bar\theta$", ylabel="$z/H$", ylim=(0, min(4 * self.delta, 0.5)),
               title="(b) perfil cerca de la pared caliente")
        bx.legend(frameon=False, fontsize=9)
        Path("figuras").mkdir(exist_ok=True)
        fig.savefig(f"figuras/estudio_malla_Ra{a.Ra:g}.png", dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--Ra", type=float, default=100.0)
    p.add_argument("--tol", type=float, default=0.01, help="error máximo aceptado (relativo)")
    p.add_argument("--t-final", type=float, default=100.0)
    p.add_argument("--t-promedio", type=float, default=None,
                   help="si se da, promedia desde ahí en vez de parar al llegar al estado estacionario")
    p.add_argument("--verificar-referencia", action="store_true")
    p.add_argument("--procesos", type=int, default=6, help="corridas simultáneas")
    Estudio(p.parse_args()).ejecutar()
