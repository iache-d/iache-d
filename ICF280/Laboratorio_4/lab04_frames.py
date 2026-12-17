"""Lab 04: convierte los campos de vorticidad en frames PNG y despues en video.

Va SEPARADO del solver a proposito. La corrida cara pasa una sola vez; si el
colormap, los niveles, el recorte o los cuadros por segundo no quedan bien, se
vuelve a renderizar sin recalcular nada.

Lee out_lab04/campos_npy/ (numpy puro, sin h5py ni la API de XDMF) y escribe
frames/frame_0000.png ...

Uso (requiere dolfinx 0.10 o posterior):

    python lab04_frames.py                      # todos los frames + el video
    python lab04_frames.py --solo-uno 40        # un frame suelto, para calibrar
    python lab04_frames.py --formato gif
    python lab04_frames.py --nivel 8 --sin-video

El video se arma con ffmpeg para MP4 o con Pillow para GIF.
"""

import argparse
import subprocess
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation

DATOS = Path("out_lab04/campos_npy")
FRAMES = Path("frames")
SALIDA = Path("out_lab04")


def cargar(dt_salida):
    """La malla una vez, y la lista de campos con sus instantes.

    tiempos.npy lo escribe el solver al terminar. Mientras la corrida esta en
    curso no existe todavia, y ahi los instantes se reconstruyen como
    k * dt_salida. Usar el indice del frame como tiempo etiquetaria mal.
    """
    if not (DATOS / "malla.npz").exists():
        raise SystemExit(f"no encuentro {DATOS}/malla.npz. Corre primero lab04_chorin.py")
    m = np.load(DATOS / "malla.npz")
    archivos = sorted(DATOS.glob("omega_*.npy"))
    if (DATOS / "tiempos.npy").exists():
        tiempos = np.load(DATOS / "tiempos.npy")
        n = min(len(archivos), len(tiempos))
        return m, archivos[:n], tiempos[:n]
    print(f"tiempos.npy no existe (corrida en curso): se reconstruye con "
          f"dt_salida = {dt_salida}")
    return m, archivos, dt_salida * np.arange(len(archivos), dtype=float)


def nivel_automatico(archivos, coords, x_desde=0.5, cuantil=98.0, muestras=12):
    """El limite del colormap, del cuantil de |omega| SOLO en la estela.

    Tiene que ser FIJO para toda la animacion: si cada frame se autoescala, el
    video parpadea y no se pueden comparar dos instantes.

    Y se calcula sobre los nodos con x > x_desde, o sea la estela, y no sobre
    todo el dominio. Si se toma todo, el cuantil lo domina la capa limite del
    borde de ataque, donde la vorticidad es un orden de magnitud mas grande y
    ocupa poquisimos nodos. Con ese nivel la estela sale blanca, que es
    justamente lo que se quiere mostrar.
    """
    sel = coords[:, 0] > x_desde
    idx = np.linspace(len(archivos)//3, len(archivos)-1, muestras).astype(int)
    vals = [np.percentile(np.abs(np.load(archivos[i])[sel]), cuantil)
            for i in sorted(set(idx))]
    return float(np.median(vals))


def dibujar(ax, tri, w, m, t, nivel, recorte):
    ax.clear()
    ax.tripcolor(tri, w, cmap="RdBu_r", vmin=-nivel, vmax=nivel, shading="gouraud")
    ax.fill(m["contorno"][:, 0], m["contorno"][:, 1],
            fc="0.15", ec="k", lw=0.8, zorder=5)

    # El enunciado pide que se vean la altura y el angulo, asi que van rotulados
    # en cada frame y no solo en la figura de la geometria. Los dos van a la
    # IZQUIERDA del ala, aguas arriba, que es la unica zona del recorte donde no
    # pasa nada: encima del perfil se pisaban con el campo y no se leian.
    alfa, alt = float(m["alfa"]), float(m["altura"])
    x_med = recorte[0] + 0.45
    ax.axhline(0.0, color="0.55", lw=0.7, ls="--", zorder=1)
    ax.annotate("", xy=(x_med, alt), xytext=(x_med, 0.0), zorder=6,
                arrowprops=dict(arrowstyle="<->", color="darkgreen", lw=1.5))
    ax.text(x_med + 0.10, alt/2 - 0.08, f"$h$ = {alt:.1f}$c$", color="darkgreen",
            fontsize=11, zorder=6)

    # La cuna del angulo, tambien aguas arriba: se dibuja la direccion de la
    # cuerda prolongada hacia atras desde el borde de ataque.
    ca, sa = np.cos(np.radians(alfa)), np.sin(np.radians(alfa))
    x_le = m["contorno"][:, 0].min()
    y_le = m["contorno"][m["contorno"][:, 0].argmin(), 1]
    largo = 1.15
    ax.plot([x_le, x_le - largo*ca], [y_le, y_le + largo*sa], color="crimson",
            lw=1.3, zorder=6)
    ax.plot([x_le, x_le - largo], [y_le, y_le], color="0.25", lw=1.0, ls=":", zorder=6)
    arco = np.radians(np.linspace(180.0, 180.0 - alfa, 40))
    ax.plot(x_le + 0.95*np.cos(arco), y_le + 0.95*np.sin(arco),
            color="crimson", lw=1.3, zorder=6)
    ax.text(x_le - 1.02, y_le + 0.16, rf"$\alpha$ = {alfa:.0f}$^\circ$",
            color="crimson", fontsize=12, ha="right", zorder=6)

    ax.text(0.015, 0.955, f"$t$ = {t:6.2f} $c/U$", transform=ax.transAxes,
            fontsize=12, family="monospace", va="top",
            bbox=dict(fc="white", ec="0.7", alpha=0.85, pad=0.3), zorder=7)
    ax.text(0.985, 0.955,
            f"NACA 0012   $Re$ = {float(m['re']):.0f}   "
            rf"$\alpha$ = {alfa:.0f}$^\circ$   $h$ = {alt:.1f}$c$",
            transform=ax.transAxes, fontsize=10, ha="right", va="top",
            bbox=dict(fc="white", ec="0.7", alpha=0.85, pad=0.3), zorder=7)

    ax.set_xlim(recorte[0], recorte[1])
    ax.set_ylim(recorte[2], recorte[3])
    ax.set_aspect("equal")
    ax.set_xlabel("$x/c$")
    ax.set_ylabel("$y/c$")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nivel", type=float, default=None,
                    help="limite del colormap de vorticidad; por omision automatico")
    ap.add_argument("--formato", choices=("mp4", "gif", "ambos"), default="ambos")
    ap.add_argument("--fps", type=int, default=20)
    ap.add_argument("--dpi", type=int, default=110)
    ap.add_argument("--solo-uno", type=int, default=None,
                    help="renderiza solo ese frame, para calibrar sin esperar")
    ap.add_argument("--sin-video", action="store_true")
    ap.add_argument("--recorte", type=float, nargs=4, default=None,
                    metavar=("X0", "X1", "Y0", "Y1"))
    ap.add_argument("--gif-cada", type=int, default=2,
                    help="usar un cuadro de cada N en el GIF")
    ap.add_argument("--gif-ancho", type=int, default=495, help="ancho del GIF en pixeles")
    ap.add_argument("--gif-colores", type=int, default=64, help="tamano de la paleta del GIF")
    ap.add_argument("--dt-salida", type=float, default=0.15,
                    help="solo se usa si tiempos.npy no existe todavia")
    args = ap.parse_args()

    m, archivos, tiempos = cargar(args.dt_salida)
    coords, tri_idx = m["coords"], m["tri"]
    tri = Triangulation(coords[:, 0], coords[:, 1], tri_idx)
    print(f"{len(archivos)} campos, malla de {len(coords)} nodos y {len(tri_idx)} triangulos")

    # El recorte por omision no es todo el dominio: la estela interesante vive
    # entre el ala y unas 10 cuerdas aguas abajo, y mas alla la malla se engrosa
    # a proposito para hacer de esponja. Mostrar hasta x = 20 desperdicia pixeles.
    recorte = args.recorte or (-2.0, 11.0, float(m["altura"]) - 2.6,
                               float(m["altura"]) + 2.6)
    nivel = (args.nivel if args.nivel is not None
             else nivel_automatico(archivos, coords))
    print(f"nivel del colormap: +-{nivel:.2f}   recorte: {recorte}")

    FRAMES.mkdir(parents=True, exist_ok=True)
    ancho = recorte[1] - recorte[0]
    alto = recorte[3] - recorte[2]
    fig, ax = plt.subplots(figsize=(9.0, 9.0 * alto / ancho + 0.9))

    if args.solo_uno is not None:
        k = args.solo_uno
        dibujar(ax, tri, np.load(archivos[k]), m, tiempos[k], nivel, recorte)
        fig.tight_layout()
        p = FRAMES / f"calibracion_{k:04d}.png"
        fig.savefig(p, dpi=args.dpi)
        print(f"escrito {p}")
        return

    for k, arch in enumerate(archivos):
        dibujar(ax, tri, np.load(arch), m, tiempos[k], nivel, recorte)
        fig.tight_layout()
        fig.savefig(FRAMES / f"frame_{k:04d}.png", dpi=args.dpi)
        if (k + 1) % 25 == 0 or k == len(archivos) - 1:
            print(f"   {k+1}/{len(archivos)} frames", flush=True)
    plt.close(fig)

    if args.sin_video:
        return

    if args.formato in ("mp4", "ambos"):
        mp4 = SALIDA / "lab04_naca.mp4"
        cmd = ["ffmpeg", "-y", "-framerate", str(args.fps),
               "-i", str(FRAMES / "frame_%04d.png"),
               "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2",   # ancho y alto pares, que H.264 exige
               "-pix_fmt", "yuv420p", "-crf", "18", str(mp4)]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode == 0:
            print(f"escrito {mp4}  ({mp4.stat().st_size/1e6:.1f} MB)")
        else:
            print("ffmpeg fallo:")
            print(r.stderr[-1500:])

    if args.formato in ("gif", "ambos"):
        from PIL import Image
        gif = SALIDA / "lab04_naca.gif"
        pngs = sorted(FRAMES.glob("frame_*.png"))[:len(archivos)]
        # El GIF va reducido (ancho, paleta y un cuadro de cada gif_cada): sin
        # eso pesa decenas de MB. Al saltar cuadros se alarga la duracion de
        # cada uno, asi que la animacion conserva la misma velocidad. Con un
        # campo cada 0.15 c/U y un periodo de ~1.5 c/U, gif_cada = 2 deja unos
        # 5 cuadros por ciclo de desprendimiento.
        ims = []
        for p in pngs[::args.gif_cada]:
            im = Image.open(p).convert("RGB")
            alto_gif = round(im.height * args.gif_ancho / im.width)
            im = im.resize((args.gif_ancho, alto_gif), Image.LANCZOS)
            ims.append(im.convert("P", palette=Image.ADAPTIVE, colors=args.gif_colores))
        ims[0].save(gif, save_all=True, append_images=ims[1:],
                    duration=int(1000 * args.gif_cada / args.fps), loop=0, optimize=True)
        print(f"escrito {gif}  ({gif.stat().st_size/1e6:.1f} MB)")


if __name__ == "__main__":
    main()
