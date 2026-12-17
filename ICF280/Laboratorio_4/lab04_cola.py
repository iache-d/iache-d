"""Lab 04: lanzar varias corridas del solver en paralelo y seguirlas desde un notebook.

Cada corrida va en su propio directorio con una copia de los .py (una foto del
codigo: editar un archivo despues no cambia una corrida en curso). La cola es
un script bash desprendido con setsid, asi que reiniciar el kernel o cerrar VS
Code no mata nada. Cada corrida deja un archivo "fin" con su codigo de salida.

Se corre de a pocas porque el solver usa un hilo y la CPU tiene 4 nucleos.
"""

import re
import subprocess
import sys
import time
from pathlib import Path

GUIONES = ("lab04_modelo.py", "lab04_chorin.py", "lab04_analisis.py",
           "lab04_frames.py")
PASO = re.compile(r"paso\s+(\d+)/(\d+)\s+t =\s+([\d.]+)")


class Cola:
    def __init__(self, base, corridas, aqui=None, a_la_vez=3):
        self.base = Path(base)
        self.corridas = dict(corridas)          # nombre -> argumentos del solver
        self.aqui = Path.cwd() if aqui is None else Path(aqui)
        self.py = sys.executable                # el python del kernel (env fenicsx)
        self.a_la_vez = a_la_vez
        self.guion = self.base / "cola.sh"

    # ---------------------------------------------------------------- estado
    def viva(self):
        # Ruta completa del script en el patron: asi dos colas en directorios
        # distintos no se confunden. Lista y no bash: si no, bash calza consigo.
        patron = "[b]ash " + re.escape(str(self.guion))
        return subprocess.run(["pgrep", "-f", patron], capture_output=True).returncode == 0

    def terminadas(self, nombres=None):
        nombres = list(self.corridas) if nombres is None else nombres
        return all((self.base / n / "fin").exists() for n in nombres)

    def estado(self, nom):
        d = self.base / nom
        if (d / "fin").exists():
            codigo = (d / "fin").read_text().strip()
            return "terminada" if codigo == "0" else f"FALLO (codigo {codigo}), ver produccion.log"
        log = d / "produccion.log"
        if not log.exists():
            return "en cola"
        marcas = PASO.findall(log.read_text())
        if not marcas:
            return "armando la malla"
        k, n, t = marcas[-1]
        return f"corriendo  {100*int(k)/int(n):3.0f} %   t = {float(t):5.1f}"

    def progreso(self):
        print(f"cola {'CORRIENDO' if self.viva() else 'detenida'}   ({time.strftime('%H:%M')})")
        for nom in self.corridas:
            print(f"   {nom:18s} {self.estado(nom)}")

    # ---------------------------------------------------------------- acciones
    def lanzar(self):
        if self.viva():
            print("ya hay una cola corriendo en este directorio; no lanzo otra")
            return
        if self.terminadas():
            print(f"todas las corridas ya terminaron. Para repetirlas, borra {self.base}")
            return
        self.base.mkdir(parents=True, exist_ok=True)
        lineas = ["#!/bin/bash", "export OMP_NUM_THREADS=1", f"MAX={self.a_la_vez}"]
        for nom, argumentos in self.corridas.items():
            d = self.base / nom
            if (d / "fin").exists() and (d / "fin").read_text().strip() == "0":
                continue                         # ya esta hecha: no se repite
            d.mkdir(exist_ok=True)
            for g in GUIONES:
                (d / g).write_bytes((self.aqui / g).read_bytes())
            for viejo in ("fin", "produccion.log"):
                (d / viejo).unlink(missing_ok=True)
            lineas.append(f'( cd "{d}" && "{self.py}" lab04_chorin.py {argumentos}'
                          f' -no_signal_handler > produccion.log 2>&1 < /dev/null;'
                          f' echo $? > fin ) &')
            lineas.append('while [ "$(jobs -rp | wc -l)" -ge $MAX ]; do wait -n; done')
        lineas.append("wait")
        self.guion.write_text("\n".join(lineas) + "\n")
        subprocess.run(["bash", "-c", f'setsid nohup bash "{self.guion}"'
                        f' > "{self.base}/cola.log" 2>&1 < /dev/null &'], check=True)
        for _ in range(50):                      # que ya se vea antes de volver
            if self.viva():
                break
            time.sleep(0.1)
        print(f"cola lanzada en {self.base}, {self.a_la_vez} a la vez")

    def esperar(self, nombres=None, cada=60):
        """Bloquea hasta que esas corridas terminen. Interrumpir el kernel no las mata."""
        from IPython.display import clear_output
        nombres = list(self.corridas) if nombres is None else nombres
        while not self.terminadas(nombres):
            if not self.viva():
                print("la cola no esta corriendo y faltan corridas. Revisa LANZAR.")
                break
            clear_output(wait=True)
            self.progreso()
            time.sleep(cada)
        clear_output(wait=True)
        self.progreso()
