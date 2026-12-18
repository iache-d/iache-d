#!/bin/bash
# Continuación en Ra con ruido sumado en cada paso, dos amplitudes en paralelo.
# Uso, desde la carpeta del laboratorio: bash corridas/cadena_ruido.sh
source ~/miniconda3/etc/profile.d/conda.sh
conda activate fenicsx
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
mkdir -p logs
for A in 1e-3 1e-2; do
    python cadena.py --Ra 50 100 300 600 900 1200 --ruido "$A" --sufijo "_r$A" --t-final 200 --tol 1e-4 \
        2>&1 | grep --line-buffered -v Info > "logs/cadena_r$A.log" &
done
wait
cat logs/cadena_r*.log
