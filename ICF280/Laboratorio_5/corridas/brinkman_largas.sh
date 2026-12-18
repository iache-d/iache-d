#!/bin/bash
# Ra = 50 y 600 de la serie no-slip no se asentaron a t = 200: se repiten hasta t = 500 con el
# mismo protocolo (determinista: los primeros 200 coinciden y se sobrescriben con una serie más larga).
# Uso, desde la carpeta del laboratorio: bash corridas/brinkman_largas.sh
source ~/miniconda3/etc/profile.d/conda.sh
conda activate fenicsx
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
mkdir -p logs
for R in 50 600; do
    python brinkman.py --Ra "$R" --Da 1e-3 --pared adherente --h2 0.015 --inicial ruido \
        --t-final 500 --tol 1e-4 --cada-foto 1 --carpeta campos/brinkman_noslip \
        2>&1 | grep --line-buffered -v Info > "logs/brinkman_noslip_${R}_largo.log" &
done
wait
tail -qn2 logs/brinkman_noslip_*_largo.log
