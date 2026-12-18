#!/bin/bash
# Serie no-slip: Darcy-Brinkman con Da = 1e-3, paredes adherentes, Ra 50 a 1200.
# Mismo protocolo que la serie desde ruido de free-slip: ruido inicial (semilla 0, A = 1e-3), malla
# receta B (h'' = 0.015), parada a 1e-4, t_final 200. Corridas independientes, una por proceso
# (distribuir tareas). Campos en campos/brinkman_noslip/.
# Uso, desde la carpeta del laboratorio: bash corridas/brinkman_serie.sh
source ~/miniconda3/etc/profile.d/conda.sh
conda activate fenicsx
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
mkdir -p logs
for R in 50 100 300 600 900 1200; do
    python brinkman.py --Ra "$R" --Da 1e-3 --pared adherente --h2 0.015 --inicial ruido \
        --t-final 200 --tol 1e-4 --cada-foto 1 --carpeta campos/brinkman_noslip \
        2>&1 | grep --line-buffered -v Info > "logs/brinkman_noslip_$R.log" &
done
wait
tail -qn2 logs/brinkman_noslip_*.log
