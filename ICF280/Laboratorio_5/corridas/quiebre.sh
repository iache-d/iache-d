#!/bin/bash
# Búsqueda del Ra de quiebre (estacionario / oscilante): 6 corridas en paralelo, 1 hilo cada una.
# Uso, desde la carpeta del laboratorio: bash corridas/quiebre.sh
source ~/miniconda3/etc/profile.d/conda.sh
conda activate fenicsx
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p logs
for R in 550 625 700 775 850 925; do
    python visualizar.py --Ra "$R" --h2 0.015 --inicial ruido --t-final 400 --cada-foto 1 \
        --nombre _quiebre > "logs/quiebre_$R.log" 2>&1 &
done
wait
tail -qn1 logs/quiebre_*.log
