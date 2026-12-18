#!/bin/bash
# Ra = 100 con Darcy-Brinkman: free-slip contra no-slip para dos Da, de a dos en paralelo.
# Uso, desde la carpeta del laboratorio: bash corridas/brinkman_Ra100.sh
source ~/miniconda3/etc/profile.d/conda.sh
conda activate fenicsx
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p logs
python brinkman.py --Ra 100 --Da 1e-2 --pared libre --h 0.03 > logs/brinkman_1e-2_libre.log 2>&1
python brinkman.py --Ra 100 --Da 1e-2 --pared adherente --h 0.03 > logs/brinkman_1e-2_adherente.log 2>&1 &
python brinkman.py --Ra 100 --Da 1e-3 --pared libre --h 0.015 > logs/brinkman_1e-3_libre.log 2>&1 &
wait
python brinkman.py --Ra 100 --Da 1e-3 --pared adherente --h 0.015 > logs/brinkman_1e-3_adherente.log 2>&1
tail -qn2 logs/brinkman_*.log
