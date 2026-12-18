#!/bin/bash
# Continuación desde la rama de 4 plumas: parte del estado final de ra700_quiebre (estacionario,
# 4 plumas, t = 400) y sube sin ruido. Pregunta: ¿esa rama sigue estacionaria más allá de 775?
# Antes se debe crear estados/ra700_quiebre.npz con estado_desde_h5.py (ver su docstring).
# Uso, desde la carpeta del laboratorio: bash corridas/rama4.sh
source ~/miniconda3/etc/profile.d/conda.sh
conda activate fenicsx
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
mkdir -p logs
python cadena.py --Ra 850 1000 1150 1300 1450 --desde estados/ra700_quiebre.npz \
    --sufijo _rama4 --t-final 200 --tol 1e-4 2>&1 | grep --line-buffered -v Info > logs/rama4.log
cat logs/rama4.log
