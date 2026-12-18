#!/bin/bash
# Salto grande en Ra (03-nov): desde el estado final de Ra = 300 de la cadena
# sin ruido (1 pluma) directo a 700, para que el estado heredado se desarme y el sistema elija sus
# plumas. Solo 700: se sigue subiendo (desde estados/ra700_subida_salto.npz)
# si llega al estacionario. Al final mueve los campos a su subcarpeta.
# Uso, desde la carpeta del laboratorio: bash corridas/salto.sh
source ~/miniconda3/etc/profile.d/conda.sh
conda activate fenicsx
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
mkdir -p logs campos/cadena_salto_300_700
python cadena.py --Ra 700 --desde estados/ra300_subida.npz \
    --sufijo _salto --t-final 200 --tol 1e-4 2>&1 | grep --line-buffered -v Info > logs/salto.log
mv -n campos/*_subida_salto.* campos/cadena_salto_300_700/
cat logs/salto.log
