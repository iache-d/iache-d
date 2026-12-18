#!/bin/bash
# Rama de bajada desde 4 plumas (03-nov): parte del estado estacionario de Ra = 1000 de la rama de
# 4 plumas y baja sin ruido. Pregunta: ¿hasta qué Ra se sostienen las 4 plumas? Cierra el lazo de
# histéresis con la subida (rama4.sh). Al final mueve los campos sin pisar nada (mv -n).
# Uso, desde la carpeta del laboratorio: bash corridas/bajada4.sh
source ~/miniconda3/etc/profile.d/conda.sh
conda activate fenicsx
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
mkdir -p logs campos/cadena_bajada_desde_1000
python cadena.py --Ra-bajada 850 700 550 400 300 --desde estados/ra1000_subida_rama4.npz \
    --sufijo _rama4 --t-final 200 --tol 1e-4 2>&1 | grep --line-buffered -v Info > logs/bajada4.log
mv -n campos/*_bajada_rama4.* campos/cadena_bajada_desde_1000/
cat logs/bajada4.log
