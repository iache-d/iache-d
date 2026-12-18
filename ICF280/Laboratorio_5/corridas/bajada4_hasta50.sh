#!/bin/bash
# Sigue la bajada de la rama de 4 plumas desde el estacionario de Ra = 300 (bajada4.sh) hasta 50,
# para ver dónde se fusionan las plumas y cerrar el lazo de histéresis.
# Uso, desde la carpeta del laboratorio: bash corridas/bajada4_hasta50.sh
source ~/miniconda3/etc/profile.d/conda.sh
conda activate fenicsx
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
mkdir -p logs campos/cadena_bajada_desde_1000
python cadena.py --Ra-bajada 200 150 100 50 --desde estados/ra300_bajada_rama4.npz \
    --sufijo _rama4 --t-final 200 --tol 1e-4 2>&1 | grep --line-buffered -v Info > logs/bajada4_hasta50.log
mv -n campos/*_bajada_rama4.* campos/cadena_bajada_desde_1000/
cat logs/bajada4_hasta50.log
