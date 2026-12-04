#!/bin/sh
# Roda a verificacao e as 10 variantes do estudo (main.cpp, gVariantes), um processo por variante, NP em paralelo com
# PZ_THREADS threads de montagem cada, na pasta dada (padrao: resultados), e depois as figuras. Uso, na pasta de build:
#   SOLO=f50 NP=5 PZ_THREADS=3 sh roda_todos.sh <pasta>
# SOLO: f50 (o padrao), cdg ou coluvio (os residuais de Hong Kong); a chuva e 0,5 k_s do solo.
# (de o NP: num shell em segundo plano o nproc pode dar 1)
set -e
AQUI=$(cd "$(dirname "$0")" && pwd)
EXE="$AQUI/Rahardjo2007_formulation_tests"
OUT=${1:-resultados}
NP=${NP:-5}
SOLO=${SOLO:-f50}
export PZ_THREADS=${PZ_THREADS:-3} OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$OUT"
cd "$OUT"
if ! "$EXE" verificacao > verificacao.log 2>&1; then
    cat verificacao.log
    echo "a verificacao falhou: as variantes nao rodam"
    exit 1
fi
cat verificacao.log
"$EXE" lista | xargs -P "$NP" -I{} sh -c "'$EXE' variante={} solo=$SOLO > log_{}.txt 2>&1 || echo 'FALHOU: {}'"
python3 "$AQUI/figuras.py" . solo=$SOLO
