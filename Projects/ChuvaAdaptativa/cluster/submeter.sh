#!/bin/bash
# submeter.sh [nos = 3]: submete <nos> jobs chuvaAd (o rah.sbatch do Rahardjo2007 com o executavel ChuvaAdaptativa, um no
# inteiro cada, PARALELO processos de THREADS threads), que dividem os casos de casos.txt. Com jobs de outra campanha
# rodando, os novos ficam na fila (PD) e comecam quando um no vagar (no maximo 4 rodando e 8 na fila por usuario). Sem
# jobs chuvaAd na fila, libera antes as travas dos casos que nao terminaram (jobs que morreram).
# Ambiente: SAIDA ($DATA/chuva_adaptativa), TEMPO (1-00:00:00), PARTICAO, PARALELO (4), THREADS (5), CASOS_ARQ (casos.txt)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
NOS="${1:-3}"
case "$NOS" in '' | *[!0-9]* | 0) echo "uso: $0 [numero de nos, padrao 3]" >&2; exit 2 ;; esac
export SAIDA="${SAIDA:-${DATA:-/mnt/data/${USER:-$(id -un)}}/chuva_adaptativa}"
export EXE="$PWD/bin/ChuvaAdaptativa" CASOS_ARQ="${CASOS_ARQ:-$PWD/casos.txt}" PARALELO="${PARALELO:-4}" THREADS="${THREADS:-5}"
[ -x "$EXE" ] || { echo "compile antes, no no de login: ./compilar.sh" >&2; exit 1; }
[ -e "$SAIDA/PARAR" ] && { echo "existe $SAIDA/PARAR: apague antes (rm $SAIDA/PARAR)" >&2; exit 1; }
mkdir -p logs "$SAIDA"
fila="$(squeue -h -u "${USER:-$(id -un)}" -n chuvaAd -o %i)" || { echo "o squeue nao respondeu: tente de novo" >&2; exit 1; }
if [ -z "$fila" ]; then
    n=0
    for d in "$SAIDA"/*/; do
        [ -d "$d" ] || continue
        d="${d%/}"
        [ -f "$d/.trava" ] || continue
        [ -f "$d/fim" ] || { rm -f "$d/.trava"; n=$((n + 1)); }
    done
    echo "sem jobs chuvaAd na fila: $n travas liberadas"
fi
for ((j = 1; j <= NOS; j++)); do
    # shellcheck disable=SC2086
    sbatch --export=ALL --job-name=chuvaAd ${TEMPO:+--time=$TEMPO} ${PARTICAO:+--partition=$PARTICAO} \
        ../../Rahardjo2007/cluster/rah.sbatch
done
echo "saida: $SAIDA  (acompanhar: SAIDA=$SAIDA CASOS_ARQ=$CASOS_ARQ ../../Rahardjo2007/cluster/rah.sbatch resumo)"
