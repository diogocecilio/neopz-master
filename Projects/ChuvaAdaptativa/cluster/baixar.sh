#!/bin/bash
# baixar.sh (no PC): baixa as rodadas do ChuvaAdaptativa do fermi ($DATA/chuva_adaptativa ->
# ~/projects/runs/chuva_adaptativa/fermi; pede a senha uma vez). Pode rodar com os jobs em curso (as pastas sem o arquivo
# fim estao incompletas).
set -euo pipefail
DEST="${DEST:-$HOME/projects/runs/chuva_adaptativa/fermi}"
ORIGEM="${ORIGEM:-diogo@fermi.cesup.ufrgs.br:/mnt/data/diogo/chuva_adaptativa/}"
mkdir -p "$DEST"
rsync -avz "$ORIGEM" "$DEST/" || { rc=$?; [ "$rc" = 23 ] || [ "$rc" = 24 ] || exit "$rc"; }
n=$(ls "$DEST"/*/fim 2> /dev/null | wc -l)
echo "baixado em $DEST: $n casos terminados"
