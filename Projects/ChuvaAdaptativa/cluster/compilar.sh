#!/bin/bash
# compilar.sh: compila so o ChuvaAdaptativa numa build e num bin proprios (build/ e bin/ desta pasta; a build do
# Rahardjo2007 fica intocada, mesmo com jobs rah2007 rodando), com o compilar.sh do SlopeRandomFieldRefinement/cluster
# (modulos, MKL sequencial, versao em bin/versao.txt). No no de login do fermi (a primeira vez leva uns 15 a 30 min):
#     ./compilar.sh
AQUI="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD="${BUILD:-$AQUI/build}" BIN="$AQUI/bin" ALVOS=ChuvaAdaptativa/ChuvaAdaptativa NOMES=chuvaAd \
    exec "$AQUI/../../SlopeRandomFieldRefinement/cluster/compilar.sh"
