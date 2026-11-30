#!/bin/bash
# gera.sh: refaz o relatorio do ChuvaAdaptativa (relatorio_chuva_adaptativa.tex): figuras, tabelas e numeros
# (gera_figuras.py, com os pilotos de ~/projects/runs/chuva_adaptativa/piloto e, se houver, a campanha do fermi em
# .../fermi) e o LaTeX em duas passadas. A capa leva a data e o commit
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
python3 -I gera_figuras.py
v="$(date +%d/%m/%Y), commit $(git rev-parse --short HEAD)$(git diff --quiet HEAD -- .. ':!relatorio/relatorio_chuva_adaptativa.pdf' 2>/dev/null && [ -z "$(git ls-files --others --exclude-standard ..)" ] || echo +)"
for i in 1 2; do pdflatex -interaction=nonstopmode "\\def\\versao{$v}\\input{relatorio_chuva_adaptativa.tex}" > /dev/null || true; done
grep -E "^!|undefined" relatorio_chuva_adaptativa.log | head -20 || true
rm -f relatorio_chuva_adaptativa.{aux,log,out,toc}
echo "pronto: relatorio_chuva_adaptativa.pdf ($(pdfinfo relatorio_chuva_adaptativa.pdf | awk '/Pages/ {print $2}') p.)"
