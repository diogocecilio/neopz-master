#!/bin/sh
# Refaz as tabelas (tabelas.py, a partir dos CSV de ../resultados*, ../retencao) e compila o relatorio.
# As figuras vem prontas: ../resultados*/figs (do ../figuras.py, que o roda_todos.sh chama), ../retencao/curvas_livro.pdf
# (do ../retencao/curvas_livro.py) e a do problema, copiada do artigo.
# Uso: sh gera.sh
set -e
cd "$(dirname "$0")"
python3 tabelas.py > /dev/null
mkdir -p figs
cp "$HOME/Dropbox/UnsaturatedSoil/paper/figs/problema.pdf" figs/problema.pdf
# ate as referencias cruzadas assentarem (2 passadas nem sempre bastam), no maximo 4
for i in 1 2 3 4; do
    if ! pdflatex -interaction=nonstopmode -halt-on-error relatorio_formulacao.tex > /dev/null; then
        grep -A5 "^!" relatorio_formulacao.log
        exit 1
    fi
    [ "$i" -ge 2 ] && ! grep -q "Rerun to get cross-references right" relatorio_formulacao.log && break
done
rm -f relatorio_formulacao.aux relatorio_formulacao.out
echo "$(pwd)/relatorio_formulacao.pdf"
