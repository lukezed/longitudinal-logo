#!/bin/sh
# Renders the arXiv version and packs its LaTeX source: paper/arxiv.pdf and paper/arxiv.tar.gz
set -e
cd "$(dirname "$0")"
quarto render paper.qmd --to pdf --output arxiv.pdf
tmp=$(mktemp -d)
sed 's#{\.\./figures/#{#' paper.tex > "$tmp/paper.tex"
for f in $(grep -o '{fig_[a-z_]*\.pdf}' "$tmp/paper.tex" | tr -d '{}'); do cp "../figures/$f" "$tmp"; done
# The source must compile on its own.
(cd "$tmp" && for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error paper.tex > /dev/null; done
 rm -f paper.pdf paper.aux paper.log paper.out)
tar -czf arxiv.tar.gz -C "$tmp" .
rm -r "$tmp" paper.tex
