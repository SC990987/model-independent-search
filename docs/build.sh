#!/bin/bash
# Builds docs/guide.pdf with the LaTeX of the host (the container has none). Temporary files stay in .cache.
cd "$(dirname "$(readlink -f "$0")")"; mkdir -p ../.cache/tex; for k in 1 2; do pdflatex -interaction=nonstopmode -halt-on-error -output-directory ../.cache/tex guide.tex > ../.cache/tex/log.txt || { grep -A5 '^!' ../.cache/tex/log.txt; exit 1; }; done; cp ../.cache/tex/guide.pdf guide.pdf; grep -cE 'Overfull|undefined' ../.cache/tex/log.txt; ls -la guide.pdf
