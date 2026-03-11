#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

pdflatex -interaction=nonstopmode -halt-on-error Manuscript.tex
biber Manuscript
pdflatex -interaction=nonstopmode -halt-on-error Manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error Manuscript.tex
