#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
python3 plots/build_plots.py
python3 plots/build_large_scale.py
for pass in 1 2; do
    if ! pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error \
        -file-line-error -output-directory=build adp_families.tex \
        > "build/pass-${pass}.stdout" 2>&1; then
        cat "build/pass-${pass}.stdout" >&2
        exit 1
    fi
done
cp build/adp_families.pdf adp_families.pdf
printf 'Built %s/adp_families.pdf\n' "$PWD"
