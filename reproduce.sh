#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

echo "[reproduce] Cleaning sim/results ..."
rm -rf sim/results
mkdir -p sim/results

echo "[reproduce] Building C++ simulator (CMake, Release) ..."
RUNNER=""
if command -v cmake >/dev/null 2>&1; then
  cmake -S sim_cpp -B sim_cpp/build -DCMAKE_BUILD_TYPE=Release
  cmake --build sim_cpp/build -j
  RUNNER="./sim_cpp/build/run_all"
else
  echo "[reproduce] cmake not found; falling back to single-file compile ..."
  c++ -O3 -std=c++17 -pthread sim_cpp/run_all.cpp -o sim_cpp/run_all
  RUNNER="./sim_cpp/run_all"
fi

echo "[reproduce] Running Monte Carlo + scaling + ablation + comm sweep ..."
"$RUNNER" \
  --out sim/results \
  --mc 30 \
  --threads 0 \
  --scale --scale-mc 10 \
  --ablate --ablate-mc 10 \
  --comm-sweep --comm-mc 30

echo "[reproduce] Compiling manuscript.tex (pdflatex/bibtex) ..."
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex > /tmp/latex1.log 2>&1
bibtex manuscript > /tmp/bib.log 2>&1
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex > /tmp/latex2.log 2>&1
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex > /tmp/latex3.log 2>&1

echo "[reproduce] Done. Outputs:"
echo "  - manuscript.pdf"
echo "  - sim/results/latex_tables.tex"
echo "  - sim/results/latex_scaling_table.tex"
echo "  - sim/results/latex_ablation_table.tex"
echo "  - sim/results/comm_plot_data/*.csv"
echo "  - sim/results/scaling_plot_data/*.csv"


