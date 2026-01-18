#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

OUT1="/tmp/sim_results_run1"
OUT2="/tmp/sim_results_run2"

build_runner() {
  if [ -x "./sim_cpp/build/run_all" ]; then
    echo "./sim_cpp/build/run_all"
    return
  fi
  if [ -x "./sim_cpp/run_all" ]; then
    echo "./sim_cpp/run_all"
    return
  fi
  if command -v cmake >/dev/null 2>&1; then
    cmake -S sim_cpp -B sim_cpp/build -DCMAKE_BUILD_TYPE=Release
    cmake --build sim_cpp/build -j
    echo "./sim_cpp/build/run_all"
    return
  fi
  c++ -O3 -std=c++17 -pthread sim_cpp/run_all.cpp -o sim_cpp/run_all
  echo "./sim_cpp/run_all"
}

RUNNER="$(build_runner)"

run_once() {
  local out_dir="$1"
  rm -rf "$out_dir"
  mkdir -p "$out_dir"
  "$RUNNER" --out "$out_dir" --mc 30 --threads 0 --scale --scale-mc 10 --ablate --ablate-mc 10 --comm-sweep --comm-mc 30 >/dev/null
}

extract_summary_no_runtime() {
  local csv="$1"
  # Columns kept (drop runtime_ms, ctrl_calls, runtime_us_per_call):
  # scenario,method,seed,n_agents,completed,completion_time,min_distance,deadlock,collision,avg_speed,avg_dv,preempt_rate,proj_rate
  awk -F, 'NR==1{next} {print $1,$2,$3,$4,$5,$6,$7,$8,$9,$13,$14,$15,$16}' OFS=, "$csv" | sort
}

echo "[verify] Running twice (this may take a few minutes) ..."
run_once "$OUT1"
run_once "$OUT2"

echo "[verify] Checking determinism of non-runtime metrics ..."
diff -u <(extract_summary_no_runtime "$OUT1/summary.csv") <(extract_summary_no_runtime "$OUT2/summary.csv") >/dev/null
diff -u <(extract_summary_no_runtime "$OUT1/scaling_summary.csv") <(extract_summary_no_runtime "$OUT2/scaling_summary.csv") >/dev/null
diff -u <(sort "$OUT1/comm_sweep.csv") <(sort "$OUT2/comm_sweep.csv") >/dev/null

echo "[verify] OK: non-runtime metrics match exactly across runs."
echo "         (Wall-clock runtime columns are expected to vary with OS load/hardware.)"


