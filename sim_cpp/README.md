## C++ Simulation Runner (Parallel)

This directory contains the C++ implementation of the simulation suite used in the manuscript.
It runs Monte Carlo seeds in parallel and generates all results needed for the manuscript.

### Build

From the repository root:

```bash
clang++ -O3 -std=c++17 -pthread sim_cpp/run_all.cpp -o sim_cpp/run_all
```

Alternatively (portable), using CMake:

```bash
cmake -S sim_cpp -B sim_cpp/build -DCMAKE_BUILD_TYPE=Release
cmake --build sim_cpp/build -j
```

### Run

If you built with the single-file `clang++` command:

```bash
./sim_cpp/run_all --out sim/results --mc 30 --threads 0 --scale --scale-mc 10 --ablate --ablate-mc 10
```

If you built with CMake:

```bash
./sim_cpp/build/run_all --out sim/results --mc 30 --threads 0 --scale --scale-mc 10 --ablate --ablate-mc 10
```

- `--threads 0` uses `std::thread::hardware_concurrency()`.
- The default method set includes: `vo` (projection), `orca` (ORCA-like LP + safety projection), `dmpc` (local replanning + safety projection), and `prollect`.
- You can disable ORCA with `--no-orca`.
- Communication robustness sweep (Bernoulli blackouts + fixed delay):

```bash
./sim_cpp/run_all --out sim/results --comm-sweep --comm-mc 30
```

### One-shot reproduction (recommended for reviewers)

From the repository root:

```bash
bash reproduce.sh
```

This rebuilds the simulator, regenerates all files under `sim/results/`, and recompiles `manuscript.pdf`.
Monte Carlo seeds are deterministic integers `0..mc-1`; CSV outputs are written in a deterministic order (sorted). Note: wall-clock runtime columns depend on hardware and OS load; safety/completion/disruption metrics are deterministic given the seeds and settings.

### Determinism check (non-runtime metrics)

To confirm that all non-runtime metrics are bitwise reproducible across repeated runs (on the same platform/toolchain):

```bash
bash verify_determinism.sh
```

### Outputs (written into `--out`)

**Tables (LaTeX):**
- `latex_tables.tex`: Main results tables for intersection, bottleneck, and random scenarios
- `latex_scaling_table.tex`: Scaling study results table
- `latex_ablation_table.tex`: Ablation study results table
- `latex_comm_sweep_table.tex`: Communication robustness sweep results table
- `latex_boxplots.tex`: Boxplot prepared blocks (optional)

**Plot Data (CSV for pgfplots):**
- `scaling_plot_data/*.csv`: Plot-ready aggregates for scaling curves (completion, runtime, disruption)
- `comm_plot_data/*.csv`: Plot-ready aggregates for communication impairment plots (dropout/delay sweeps)

**Raw Data:**
- `summary.csv`: Per-run metrics for all scenarios
- `scaling_summary.csv`: Per-run metrics for scaling study
- `ablation_summary.csv`: Per-run metrics for ablation study
- `comm_sweep.csv`: Per-run metrics for communication sweep
- `stats.json`: Aggregated quantiles and rates in JSON format

All CSV files are ready to use directly with `pgfplots` in LaTeX using `\addplot table` commands.


