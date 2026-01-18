# Prollect Manuscript: Reproducibility Guide

This document explains how to reproduce all results for the Prollect manuscript, including running simulations, compiling the LaTeX document, and verifying determinism.

## Overview

The project consists of:
- **C++ Simulator** (`sim_cpp/run_all.cpp`): Generates all numerical results and LaTeX tables
- **LaTeX Manuscript** (`manuscript.tex`): Main document with figures, tables, and bibliography
- **Reproduction Scripts**: Automated workflows for full reproduction and verification

## Prerequisites

- **C++17 compiler** (clang++ or g++ recommended)
- **CMake** (optional, for optimized builds)
- **LaTeX** with required packages:
  - IEEEtran document class
  - amsmath, amssymb, amsthm
  - tikz, pgfplots
  - algorithmic, algorithm
  - booktabs, subcaption
- **BibTeX** for bibliography processing

## Quick Start

To reproduce everything from scratch:

```bash
bash reproduce.sh
```

This will:
1. Clean old simulation results
2. Build the C++ simulator
3. Run all Monte Carlo simulations (30 seeds for main results, 10 for scaling/ablation)
4. Compile the LaTeX manuscript with full bibliography processing
5. Generate `manuscript.pdf` and all result files

---

## 1. Using the Simulation Program

The C++ simulator (`sim_cpp/run_all.cpp`) evaluates Prollect against baselines across three benchmark scenarios:
- **Scenario A**: 4-way intersection (symmetry stand-off)
- **Scenario B**: Bidirectional bottleneck (throughput under constraints)
- **Scenario C**: Random waypoint navigation (efficiency preservation)

### Building the Simulator

**Option 1: Using CMake (recommended for Release builds)**

```bash
cmake -S sim_cpp -B sim_cpp/build -DCMAKE_BUILD_TYPE=Release
cmake --build sim_cpp/build -j
./sim_cpp/build/run_all  # executable location
```

**Option 2: Direct compilation**

```bash
c++ -O3 -std=c++17 -pthread sim_cpp/run_all.cpp -o sim_cpp/run_all
./sim_cpp/run_all  # executable location
```

### Running Simulations

**Basic usage (main Monte Carlo runs only):**

```bash
./sim_cpp/build/run_all --out sim/results --mc 30 --threads 0
```

**Full reproduction (all studies):**

```bash
./sim_cpp/build/run_all \
  --out sim/results \
  --mc 30 \
  --threads 0 \
  --scale --scale-mc 10 \
  --ablate --ablate-mc 10 \
  --comm-sweep --comm-mc 30
```

### Command-Line Options

- `--out DIR`: Output directory for results (default: `sim/results`)
- `--mc N`: Number of Monte Carlo seeds for main runs (default: 30)
- `--threads N`: Number of parallel threads (0 = auto-detect CPU cores)
- `--scale`: Enable scaling study (varying number of agents)
- `--scale-mc N`: Monte Carlo seeds for scaling study (default: 10)
- `--ablate`: Enable ablation study (preemption and frozen multiplier effects)
- `--ablate-mc N`: Monte Carlo seeds for ablation study (default: 10)
- `--comm-sweep`: Enable communication impairment sweep (blackout probability and delay)
- `--comm-mc N`: Monte Carlo seeds for communication sweep (default: 30)
- `--scenarios s1 s2 ...`: Select specific scenarios (e.g., `intersection bottleneck random`)
- `--include-orca|--no-orca`: Include/exclude ORCA baseline
- `-h, --help`: Show usage information

### Output Files

The simulator generates:

- **LaTeX tables**:
  - `sim/results/latex_tables.tex` - Main results (Table II, III, IV)
  - `sim/results/latex_scaling_table.tex` - Scaling study (Table VI)
  - `sim/results/latex_ablation_table.tex` - Ablation study (Table V)
  - `sim/results/latex_comm_sweep_table.tex` - Communication sweep tables

- **Plot data (CSV for pgfplots)**:
  - `sim/results/scaling_plot_data/*.csv` - Completion vs. N curves (Figure 4)
  - `sim/results/comm_plot_data/*.csv` - Communication impairment curves (Figure 2)

- **Raw data**:
  - `sim/results/summary.csv` - Complete results for all runs
  - `sim/results/scaling_summary.csv` - Scaling study results
  - `sim/results/comm_sweep.csv` - Communication sweep results
  - `sim/results/stats.json` - Aggregated statistics

---

## 2. Compiling the LaTeX Manuscript

The manuscript (`manuscript.tex`) requires the simulation results to be generated first (or uses placeholder tables if missing).

### Using Makefile (Recommended)

```bash
make              # Compile manuscript.pdf
make clean        # Remove auxiliary files (keep PDF)
make distclean    # Remove all generated files including PDF
make watch        # Continuously recompile on file changes (requires fswatch/inotify-tools)
make help         # Show help message
```

### Manual Compilation

Full bibliography processing requires three passes:

```bash
# Pass 1: Initial LaTeX compilation
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex

# Pass 2: Process bibliography
bibtex manuscript

# Pass 3-4: Resolve cross-references
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The final PDF will be `manuscript.pdf`.

### Dependencies

The manuscript depends on:
- `manuscript.tex` - Main document
- `references.bib` - Bibliography
- `sim/results/latex_tables.tex` - Generated by simulator (optional, will show warning if missing)

---

## 3. Using `reproduce.sh`

The `reproduce.sh` script automates the entire reproduction workflow:

```bash
bash reproduce.sh
```

**What it does:**

1. **Cleans old results**: Removes `sim/results/` directory and recreates it
2. **Builds simulator**: Uses CMake if available, otherwise falls back to direct compilation
3. **Runs all simulations**:
   - Main Monte Carlo: 30 seeds
   - Scaling study: 10 seeds
   - Ablation study: 10 seeds
   - Communication sweep: 30 seeds
4. **Compiles manuscript**: Full `pdflatex → bibtex → pdflatex ×2` pipeline
5. **Reports outputs**: Lists all generated files

**Output summary:**

```
✓ manuscript.pdf
✓ sim/results/latex_tables.tex
✓ sim/results/latex_scaling_table.tex
✓ sim/results/latex_ablation_table.tex
✓ sim/results/comm_plot_data/*.csv
✓ sim/results/scaling_plot_data/*.csv
```

**Typical runtime:** 5-15 minutes depending on CPU cores and hardware.

---

## 4. Using `verify_determinism.sh`

The `verify_determinism.sh` script verifies that the simulator is **deterministic** (produces identical results across runs with the same parameters).

```bash
bash verify_determinism.sh
```

**What it does:**

1. **Builds simulator** (if needed)
2. **Runs simulation twice** with identical parameters
3. **Compares results**:
   - Excludes runtime metrics (`runtime_ms`, `ctrl_calls`, `runtime_us_per_call`) which can vary with system load
   - Compares all other metrics (completion rates, distances, velocities, etc.)
4. **Verifies exact match**: Uses `diff` to ensure non-runtime metrics are identical

**Expected output:**

```
[verify] Running twice (this may take a few minutes) ...
[verify] Checking determinism of non-runtime metrics ...
[verify] OK: non-runtime metrics match exactly across runs.
         (Wall-clock runtime columns are expected to vary with OS load/hardware.)
```

**Why this matters:**

- Ensures reproducibility: Same inputs always produce same outputs
- Validates fixed random seeds: The simulator uses deterministic RNG
- Catches non-deterministic bugs: If results differ, there's a problem

**When to run:**

- After code modifications to verify no regressions
- Before submitting results to ensure reproducibility
- When debugging unexpected behavior

---

## Troubleshooting

### Simulation Issues

**Error: "sim/results/latex_tables.tex not found"**
- Solution: Run the simulator first or use `reproduce.sh`

**Simulator build fails**
- Check C++17 support: `c++ --version` (should be clang++ 6+ or g++ 7+)
- Try direct compilation instead of CMake

**Out of memory during parallel runs**
- Reduce `--threads` count or set `--threads 1` for serial execution

### LaTeX Compilation Issues

**Undefined citations**
- Ensure `references.bib` is present and properly formatted
- Run `bibtex manuscript` and recompile

**Missing figures/tables**
- Generate simulation results first: `bash reproduce.sh`

**Overfull hbox warnings**
- These are usually benign; check PDF output to verify formatting

### Determinism Verification Fails

**Non-matching results across runs**
- Check for uninitialized variables or non-deterministic operations
- Verify random number generator uses fixed seeds
- Review recent code changes for race conditions

---

## File Structure

```
.
├── manuscript.tex              # Main LaTeX document
├── references.bib              # Bibliography
├── Makefile                    # LaTeX compilation rules
├── reproduce.sh                # Full reproduction script
├── verify_determinism.sh       # Determinism verification script
├── sim_cpp/
│   ├── run_all.cpp            # C++ simulator (main program)
│   ├── CMakeLists.txt         # CMake build configuration
│   └── README.md              # Simulator-specific documentation
└── sim/
    └── results/               # Generated results (created by simulator)
        ├── latex_tables.tex
        ├── latex_scaling_table.tex
        ├── latex_ablation_table.tex
        ├── summary.csv
        ├── scaling_summary.csv
        └── comm_sweep.csv
```

---

## Citation and Reproducibility

For complete reproducibility, use:
- **Fixed random seeds**: The simulator uses deterministic seeding
- **Same compiler flags**: `-O3 -std=c++17 -pthread` (Release mode)
- **Same system time resolution**: Results are deterministic but may vary slightly with floating-point precision on different architectures

All results in the manuscript were generated using this exact workflow.
