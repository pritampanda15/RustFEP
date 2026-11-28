# RustFEP Benchmarks

This directory holds reproducible benchmark suites, input subsets, and verified accuracy / GPU-efficiency results for **RustFEP**.

## 1. Schrödinger JACS TYK2 Head-to-Head Benchmark (`benchmarks/tyk2/`)
* **Full results & cycle closures:** [`benchmarks/tyk2/RESULTS.md`](tyk2/RESULTS.md) and [`benchmarks/tyk2/results_summary.json`](tyk2/results_summary.json)
* **Automated harness:** [`benchmarks/tyk2/run_tyk2_benchmark.py`](tyk2/run_tyk2_benchmark.py)
* **Headline result (5 edges, 2 closed thermodynamic cycles, 500 ps/win):**
  * **RustFEP Closed-Loop Adaptive** cut total MD from **`100.0 ns → 43.1 ns`** (`56.9%` savings) and real wall-clock GPU time from **`27.30 h → 12.77 h`** (**`53.2%` fewer GPU hours, `2.14×` faster**), achieving **`0.94 kcal/mol`** ligand RMSE (`r = 0.933`), **`1.13 kcal/mol`** edge RMSE (vs. Schrödinger FEP+ 21-4 `1.29 kcal/mol`), and tighter cycle closures (`-0.80` and `-0.10 kcal/mol`) than uniform 20-window GROMACS (`+0.80` and `+0.97 kcal/mol`).

## 2. `pymbar 4.0.3` Numerical Exactness & Analysis Speedup
```bash
cargo build --release
python3 scripts/cross_validate_pymbar.py
```
Verifies `0.0` to `4.44e-16 kcal/mol` agreement on MBAR $\Delta G$, `< 3.12e-17` on analytical asymptotic SE, and `20×–25×` end-to-end analysis speedup on 500k-frame / 127 MB GROMACS legs.
