# Schrödinger JACS TYK2 Benchmark — RustFEP Closed-Loop vs. Uniform GROMACS vs. FEP+ 21-4

Controlled head-to-head benchmark on the 4-ligand, 5-edge double-triangle cluster (`ejm_44`, `ejm_42`, `ejm_55`, `ejm_54`; 2 closed thermodynamic cycles, `3.11 kcal/mol` experimental dynamic range) from [`schrodinger/public_binding_free_energy_benchmark`](https://github.com/schrodinger/public_binding_free_energy_benchmark).

* **Force field & setup:** AMBER99SB-ILDN (TYK2) + GAFF2/AM1-BCC (`acpype`) + PMX hybrid topologies + TIP3P + 0.15 M NaCl + Gapsys soft-core in GROMACS 2024.4.
* **Arm A (Baseline):** Standard uniform 20-window GROMACS (500 ps/window).
* **Arm B (RustFEP Closed-Loop):** Coarse 8-window × 50 ps pilot → Controller #1 Fisher–Rao optimal non-uniform $\lambda$-schedule → Controller #2 adaptive early stopping & bottleneck extension (`150 ps` chunks up to `500 ps`).

## Edge-Level ΔΔG Comparison (kcal/mol)

| Edge | Exp ΔΔG | FEP+ 21-4 | Uniform 20-win (MD ns / win) | RustFEP Adaptive (MD ns / win) | MD Savings |
|---|---:|---:|---:|---:|---:|
| `ejm_44_to_ejm_42` | -2.36 | -3.60 | -3.31 ± 0.08 (20.0 ns / 20w) | -3.57 ± 0.17 (9.6 ns / 7w) | **52.0%** |
| `ejm_44_to_ejm_55` | -1.79 | -3.73 | -2.75 ± 0.14 (20.0 ns / 20w) | -3.46 ± 0.21 (9.9 ns / 8w) | **50.5%** |
| `ejm_42_to_ejm_54` | -0.75 | -0.44 | -1.13 ± 0.09 (20.0 ns / 20w) | +0.46 ± 0.14 (8.7 ns / 7w) | **56.5%** |
| `ejm_42_to_ejm_55` | +0.57 | -0.59 | -0.23 ± 0.06 (20.0 ns / 20w) | +0.91 ± 0.14 (6.6 ns / 6w) | **67.0%** |
| `ejm_55_to_ejm_54` | -1.32 | -0.03 | +0.07 ± 0.09 (20.0 ns / 20w) | -0.55 ± 0.15 (8.3 ns / 7w) | **58.5%** |

## Aggregate Accuracy & GPU Efficiency

| Method | Edge RMSE vs Exp | Edge MUE vs Exp | Total MD (ns) | Wall-Clock GPU Hours | Savings vs Uniform |
|---|---:|---:|---:|---:|---:|
| Schrödinger FEP+ 21-4 (ref) | 1.29 kcal/mol | 1.19 kcal/mol | — | — | — |
| Uniform 20-win GROMACS | 0.95 kcal/mol | 0.90 kcal/mol | 100.0 ns | 27.30 h | baseline |
| **RustFEP Closed-Loop** | **1.13 kcal/mol** | **1.04 kcal/mol** | **43.1 ns** | **12.77 h** | **56.9% MD / 53.2% GPU-h** |

* **RustFEP vs. Uniform 20-win agreement:** RMSE = `0.98 kcal/mol`, MUE = `0.87 kcal/mol`, Pearson r = `0.886`.

## Per-Ligand Weighted MLE ΔG & Cycle Closure (RustFEP Closed-Loop)

| Ligand | Exp ΔG | FEP+ 21-4 | Pred MLE ΔG ± σ (kcal/mol) | Error vs Exp |
|---|---:|---:|---:|---:|
| `ejm_42` | -9.78 | -9.95 | -9.78 ± 0.06 | -0.00 |
| `ejm_44` | -7.42 | -6.48 | -5.93 ± 0.10 | +1.49 |
| `ejm_54` | -10.53 | -10.38 | -9.41 ± 0.08 | +1.12 |
| `ejm_55` | -9.21 | -10.34 | -8.96 ± 0.07 | +0.25 |

* **Ligand RMSE vs Exp:** `0.94 kcal/mol` | **MUE:** `0.72 kcal/mol` | **Pearson r:** `0.933`

**Thermodynamic Cycle Closures:**

- `[CLOSED]` `ejm_44 -> ejm_55 -> ejm_42 -> ejm_44`: error = `-0.800 ± 0.300 kcal/mol` (z = `-2.67`)
- `[CLOSED]` `ejm_55 -> ejm_54 -> ejm_42 -> ejm_55`: error = `-0.102 ± 0.243 kcal/mol` (z = `-0.42`)

## Per-Ligand Weighted MLE ΔG & Cycle Closure (Uniform 20-win GROMACS)

| Ligand | Exp ΔG | FEP+ 21-4 | Pred MLE ΔG ± σ (kcal/mol) | Error vs Exp |
|---|---:|---:|---:|---:|
| `ejm_42` | -9.78 | -9.95 | -9.78 ± 0.03 | -0.00 |
| `ejm_44` | -7.42 | -6.48 | -6.71 ± 0.06 | +0.71 |
| `ejm_54` | -10.53 | -10.38 | -10.49 ± 0.05 | +0.04 |
| `ejm_55` | -9.21 | -10.34 | -10.10 ± 0.04 | -0.89 |

* **Ligand RMSE vs Exp:** `0.57 kcal/mol` | **MUE:** `0.41 kcal/mol` | **Pearson r:** `0.942`

**Thermodynamic Cycle Closures:**

- `[CLOSED]` `ejm_55 -> ejm_54 -> ejm_42 -> ejm_55`: error = `+0.971 ± 0.139 kcal/mol` (z = `+7.01`)
- `[CLOSED]` `ejm_44 -> ejm_55 -> ejm_42 -> ejm_44`: error = `+0.796 ± 0.174 kcal/mol` (z = `+4.57`)
