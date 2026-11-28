# RustFEP

**An ultra-fast Rust alchemical free-energy (FEP) engine, diagnostic suite, and closed-loop adaptive controller for GROMACS, OpenMM, and AMBER.**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Rust](https://img.shields.io/badge/Rust-2021-orange.svg)](Cargo.toml)

---

## What RustFEP Is (and Is Not)

* **What it IS:** A zero-dependency, production-grade **Rust statistical mechanics engine & closed-loop FEP controller** that sits on top of GROMACS (or OpenMM/AMBER). It parses multi-GB `dhdl.xvg` campaigns 20–50× faster than Python/`pandas`/`alchemlyb`, solves exact MBAR/BAR/TI to `1e-16` agreement with `pymbar 4.0.3`, diagnoses convergence/overlap/cycle-closure failures automatically, and feeds smarter $\lambda$-schedules, early-stopping decisions, AWH weights, REST2 topologies, and Boresch restraints *back* into the MD engine to cut GPU hours by 35–60%.
* **What it is NOT:** A replacement for GROMACS's or OpenMM's CUDA/SYCL GPU force kernels. You cannot beat a GPU MD integrator from outside the MD engine — the real 2×–5× wall-clock speedup comes from **smarter closed-loop sampling control** plus **zero-overhead parallel analysis**.

```text
Pilot Run (50–200 ps) ──▶ RustFEP Optimizer ──▶ Optimal λ-Schedule / AWH / REST2 / Boresch .mdp
                                ▲                                         │
                                │                                         ▼
                     Live Early Stopping ◀── Streaming dhdl.xvg ◀── GROMACS / OpenMM
                                │
                                ▼
               Exact MBAR + Cycle Closure + Interactive HTML / WASM Report
```

---

## Verified Accuracy & Speed vs. `pymbar 4.0.3`

Cross-validated via [`scripts/cross_validate_pymbar.py`](scripts/cross_validate_pymbar.py) on real 20-window BACE-1 GROMACS 2024.4 production legs (up to 500,020 frames / 127 MB per leg):

| Real BACE-1 GROMACS Leg | Frames / Size | `pymbar 4.0.3` $\Delta G \pm \text{SE}$ (kcal/mol) | `RustFEP` $\Delta G \pm \text{SE}$ (kcal/mol) | $\|\Delta(\Delta G)\|$ | $\|\Delta(\text{SE})\|$ | $\max\|\Delta O_{ij}\|$ | Python + `pymbar` | `RustFEP` | Speedup |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| Solution Leg 1 (`A→I`) | 20,020 / 5.0 MB | `+3.0970049016 ± 0.0263035453` | `+3.0970049016 ± 0.0263035453` | **`4.44e-16`** | **`3.12e-17`** | **`3.05e-16`** | 689.3 ms | **28.2 ms** | **24.4×** |
| Solution Leg 2 (`I→B`) | 20,020 / 5.1 MB | `-1.6900272301 ± 0.0060154255` | `-1.6900272301 ± 0.0060154255` | **`0.00e+00`** | **`5.20e-18`** | **`6.38e-16`** | 594.1 ms | **26.4 ms** | **22.5×** |
| Complex 5 ns Leg 1 (`A→I`) | 500,020 / 124.7 MB | `+3.9875423665 ± 0.0055188421` | `+3.9875423665 ± 0.0055188421` | **`0.00e+00`** | **`9.54e-18`** | **`9.44e-16`** | 15,326.2 ms | **619.8 ms** | **24.7×** |
| Complex 5 ns Leg 2 (`I→B`) | 500,020 / 127.3 MB | `-1.4583786785 ± 0.0008856510` | `-1.4583786785 ± 0.0008856510` | **`2.22e-16`** | **`2.06e-18`** | **`1.80e-16`** | 12,216.4 ms | **597.6 ms** | **20.4×** |

* Raw parsing throughput: **~3.1 GB/s** (`39.4 ms` for 125 MB / 500,020 frames via `memmap2` + `rayon`).
* Analytical asymptotic covariance matches Shirts & Chodera (2008) Eq. 8 / `pymbar` to `< 1e-16` using an $O(NK^2 + K^3)$ pure-Rust Jacobi eigensolver (zero BLAS/LAPACK system dependencies, 100% WebAssembly-compatible).

---

## Schrödinger JACS TYK2 Head-to-Head Benchmark (Live GPU Results)

![RustFEP TYK2 Benchmark & Architecture](benchmarks/tyk2/rustfep_linkedin_graphic.png)

Controlled head-to-head benchmark on the 4-ligand, 5-edge double-triangle cluster (`ejm_44`, `ejm_42`, `ejm_55`, `ejm_54`; 2 closed thermodynamic cycles, `3.11 kcal/mol` experimental dynamic range) from [`schrodinger/public_binding_free_energy_benchmark`](https://github.com/schrodinger/public_binding_free_energy_benchmark) using `AMBER99SB-ILDN` + `GAFF2/AM1-BCC` + `PMX` hybrid topologies in GROMACS 2024.4 on RTX A4500 GPUs (full edge & ligand tables in [`benchmarks/tyk2/RESULTS.md`](benchmarks/tyk2/RESULTS.md)):

| Method | Edge RMSE vs Exp | Ligand MLE RMSE vs Exp | Ligand Pearson $r$ | Max Cycle Closure | Total MD | Real GPU Hours | Savings vs Uniform |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Schrödinger FEP+ 21-4** *(ref)* | `1.29 kcal/mol` | `0.77 kcal/mol` | `0.923` | — | — | — | — |
| **Uniform 20-win GROMACS** *(500 ps/win)* | `0.95 kcal/mol` | `0.57 kcal/mol` | `0.942` | `0.97 kcal/mol` | `100.0 ns` | `27.30 h` | baseline |
| **RustFEP Closed-Loop** *(6–8 opt. win)* | **`1.13 kcal/mol`** | **`0.94 kcal/mol`** | **`0.933`** | **`0.80 kcal/mol`** | **`43.1 ns`** *(incl. pilots)* | **`12.77 h`** | **`56.9%` MD / `53.2%` GPU-h (`2.14×` faster)** |

* Both thermodynamic cycles closed cleanly under `1.0 kcal/mol` (`-0.80` and **`-0.10 kcal/mol`**) via `rustfep network`.
* Interactive Apple Bento dashboard: [`benchmarks/tyk2/dashboard.html`](benchmarks/tyk2/dashboard.html) · Reproducible harness: [`benchmarks/tyk2/run_tyk2_benchmark.py`](benchmarks/tyk2/run_tyk2_benchmark.py).

---

## Core Capabilities

### 1. Ultra-Fast Analysis & Automated Diagnostics (`rustfep analyze`, `rustfep network`)
* **Zero-copy parallel `dhdl.xvg` parser** (`memmap2` + `rayon` + fast exact ASCII float scanner) with strict foreign-lambda bijection checking (prevents silent state-permutation bugs).
* **Exact Statistical Mechanics Core:**
  * **MBAR**: Chained pairwise BAR warm start + damped Newton–Raphson solver (`1e-12`) + exact analytical asymptotic covariance $\Theta$ + deterministic seeded per-state block bootstrap.
  * **BAR**: Canonical $C = \ln(N_0 / N_1)$ Brent root-finder with floating-point saturation guard and $N_{\text{eff}}$ correlation correction.
  * **TI**: Trapezoid, Simpson, Natural Cubic Spline, and staged multi-channel integration.
  * **Timeseries**: Radix-2 FFT statistical inefficiency $g$, Chodera `detect_equilibration` ($N_{\text{eff}}$ maximization), and block-averaging plateau diagnostics.
* **Actionable Diagnostics & Self-Contained HTML Report:**
  * Phase-space overlap matrix $O_{ij}$ with automatic `"Insert λ at (X.XX, Y.YY)"` recommendations whenever adjacent overlap drops below threshold (`< 0.03` critical / `< 0.10` warning).
  * Forward vs. reverse time convergence $\Delta G(0 \to t)$ vs. $\Delta G(t \to T)$ and split-history consistency.
  * **RBFE Perturbation Graph & Cycle-Closure Solver** (weighted MLE / DiffNet / Cinnabar linear least squares with full covariance propagation + fundamental cycle-closure audit flagging broken cycles $> 1\ \text{kcal/mol}$).
  * Zero-dependency interactive HTML diagnostic report with overlap heatmap, convergence curves, $\langle dH/d\lambda \rangle$ plot, and CSV-exportable SI table.

### 2. Six Closed-Loop Algorithmic Controllers
1. **`rustfep schedule` — Optimal Non-Uniform $\lambda$-Schedule Generator:** Computes Fisher–Rao thermodynamic length $\mathcal{L}(\lambda) = \int_0^\lambda \sqrt{\mathrm{Var}(\beta\,\partial H/\partial\lambda')}\,d\lambda'$ calibrated against MBAR overlap $O_{i,i+1}$, solves for minimum $K$, and writes ready-to-run GROMACS `.mdp` files.
2. **`rustfep watch` — Live Adaptive Sampling & Early-Stopping Controller:** Monitors live `dhdl.xvg` trajectories, computes marginal variance contribution and Neyman allocation ($N_k \propto \sigma_k \sqrt{g_k}$), applies conservative multi-signal stopping gates (inflated $\sigma$, $N_{\text{eff}}$, overlap, fwd/rev drift), and emits `HALT` vs. `gmx mdrun -cpi -nsteps` extension commands.
3. **`rustfep awh` — AWH-FEP & Expanded-Ensemble Pre-Conditioner:** Solves pilot MBAR free energies $f_k^{(0)}$ and $\lambda$-diffusion constants to emit pre-weighted `awh.mdp`, `expanded.mdp`, and multi-walker `mpirun -multidir` launch scripts.
4. **`rustfep rest2` & `rustfep rest2-log` — Native Rust REST2 Topology Scaler & Exchange Auditor:** Parses GROMACS `.top`/`.itp` directly (scaling hot-region charges by $\sqrt{\alpha}$, LJ $\epsilon$ and proper dihedrals by $\alpha$ across both A and B states), builds arched $(\lambda_k, T_{\text{eff},k})$ ladders, and audits `md.log` replica-exchange acceptance.
5. **`rustfep nes` — Non-Equilibrium Switching (Crooks) Engine:** Parallel integration of forward/reverse fast-growth work integrals $W = \int_0^1 (\partial H/\partial\lambda)\,d\lambda$, Crooks Maximum-Likelihood BAR + CGI + bootstrap + dissipated work $\langle W_{\text{diss}} \rangle$ + minimum switching-time recommendation + `delta-lambda` `.mdp` emitter.
6. **`rustfep boresch` — Automated Optimal Boresch Restraint & Soft-Core Selector (ABFE):** Scans complex `.gro`/`.pdb` trajectories for lowest-variance, singularity-free 6-DOF anchor atoms ($35^\circ \le \theta_A, \theta_B \le 145^\circ$), computes exact analytical $\Delta G^\circ_{\text{restr}}$ (Boresch 2003), writes `[ intermolecular_interactions ]`, and emits Gapsys soft-core ABFE `.mdp` settings.

### 3. Push-Button GROMACS Orchestrator & Safety Guards (`rustfep run`, `rustfep split-itp`)
* **`rustfep run --mode adaptive | hrex | serial`**: Single-command closed-loop runner (`pilot → optimal λ-schedule → staged em/eq/npt/md → adaptive bottleneck extension via -cpi -nsteps → final MBAR + HTML report`) with:
  * Per-window minimisation at each window's own $\lambda$ (CPU-only `steep`), followed by NVT and NPT checkpoint handoff.
  * Output-based completeness verification (judging production completion by `md.xvg` simulated time rather than exit code alone) + bounded same-seed checkpoint retries.
  * Batched MPI `-multidir` across all stages (`em`/`eq`/`npt`/`md -replex`) in `--mode hrex`.
  * Split science/protocol provenance hashing verified *before* launching dynamics.
* **`rustfep split-itp`**: Splits a dual-topology `A → B` ligand `.itp` into safe `A → I` and `I → B` legs with core charge-deficit redistribution (zero net-charge drift), `[ exclusions ]` between vanishing and appearing atoms, and filtered cross-group 1-4 `[ pairs ]` (eliminating charged-dummy blow-ups).

---

## Quickstart

### Build the Native CLI
```bash
git clone https://github.com/pritampanda15/RustFEP.git
cd RustFEP
cargo test --workspace
cargo build --release
```

### Analyze Existing GROMACS `dhdl.xvg` Files
```bash
./target/release/rustfep analyze /path/to/leg/runs \
    --bootstrap 100 \
    --html report.html \
    --json summary.json
```

### Run End-to-End Closed-Loop FEP with GROMACS
```bash
# Closed-loop adaptive mode (pilot -> optimal λ -> staged prep -> early stopping -> HTML report)
./target/release/rustfep run \
    --top topol.top --gro start.gro --workdir fep_run \
    --mode adaptive --pilot-windows 8 --pilot-ps 100 --target-overlap 0.15 \
    --chunk-ps 500 --max-production-ps 5000 --target-sigma 0.20 \
    --ntomp 8 --nb gpu --pme cpu --accept-complete-on-crash

# Batched MPI HREX mode (-multidir -replex across all stages)
./target/release/rustfep run \
    --top topol.top --gro start.gro --workdir hrex_run \
    --mode hrex --fixed-k 13 --production-ps 5000 --replex-steps 500 \
    --ntomp 2 --nb gpu --pme cpu
```
*(Add `--dry-run` to inspect all generated `.mdp` files and exact `grompp`/`mdrun` commands before submitting to a cluster.)*

### Python Bindings (`PyO3 + maturin`)
Drop-in accelerator for `alchemlyb`, `OpenFE`, and `pmx` pipelines:
```bash
pip install maturin
cd crates/rustfep-py
maturin develop --release
```

### Zero-Install Browser Dashboard (`WebAssembly`)
Drag-and-drop a local folder of `dhdl.xvg` files directly in Chrome/Firefox (100% client-side, zero uploads):
```bash
rustup target add wasm32-unknown-unknown
cargo install wasm-pack
cd crates/rustfep-wasm
wasm-pack build --target web --out-dir web/pkg
python3 -m http.server 8080 --directory web
```

---

## Repository Structure

```text
RustFEP/
├── Cargo.toml                  # Rust workspace manifest
├── crates/
│   ├── rustfep-core/           # Pure-Rust, WASM-compatible statistical mechanics & 6 controllers
│   ├── rustfep-cli/            # Native HPC CLI (`rustfep`) + closed-loop GROMACS orchestrator
│   ├── rustfep-py/             # PyO3 + maturin Python bindings
│   └── rustfep-wasm/           # wasm-bindgen crate + drag-and-drop browser dashboard
├── scripts/
│   └── cross_validate_pymbar.py # Automated 1e-16 accuracy & speedup cross-check vs pymbar 4.0.3
└── benchmarks/                 # Benchmark datasets, protocols, and accuracy/GPU-savings reports
```

---

## License

MIT License — see [LICENSE](LICENSE).
