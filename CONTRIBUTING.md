# Contributing to RustFEP

Thank you for your interest in contributing to **RustFEP**!

## Development Standards

1. **Numerical exactness first:** Any change to MBAR, BAR, TI, overlap, or covariance estimators must preserve `< 1e-10` agreement against `pymbar 4.0.3` via `scripts/cross_validate_pymbar.py`.
2. **WASM compatibility in `rustfep-core`:** Keep `crates/rustfep-core` free of native BLAS/LAPACK system dependencies and guard parallel code with `#[cfg(feature = "parallel")]` so `cargo check -p rustfep-core --no-default-features --target wasm32-unknown-unknown` always succeeds.
3. **Honest statistics:** Never conflate within-run analytical/bootstrap uncertainty with between-replica scatter.
4. **Tests before PRs:** Run:
   ```bash
   cargo test --workspace
   cargo build --release
   ```
