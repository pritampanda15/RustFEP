# RustFEP Benchmarks

This directory holds benchmark datasets, reproduction scripts, and accuracy / GPU-hour comparison tables for **RustFEP** (e.g., RBFE congeneric series such as TYK2 / BACE-1, ABFE host–guest & protein–ligand sets, and `pymbar 4.0.3` speed/accuracy cross-checks).

## Running the `pymbar` Cross-Validation & Speed Benchmark

```bash
cargo build --release
python3 scripts/cross_validate_pymbar.py
```

*(Benchmark datasets and multi-ligand accuracy vs. GPU-hour comparison tables will be added here.)*
