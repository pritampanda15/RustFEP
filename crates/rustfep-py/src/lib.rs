//! PyO3 Python bindings for RustFEP (`pip install maturin && maturin develop --release`).
//!
//! Drop-in high-speed accelerator for `alchemlyb`, `OpenFE`, `pmx`, and `fepplus`.

use std::fs::File;
use std::path::PathBuf;

use memmap2::Mmap;
use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;
use rayon::prelude::*;

use rustfep_core::controllers::rest2::scale_topology_rest2;
use rustfep_core::controllers::schedule::{optimize_lambda_schedule, ScheduleOptimizationConfig};
use rustfep_core::diagnostics::analyze_leg;
use rustfep_core::estimators::mbar::{mbar, MbarOptions};
use rustfep_core::network::{solve_perturbation_network, PerturbationEdge};
use rustfep_core::parser::xvg::{parse_dhdl_bytes, DhdlWindow};
use rustfep_core::report::generate_html_report;

fn to_py_err(e: impl std::fmt::Display) -> PyErr {
    PyRuntimeError::new_err(e.to_string())
}

fn load_files(paths: Vec<String>) -> PyResult<Vec<DhdlWindow>> {
    let parsed: Vec<Result<DhdlWindow, String>> = paths
        .par_iter()
        .map(|p| {
            let pb = PathBuf::from(p);
            let file = File::open(&pb).map_err(|e| format!("{p}: {e}"))?;
            let mmap = unsafe { Mmap::map(&file) }.map_err(|e| format!("{p}: {e}"))?;
            parse_dhdl_bytes(&mmap, p).map_err(|e| format!("{p}: {e}"))
        })
        .collect();
    let mut out = Vec::with_capacity(parsed.len());
    for item in parsed {
        out.push(item.map_err(to_py_err)?);
    }
    Ok(out)
}

/// Solve MBAR directly on a flattened row-major `u_kn` (`K * N`) and `n_k` (`K`),
/// returning JSON with `free_energies`, `delta_g_kcal`, `analytical_sem_kcal`,
/// `covariance_matrix`, and `overlap_matrix`.
#[pyfunction]
#[pyo3(signature = (u_kn_flat, n_k, temperature_k=298.15, n_bootstrap=0, bootstrap_seed=2026))]
fn solve_mbar_json(
    u_kn_flat: Vec<f64>,
    n_k: Vec<usize>,
    temperature_k: f64,
    n_bootstrap: usize,
    bootstrap_seed: u64,
) -> PyResult<String> {
    let opts = MbarOptions {
        n_bootstrap,
        bootstrap_seed,
        ..Default::default()
    };
    let res = mbar(&u_kn_flat, &n_k, temperature_k, &opts).map_err(to_py_err)?;
    serde_json::to_string(&res).map_err(to_py_err)
}

/// Parse a list of GROMACS `dhdl.xvg` files in parallel and run full MBAR + TI + diagnostics.
#[pyfunction]
#[pyo3(signature = (paths, temperature_k=None, auto_equilibrate=true, subsample=false, n_bootstrap=0, bootstrap_seed=2026))]
fn analyze_xvg_files_json(
    paths: Vec<String>,
    temperature_k: Option<f64>,
    auto_equilibrate: bool,
    subsample: bool,
    n_bootstrap: usize,
    bootstrap_seed: u64,
) -> PyResult<String> {
    let windows = load_files(paths)?;
    let opts = MbarOptions {
        n_bootstrap,
        bootstrap_seed,
        ..Default::default()
    };
    let res = analyze_leg(&windows, temperature_k, auto_equilibrate, subsample, &opts)
        .map_err(to_py_err)?;
    serde_json::to_string(&res).map_err(to_py_err)
}

/// Generate an optimal non-uniform λ-schedule from pilot `dhdl.xvg` files.
#[pyfunction]
#[pyo3(signature = (pilot_paths, target_overlap=0.10, fixed_k=None))]
fn optimize_schedule_json(
    pilot_paths: Vec<String>,
    target_overlap: f64,
    fixed_k: Option<usize>,
) -> PyResult<String> {
    let windows = load_files(pilot_paths)?;
    let cfg = ScheduleOptimizationConfig {
        target_overlap,
        fixed_k,
        ..Default::default()
    };
    let res = optimize_lambda_schedule(&windows, None, &cfg).map_err(to_py_err)?;
    serde_json::to_string(&res).map_err(to_py_err)
}

/// Solve an RBFE perturbation graph (JSON array of `{ligand_a, ligand_b, ddg_kcal, sigma_kcal}`).
#[pyfunction]
#[pyo3(signature = (edges_json, cycle_threshold_kcal=1.0))]
fn solve_network_json(edges_json: String, cycle_threshold_kcal: f64) -> PyResult<String> {
    let edges: Vec<PerturbationEdge> = serde_json::from_str(&edges_json).map_err(to_py_err)?;
    let res = solve_perturbation_network(&edges, cycle_threshold_kcal, None).map_err(to_py_err)?;
    serde_json::to_string(&res).map_err(to_py_err)
}

/// Scale a GROMACS `.top`/`.itp` string for REST2 replica scaling factor `alpha = T_0 / T_eff`.
#[pyfunction]
fn scale_rest2_topology(
    top_text: String,
    hot_residues: Vec<String>,
    alpha: f64,
    t_base_k: f64,
) -> PyResult<String> {
    let res = scale_topology_rest2(&top_text, &[], &hot_residues, alpha, t_base_k)
        .map_err(to_py_err)?;
    Ok(res.scaled_topology)
}

/// Render a self-contained HTML diagnostic report from a list of `dhdl.xvg` files.
#[pyfunction]
fn build_html_report(title: String, paths: Vec<String>) -> PyResult<String> {
    let windows = load_files(paths)?;
    let res = analyze_leg(&windows, None, true, false, &MbarOptions::default())
        .map_err(to_py_err)?;
    Ok(generate_html_report(&title, &res))
}

#[pymodule]
fn rustfep(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(solve_mbar_json, m)?)?;
    m.add_function(wrap_pyfunction!(analyze_xvg_files_json, m)?)?;
    m.add_function(wrap_pyfunction!(optimize_schedule_json, m)?)?;
    m.add_function(wrap_pyfunction!(solve_network_json, m)?)?;
    m.add_function(wrap_pyfunction!(scale_rest2_topology, m)?)?;
    m.add_function(wrap_pyfunction!(build_html_report, m)?)?;
    Ok(())
}
