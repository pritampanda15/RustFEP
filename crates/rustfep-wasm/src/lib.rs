//! WebAssembly bindings (`wasm-pack build --target web`) for zero-install browser FEP analysis.

use serde::Deserialize;
use wasm_bindgen::prelude::*;

use rustfep_core::controllers::schedule::{optimize_lambda_schedule, ScheduleOptimizationConfig};
use rustfep_core::diagnostics::analyze_leg;
use rustfep_core::estimators::mbar::MbarOptions;
use rustfep_core::network::{solve_perturbation_network, PerturbationEdge};
use rustfep_core::parser::xvg::parse_dhdl_bytes;
use rustfep_core::report::generate_html_report;

#[derive(Deserialize)]
struct NamedXvg {
    name: String,
    content: String,
}

/// Analyze an array of `{name, content}` `dhdl.xvg` strings dropped into the browser.
/// Returns serialized `FullLegAnalysis` JSON.
#[wasm_bindgen]
pub fn analyze_xvg_batch_json(
    files_json: &str,
    auto_equilibrate: bool,
    subsample: bool,
) -> Result<String, JsValue> {
    let inputs: Vec<NamedXvg> = serde_json::from_str(files_json)
        .map_err(|e| JsValue::from_str(&format!("JSON error: {e}")))?;
    let mut windows = Vec::with_capacity(inputs.len());
    for item in inputs {
        let w = parse_dhdl_bytes(item.content.as_bytes(), item.name)
            .map_err(|e| JsValue::from_str(&e.to_string()))?;
        windows.push(w);
    }
    let analysis = analyze_leg(
        &windows,
        None,
        auto_equilibrate,
        subsample,
        &MbarOptions::default(),
    )
    .map_err(|e| JsValue::from_str(&e.to_string()))?;
    serde_json::to_string(&analysis).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Optimize the λ-schedule directly in the browser from pilot `dhdl.xvg` files.
#[wasm_bindgen]
pub fn optimize_schedule_wasm(files_json: &str, target_overlap: f64) -> Result<String, JsValue> {
    let inputs: Vec<NamedXvg> = serde_json::from_str(files_json)
        .map_err(|e| JsValue::from_str(&format!("JSON error: {e}")))?;
    let mut windows = Vec::with_capacity(inputs.len());
    for item in inputs {
        let w = parse_dhdl_bytes(item.content.as_bytes(), item.name)
            .map_err(|e| JsValue::from_str(&e.to_string()))?;
        windows.push(w);
    }
    let cfg = ScheduleOptimizationConfig {
        target_overlap,
        ..Default::default()
    };
    let sched = optimize_lambda_schedule(&windows, None, &cfg)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    serde_json::to_string(&sched).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Solve an RBFE perturbation network directly in the browser.
#[wasm_bindgen]
pub fn solve_network_wasm(edges_json: &str, cycle_threshold: f64) -> Result<String, JsValue> {
    let edges: Vec<PerturbationEdge> = serde_json::from_str(edges_json)
        .map_err(|e| JsValue::from_str(&format!("JSON error: {e}")))?;
    let res = solve_perturbation_network(&edges, cycle_threshold, None)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    serde_json::to_string(&res).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Render a standalone downloadable HTML report directly from browser-dropped files.
#[wasm_bindgen]
pub fn render_report_html_wasm(title: &str, files_json: &str) -> Result<String, JsValue> {
    let inputs: Vec<NamedXvg> = serde_json::from_str(files_json)
        .map_err(|e| JsValue::from_str(&format!("JSON error: {e}")))?;
    let mut windows = Vec::with_capacity(inputs.len());
    for item in inputs {
        let w = parse_dhdl_bytes(item.content.as_bytes(), item.name)
            .map_err(|e| JsValue::from_str(&e.to_string()))?;
        windows.push(w);
    }
    let analysis = analyze_leg(&windows, None, true, false, &MbarOptions::default())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(generate_html_report(title, &analysis))
}
