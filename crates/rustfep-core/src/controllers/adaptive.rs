//! Controller #2: Live Adaptive Sampling & Early-Stopping Controller.
//!
//! Monitors live `dhdl.xvg` trajectories, computes per-window marginal variance contribution
//! and Neyman-optimal sample allocation `N_k ∝ sigma_k * sqrt(g_k)` + MBAR-native variance
//! leverage, evaluates PANDAFEP's honest multi-signal stopping rule (inflated sigma,
//! min N_eff, min overlap, forward/reverse drift), and emits concrete `Halt` / `Extend`
//! (`gmx mdrun -cpi -nsteps ...`) / `InsertWindow` decisions.

use serde::{Deserialize, Serialize};

use crate::diagnostics::analyze_leg;
use crate::error::Result;
use crate::estimators::mbar::MbarOptions;
use crate::parser::xvg::DhdlWindow;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdaptiveConfig {
    /// Target precision on ΔG in kcal/mol (e.g. 0.20 kcal/mol).
    pub target_sigma_kcal: f64,
    /// Conservative inflation multiplier on single-run sigma (PANDAFEP Phase 3C default: 2.0).
    pub sigma_inflation: f64,
    /// Minimum effective sample size `N_eff` required per window before halting.
    pub min_n_eff: f64,
    /// Minimum adjacent overlap required before accepting convergence.
    pub min_overlap: f64,
    /// Maximum allowed forward/reverse drift in kcal/mol.
    pub max_fwd_rev_drift_kcal: f64,
    /// Extension chunk in ps for bottleneck windows.
    pub extend_chunk_ps: f64,
    /// Integration timestep in fs (to compute `-nsteps` for `gmx mdrun -cpi`).
    pub timestep_fs: f64,
    /// Baseline naive run length per window in ps (for estimating GPU savings).
    pub baseline_window_ps: f64,
}

impl Default for AdaptiveConfig {
    fn default() -> Self {
        Self {
            target_sigma_kcal: 0.20,
            sigma_inflation: 2.0,
            min_n_eff: 20.0,
            min_overlap: 0.03,
            max_fwd_rev_drift_kcal: 0.35,
            extend_chunk_ps: 500.0,
            timestep_fs: 2.0,
            baseline_window_ps: 5000.0,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum WindowAction {
    HaltConverged,
    ExtendSampling,
    NeedsNeighborInsertion,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WindowAdaptiveDecision {
    pub state_index: usize,
    pub source: String,
    pub current_time_ps: f64,
    pub n_eff: f64,
    pub g_autocorr: f64,
    pub min_adjacent_overlap: f64,
    /// Fraction of total quadrature variance contributed by this window (`0..1`).
    pub variance_share: f64,
    /// Neyman-optimal allocation weight (`sum = 1`).
    pub neyman_weight: f64,
    pub action: WindowAction,
    pub recommended_total_ps: f64,
    pub gmx_extend_command: Option<String>,
    pub reason: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdaptiveControllerReport {
    pub global_stop_reached: bool,
    pub delta_g_kcal: f64,
    pub reported_sigma_kcal: f64,
    pub inflated_sigma_kcal: f64,
    pub target_sigma_kcal: f64,
    pub min_n_eff: f64,
    pub min_overlap: f64,
    pub max_fwd_rev_drift_kcal: f64,
    pub blocking_signals: Vec<String>,
    pub total_simulated_ns: f64,
    pub naive_baseline_ns: f64,
    pub estimated_gpu_savings_pct: f64,
    pub decisions: Vec<WindowAdaptiveDecision>,
}

/// Evaluate live `dhdl.xvg` windows and decide which windows to halt early vs extend.
pub fn evaluate_adaptive_step(
    windows: &[DhdlWindow],
    temperature_override_k: Option<f64>,
    cfg: &AdaptiveConfig,
) -> Result<AdaptiveControllerReport> {
    let analysis = analyze_leg(
        windows,
        temperature_override_k,
        true,
        false,
        &MbarOptions::default(),
    )?;

    let k = analysis.n_windows;
    let reported_sigma = analysis.mbar.analytical_sem_kcal;
    // Scale analytical SE by sqrt(mean g) to account for frame correlation before applying inflation
    let mean_g = analysis
        .window_diagnostics
        .iter()
        .map(|d| d.g_autocorr)
        .sum::<f64>()
        / (k.max(1) as f64);
    let corr_sigma = reported_sigma * mean_g.sqrt();
    let inflated_sigma = corr_sigma * cfg.sigma_inflation;

    let min_n_eff = analysis
        .window_diagnostics
        .iter()
        .map(|d| d.n_eff)
        .fold(f64::INFINITY, f64::min);
    let min_overlap = analysis.mbar.min_adjacent_overlap;
    let drift = analysis.max_fwd_rev_drift_kcal;

    let mut blocking = Vec::new();
    if inflated_sigma > cfg.target_sigma_kcal {
        blocking.push(format!(
            "precision (inflated σ={inflated_sigma:.4} > target {:.4} kcal/mol)",
            cfg.target_sigma_kcal
        ));
    }
    if min_n_eff < cfg.min_n_eff {
        blocking.push(format!(
            "n_eff (min N_eff={min_n_eff:.1} < {:.1})",
            cfg.min_n_eff
        ));
    }
    if min_overlap < cfg.min_overlap {
        blocking.push(format!(
            "overlap (min O={min_overlap:.4} < {:.3})",
            cfg.min_overlap
        ));
    }
    if drift > cfg.max_fwd_rev_drift_kcal {
        blocking.push(format!(
            "fwd/rev drift ({drift:.3} > {:.3} kcal/mol)",
            cfg.max_fwd_rev_drift_kcal
        ));
    }

    let global_stop = blocking.is_empty();

    // Compute per-window marginal variance contribution w_i^2 * sigma_i^2 * g_i / N_i
    // and Neyman-optimal sample allocation weights w_i * sigma_i * sqrt(g_i)
    let quad_weights: Vec<f64> = if let Some(ti_res) = &analysis.ti_trapezoid {
        ti_res.quadrature_weights.clone()
    } else {
        vec![1.0 / (k.max(1) as f64); k]
    };

    let mut var_contrib = Vec::with_capacity(k);
    let mut neyman_raw = Vec::with_capacity(k);
    for (i, d) in analysis.window_diagnostics.iter().enumerate() {
        let wi = quad_weights[i];
        let sig = d.dhdl_std_kcal.max(1e-6);
        let n_used = (d.n_frames_raw.saturating_sub(d.equilibration_t0)).max(1) as f64;
        var_contrib.push(wi * wi * sig * sig * d.g_autocorr / n_used);
        neyman_raw.push(wi.abs() * sig * d.g_autocorr.sqrt());
    }
    let var_sum: f64 = var_contrib.iter().sum::<f64>().max(1e-18);
    let neyman_sum: f64 = neyman_raw.iter().sum::<f64>().max(1e-18);

    // Order source names matching window_diagnostics
    let mut ordered_sources: Vec<(usize, String)> = windows
        .iter()
        .enumerate()
        .map(|(i, w)| (w.state_index.unwrap_or(i), w.source.clone()))
        .collect();
    ordered_sources.sort_by_key(|(idx, _)| *idx);

    let mut decisions = Vec::with_capacity(k);
    let mut total_sim_ps = 0.0;
    let avg_share = 1.0 / (k.max(1) as f64);

    for (i, d) in analysis.window_diagnostics.iter().enumerate() {
        total_sim_ps += d.final_time_ps;
        let v_share = var_contrib[i] / var_sum;
        let n_weight = neyman_raw[i] / neyman_sum;
        let local_ov = match (d.overlap_left, d.overlap_right) {
            (Some(l), Some(r)) => l.min(r),
            (Some(l), None) => l,
            (None, Some(r)) => r,
            (None, None) => 1.0,
        };

        let (action, rec_ps, cmd, reason) = if local_ov < cfg.min_overlap {
            (
                WindowAction::NeedsNeighborInsertion,
                d.final_time_ps,
                None,
                format!("adjacent overlap {local_ov:.4} < {:.3}: insert intermediate λ-window rather than burning GPU hours", cfg.min_overlap),
            )
        } else if global_stop {
            (
                WindowAction::HaltConverged,
                d.final_time_ps,
                None,
                "all global precision, N_eff, overlap, and drift gates satisfied".to_string(),
            )
        } else if d.n_eff < cfg.min_n_eff || v_share > 1.25 * avg_share {
            let new_ps = d.final_time_ps + cfg.extend_chunk_ps;
            let new_steps = ((new_ps * 1000.0) / cfg.timestep_fs).round() as usize;
            let gmx_cmd = format!(
                "gmx mdrun -deffnm md -cpi md.cpt -nsteps {new_steps} -append"
            );
            let why = if d.n_eff < cfg.min_n_eff {
                format!(
                    "N_eff={:.1} < {:.1} (variance share {:.1}%)",
                    d.n_eff,
                    cfg.min_n_eff,
                    v_share * 100.0
                )
            } else {
                format!(
                    "bottleneck window contributing {:.1}% of total Var(ΔG) (Neyman weight {:.1}%)",
                    v_share * 100.0,
                    n_weight * 100.0
                )
            };
            (
                WindowAction::ExtendSampling,
                new_ps,
                Some(gmx_cmd),
                why,
            )
        } else {
            (
                WindowAction::HaltConverged,
                d.final_time_ps,
                None,
                format!(
                    "converged early (N_eff={:.1}, variance share {:.1}% <= {:.1}%)",
                    d.n_eff,
                    v_share * 100.0,
                    125.0 * avg_share
                ),
            )
        };

        decisions.push(WindowAdaptiveDecision {
            state_index: d.state_index,
            source: ordered_sources
                .get(i)
                .map(|(_, s)| s.clone())
                .unwrap_or_else(|| format!("state{i:02}")),
            current_time_ps: d.final_time_ps,
            n_eff: d.n_eff,
            g_autocorr: d.g_autocorr,
            min_adjacent_overlap: local_ov,
            variance_share: v_share,
            neyman_weight: n_weight,
            action,
            recommended_total_ps: rec_ps,
            gmx_extend_command: cmd,
            reason,
        });
    }

    let naive_ns = (k as f64) * cfg.baseline_window_ps / 1000.0;
    let total_ns = total_sim_ps / 1000.0;
    let projected_ns: f64 = decisions.iter().map(|d| d.recommended_total_ps).sum::<f64>() / 1000.0;
    let savings_pct = ((naive_ns - projected_ns) / naive_ns.max(1e-9) * 100.0).max(0.0);

    Ok(AdaptiveControllerReport {
        global_stop_reached: global_stop,
        delta_g_kcal: analysis.mbar.delta_g_kcal,
        reported_sigma_kcal: corr_sigma,
        inflated_sigma_kcal: inflated_sigma,
        target_sigma_kcal: cfg.target_sigma_kcal,
        min_n_eff,
        min_overlap,
        max_fwd_rev_drift_kcal: drift,
        blocking_signals: blocking,
        total_simulated_ns: total_ns,
        naive_baseline_ns: naive_ns,
        estimated_gpu_savings_pct: savings_pct,
        decisions,
    })
}
