//! Automated FEP diagnostics:
//! - Phase-space overlap audit + automatic "Insert λ at X.XX" recommendations
//! - Forward vs. Reverse time convergence ΔG(0 -> t) vs ΔG(t -> T)
//! - Split-history anti-stuck consistency
//! - Three-layer replica uncertainty model (PANDAFEP D3: within-run, between-replica, mean-of-replicas)
//! - Production completeness audit (PANDAFEP D5: judge by dhdl length, not exit code).

use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};
use crate::estimators::mbar::{mbar, solve_mbar, MbarOptions, MbarResult};
use crate::estimators::ti::{ti, QuadratureRule, TiResult};
use crate::parser::xvg::{build_pooled_ukn, DhdlWindow};
use crate::timeseries::{block_plateau_diagnostic, detect_equilibration};
use crate::units::{kj_to_kcal, kt_kcal};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LambdaInsertionRecommendation {
    pub left_state: usize,
    pub right_state: usize,
    pub adjacent_overlap: f64,
    pub severity: String, // "CRITICAL" (<0.03) or "WARNING" (<0.10)
    pub suggested_lambda: Vec<f64>,
    pub message: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConvergencePoint {
    pub fraction: f64,
    pub forward_dg_kcal: f64,
    pub forward_sem_kcal: f64,
    pub reverse_dg_kcal: f64,
    pub reverse_sem_kcal: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WindowDiagnostic {
    pub state_index: usize,
    pub lambdas: Vec<f64>,
    pub n_frames_raw: usize,
    pub final_time_ps: f64,
    pub equilibration_t0: usize,
    pub discarded_fraction: f64,
    pub g_autocorr: f64,
    pub g_block_max: f64,
    pub n_eff: f64,
    pub recommended_block_length: usize,
    pub block_plateaued: bool,
    pub dhdl_mean_kcal: f64,
    pub dhdl_std_kcal: f64,
    pub overlap_left: Option<f64>,
    pub overlap_right: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FullLegAnalysis {
    pub temperature_k: f64,
    pub n_windows: usize,
    pub total_frames_raw: usize,
    pub total_frames_used: usize,
    pub mbar: MbarResult,
    pub ti_trapezoid: Option<TiResult>,
    pub window_diagnostics: Vec<WindowDiagnostic>,
    pub overlap_recommendations: Vec<LambdaInsertionRecommendation>,
    pub convergence: Vec<ConvergencePoint>,
    pub split_history_estimates_kcal: Vec<f64>,
    pub split_history_spread_kcal: f64,
    pub max_fwd_rev_drift_kcal: f64,
    pub warnings: Vec<String>,
}

/// Three-layer replica ensemble statistics (PANDAFEP Decision D3).
/// Keeps within-run, between-replica, and mean-of-replicas sigmas strictly separate.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReplicaEnsemble {
    pub n_replicas: usize,
    pub replica_dg_kcal: Vec<f64>,
    pub replica_within_sem_kcal: Vec<f64>,
    pub mean_dg_kcal: f64,
    pub mean_within_sem_kcal: f64,
    pub between_replica_sd_kcal: f64,
    pub mean_of_replicas_sem_kcal: f64,
    pub between_to_within_ratio: f64,
}

impl ReplicaEnsemble {
    pub fn from_replicas(dg_kcal: &[f64], within_sem_kcal: &[f64]) -> Result<Self> {
        let r = dg_kcal.len();
        if r == 0 || within_sem_kcal.len() != r {
            return Err(FepError::InvalidInput(
                "ReplicaEnsemble requires non-empty matching dg and within_sem vectors".to_string(),
            ));
        }
        let mean_dg = dg_kcal.iter().sum::<f64>() / (r as f64);
        let mean_within = within_sem_kcal.iter().sum::<f64>() / (r as f64);
        let between_sd = if r > 1 {
            let ss: f64 = dg_kcal.iter().map(|&x| (x - mean_dg).powi(2)).sum();
            (ss / ((r - 1) as f64)).sqrt()
        } else {
            f64::NAN
        };
        let sem_of_mean = if r > 1 {
            between_sd / (r as f64).sqrt()
        } else {
            f64::NAN
        };
        let ratio = if mean_within > 1e-12 && between_sd.is_finite() {
            between_sd / mean_within
        } else {
            f64::NAN
        };
        Ok(Self {
            n_replicas: r,
            replica_dg_kcal: dg_kcal.to_vec(),
            replica_within_sem_kcal: within_sem_kcal.to_vec(),
            mean_dg_kcal: mean_dg,
            mean_within_sem_kcal: mean_within,
            between_replica_sd_kcal: between_sd,
            mean_of_replicas_sem_kcal: sem_of_mean,
            between_to_within_ratio: ratio,
        })
    }
}

/// Audit phase-space overlap matrix and generate actionable "Insert λ at ..." recommendations.
pub fn diagnose_overlap(
    overlap_matrix: &[Vec<f64>],
    state_lambdas: &[Vec<f64>],
    critical_threshold: f64,
    warn_threshold: f64,
) -> Vec<LambdaInsertionRecommendation> {
    let k = overlap_matrix.len();
    let mut recs = Vec::new();
    if k < 2 {
        return recs;
    }

    for i in 0..(k - 1) {
        let o_ij = overlap_matrix[i][i + 1];
        if o_ij < warn_threshold {
            let severity = if o_ij < critical_threshold {
                "CRITICAL"
            } else {
                "WARNING"
            };
            let suggested: Vec<f64> = if i + 1 < state_lambdas.len()
                && state_lambdas[i].len() == state_lambdas[i + 1].len()
            {
                state_lambdas[i]
                    .iter()
                    .zip(&state_lambdas[i + 1])
                    .map(|(&a, &b)| 0.5 * (a + b))
                    .collect()
            } else {
                vec![(i as f64 + 0.5) / ((k - 1) as f64)]
            };

            let lam_str = if suggested.len() == 1 {
                format!("{:.4}", suggested[0])
            } else {
                let parts: Vec<String> = suggested.iter().map(|v| format!("{v:.4}")).collect();
                format!("({})", parts.join(", "))
            };
            let msg = format!(
                "[{severity}] O({i},{}) = {o_ij:.4} < {:.2} — Insert λ at {lam_str}",
                i + 1,
                if o_ij < critical_threshold {
                    critical_threshold
                } else {
                    warn_threshold
                }
            );
            recs.push(LambdaInsertionRecommendation {
                left_state: i,
                right_state: i + 1,
                adjacent_overlap: o_ij,
                severity: severity.to_string(),
                suggested_lambda: suggested,
                message: msg,
            });
        }
    }
    recs
}

/// Compute forward ΔG(0 -> f*T) vs reverse ΔG((1-f)*T -> T) time convergence curve.
pub fn forward_reverse_convergence(
    u_kn: &[f64],
    n_k: &[usize],
    temperature_k: f64,
    fractions: &[f64],
) -> Vec<ConvergencePoint> {
    forward_reverse_convergence_warm(u_kn, n_k, temperature_k, fractions, None, None)
}

pub fn forward_reverse_convergence_warm(
    u_kn: &[f64],
    n_k: &[usize],
    temperature_k: f64,
    fractions: &[f64],
    f_warm: Option<&[f64]>,
    full_result: Option<(f64, f64)>,
) -> Vec<ConvergencePoint> {
    let k = n_k.len();
    let n_total: usize = n_k.iter().sum();
    let mut offsets = vec![0usize; k + 1];
    for i in 0..k {
        offsets[i + 1] = offsets[i] + n_k[i];
    }

    let opts = MbarOptions {
        tol: 1e-8,
        max_iterations: 100,
        n_bootstrap: 0,
        f_init: f_warm.map(|f| f.to_vec()),
        ..Default::default()
    };

    let mut out = Vec::with_capacity(fractions.len());
    for &frac in fractions {
        let f_clamped = frac.clamp(0.05, 1.0);
        if (f_clamped - 1.0).abs() < 1e-9 {
            if let Some((dg, sem)) = full_result {
                out.push(ConvergencePoint {
                    fraction: 1.0,
                    forward_dg_kcal: dg,
                    forward_sem_kcal: sem,
                    reverse_dg_kcal: dg,
                    reverse_sem_kcal: sem,
                });
                continue;
            }
        }

        let (u_fwd, nk_fwd) = slice_ukn_per_state(u_kn, n_k, &offsets, n_total, |ni| {
            let take = ((ni as f64) * f_clamped).round() as usize;
            (0, take.clamp(2.min(ni), ni))
        });

        let (u_rev, nk_rev) = slice_ukn_per_state(u_kn, n_k, &offsets, n_total, |ni| {
            let take = ((ni as f64) * f_clamped).round() as usize;
            let take = take.clamp(2.min(ni), ni);
            (ni - take, ni)
        });

        let fwd = mbar(&u_fwd, &nk_fwd, temperature_k, &opts);
        let rev = mbar(&u_rev, &nk_rev, temperature_k, &opts);

        if let (Ok(mf), Ok(mr)) = (fwd, rev) {
            out.push(ConvergencePoint {
                fraction: f_clamped,
                forward_dg_kcal: mf.delta_g_kcal,
                forward_sem_kcal: mf.analytical_sem_kcal,
                reverse_dg_kcal: mr.delta_g_kcal,
                reverse_sem_kcal: mr.analytical_sem_kcal,
            });
        }
    }
    out
}

/// Split-history consistency (anti-stuck diagnostic from PANDAFEP `mbar_sensitivity.py`).
pub fn split_history_consistency(
    u_kn: &[f64],
    n_k: &[usize],
    temperature_k: f64,
    n_splits: usize,
) -> (f64, Vec<f64>) {
    split_history_consistency_warm(u_kn, n_k, temperature_k, n_splits, None)
}

pub fn split_history_consistency_warm(
    u_kn: &[f64],
    n_k: &[usize],
    temperature_k: f64,
    n_splits: usize,
    f_warm: Option<&[f64]>,
) -> (f64, Vec<f64>) {
    let k = n_k.len();
    let n_total: usize = n_k.iter().sum();
    let mut offsets = vec![0usize; k + 1];
    for i in 0..k {
        offsets[i + 1] = offsets[i] + n_k[i];
    }
    let kt = kt_kcal(temperature_k);
    let mut ests = Vec::new();
    let splits = n_splits.max(2);

    for s in 0..splits {
        let (u_sub, nk_sub) = slice_ukn_per_state(u_kn, n_k, &offsets, n_total, |ni| {
            let a = (ni * s) / splits;
            let b = (ni * (s + 1)) / splits;
            (a, b.max(a + 1).min(ni))
        });
        if nk_sub.iter().any(|&c| c < 2) {
            continue;
        }
        if let Ok((f, ok, _)) = solve_mbar(&u_sub, &nk_sub, 1e-8, 100, f_warm) {
            if ok {
                ests.push((f[k - 1] - f[0]) * kt);
            }
        }
    }

    if ests.len() < 2 {
        return (f64::NAN, ests);
    }
    let min_v = ests.iter().copied().fold(f64::INFINITY, f64::min);
    let max_v = ests.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    (max_v - min_v, ests)
}

/// Check production completeness of windows (PANDAFEP Decision D5).
pub fn check_production_completeness(
    windows: &[DhdlWindow],
    expected_ps: f64,
    tolerance_ps: f64,
) -> Vec<String> {
    let mut incomplete = Vec::new();
    for w in windows {
        let final_t = w.final_time_ps();
        if final_t + tolerance_ps < expected_ps {
            incomplete.push(format!(
                "{} (state {:?}): truncated at {final_t:.2} ps < expected {expected_ps:.2} ps",
                w.source, w.state_index
            ));
        }
    }
    incomplete
}

/// Run a complete end-to-end analysis on a leg of parsed `DhdlWindow`s:
/// equilibration detection, statistical inefficiency `g`, block plateau check,
/// MBAR (exact analytical + optional block bootstrap), TI, overlap audit,
/// forward/reverse convergence, and split-history consistency.
pub fn analyze_leg(
    windows: &[DhdlWindow],
    temperature_override_k: Option<f64>,
    auto_equilibrate: bool,
    subsample: bool,
    mbar_options: &MbarOptions,
) -> Result<FullLegAnalysis> {
    analyze_leg_with_options(
        windows,
        temperature_override_k,
        auto_equilibrate,
        subsample,
        true,
        mbar_options,
    )
}

pub fn analyze_leg_with_options(
    windows: &[DhdlWindow],
    temperature_override_k: Option<f64>,
    auto_equilibrate: bool,
    subsample: bool,
    compute_convergence: bool,
    mbar_options: &MbarOptions,
) -> Result<FullLegAnalysis> {
    if windows.is_empty() {
        return Err(FepError::InvalidInput("no windows to analyze".to_string()));
    }

    // Order windows cleanly by state_index if available
    let mut ordered: Vec<&DhdlWindow> = windows.iter().collect();
    if ordered.iter().all(|w| w.state_index.is_some()) {
        ordered.sort_by_key(|w| w.state_index.unwrap());
    }

    let k = ordered.len();
    let mut trim_indices = Vec::with_capacity(k);
    let mut win_diags = Vec::with_capacity(k);
    let mut rec_blocks = Vec::with_capacity(k);
    let mut warnings = Vec::new();

    for (slot, w) in ordered.iter().enumerate() {
        let series = if !w.dhdl_total.is_empty() {
            &w.dhdl_total
        } else if !w.delta_h.is_empty() {
            let neighbor = if slot + 1 < w.delta_h.len() {
                slot + 1
            } else {
                slot.saturating_sub(1)
            };
            &w.delta_h[neighbor]
        } else {
            return Err(FepError::InvalidInput(format!(
                "{}: contains neither dH/dλ nor ΔH columns",
                w.source
            )));
        };

        let eq = if auto_equilibrate {
            detect_equilibration(series, None)
        } else {
            let g = crate::timeseries::statistical_inefficiency(series, 3);
            crate::timeseries::EquilibrationResult {
                t0: 0,
                g,
                n_eff: (series.len() as f64) / g,
                discarded_fraction: 0.0,
            }
        };

        let trimmed = &series[eq.t0..];
        let plateau = block_plateau_diagnostic(trimmed, 0.05);
        let stride = if subsample {
            (eq.g.ceil() as usize).max(1)
        } else {
            1
        };
        trim_indices.push((eq.t0, stride));
        rec_blocks.push(plateau.recommended_block_length);

        let n = trimmed.len().max(1);
        let mean_kj = trimmed.iter().sum::<f64>() / (n as f64);
        let var_kj = if n > 1 {
            trimmed.iter().map(|&x| (x - mean_kj).powi(2)).sum::<f64>() / ((n - 1) as f64)
        } else {
            0.0
        };

        if eq.n_eff < 20.0 {
            warnings.push(format!(
                "Window {slot} has low effective sample size N_eff = {:.1} (< 20)",
                eq.n_eff
            ));
        }
        if !plateau.plateaued && trimmed.len() >= 32 {
            warnings.push(format!(
                "Window {slot} block-averaging variance did not plateau (g_ac={:.2}, g_block_max={:.2})",
                plateau.g_autocorr, plateau.g_block_max
            ));
        }

        win_diags.push(WindowDiagnostic {
            state_index: w.state_index.unwrap_or(slot),
            lambdas: w.state_lambdas.clone(),
            n_frames_raw: w.n_frames(),
            final_time_ps: w.final_time_ps(),
            equilibration_t0: eq.t0,
            discarded_fraction: eq.discarded_fraction,
            g_autocorr: eq.g,
            g_block_max: plateau.g_block_max,
            n_eff: eq.n_eff,
            recommended_block_length: plateau.recommended_block_length,
            block_plateaued: plateau.plateaued,
            dhdl_mean_kcal: kj_to_kcal(mean_kj),
            dhdl_std_kcal: kj_to_kcal(var_kj.sqrt()),
            overlap_left: None,
            overlap_right: None,
        });
    }

    let ordered_owned: Vec<DhdlWindow> = ordered.iter().map(|&w| w.clone()).collect();
    let pooled = build_pooled_ukn(&ordered_owned, temperature_override_k, Some(&trim_indices))?;

    let mut effective_opts = mbar_options.clone();
    if effective_opts.n_bootstrap > 0 && effective_opts.block_lengths.is_none() {
        effective_opts.block_lengths = Some(if subsample {
            vec![1; k]
        } else {
            rec_blocks
        });
    }

    let mbar_res = mbar(&pooled.u_kn, &pooled.n_k, pooled.temperature_k, &effective_opts)?;
    if !mbar_res.converged {
        warnings.push(format!(
            "MBAR did not reach tol={:e} in {} iterations",
            effective_opts.tol, effective_opts.max_iterations
        ));
    }

    // Populate left/right overlaps on per-window diagnostics
    for i in 0..k {
        if i > 0 {
            win_diags[i].overlap_left = Some(mbar_res.overlap_matrix[i][i - 1]);
        }
        if i + 1 < k {
            win_diags[i].overlap_right = Some(mbar_res.overlap_matrix[i][i + 1]);
        }
    }

    let overlap_recommendations =
        diagnose_overlap(&mbar_res.overlap_matrix, &pooled.state_lambdas, 0.03, 0.10);
    for rec in &overlap_recommendations {
        warnings.push(rec.message.clone());
    }

    // Compute TI trapezoid if scalar lambdas are strictly increasing
    let scalar_lams: Vec<f64> = ordered.iter().map(|w| w.scalar_lambda()).collect();
    let strictly_inc = scalar_lams.windows(2).all(|w| w[1] > w[0]);
    let ti_trapezoid = if strictly_inc && ordered.iter().all(|w| !w.dhdl_total.is_empty()) {
        let dhdl_kcal_vecs: Vec<Vec<f64>> = ordered
            .iter()
            .enumerate()
            .map(|(i, w)| {
                let (t0, stride) = trim_indices[i];
                w.dhdl_total[t0..]
                    .iter()
                    .step_by(stride.max(1))
                    .map(|&v| kj_to_kcal(v))
                    .collect()
            })
            .collect();
        let refs: Vec<&[f64]> = dhdl_kcal_vecs.iter().map(|v| v.as_slice()).collect();
        let gs: Vec<f64> = win_diags
            .iter()
            .map(|d| if subsample { 1.0 } else { d.g_autocorr })
            .collect();
        ti(&scalar_lams, &refs, QuadratureRule::Trapezoid, Some(&gs)).ok()
    } else {
        None
    };

    // Forward vs Reverse convergence (10%, 20%, ..., 100%) — warm-started from full MBAR f_k
    let (convergence, max_fwd_rev_drift_kcal, split_spread, split_ests) = if compute_convergence {
        let fractions = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0];
        let conv = forward_reverse_convergence_warm(
            &pooled.u_kn,
            &pooled.n_k,
            pooled.temperature_k,
            &fractions,
            Some(&mbar_res.free_energies),
            Some((mbar_res.delta_g_kcal, mbar_res.analytical_sem_kcal)),
        );
        let drift = conv
            .iter()
            .filter(|c| c.fraction >= 0.4 && c.fraction < 0.99)
            .map(|c| (c.forward_dg_kcal - c.reverse_dg_kcal).abs())
            .fold(0.0_f64, f64::max);
        if drift > 0.5 {
            warnings.push(format!(
                "Forward/reverse time drift detected: max |ΔG_fwd - ΔG_rev| = {drift:.3} kcal/mol"
            ));
        }
        let (sp, ests) = split_history_consistency_warm(
            &pooled.u_kn,
            &pooled.n_k,
            pooled.temperature_k,
            2,
            Some(&mbar_res.free_energies),
        );
        (conv, drift, sp, ests)
    } else {
        (Vec::new(), 0.0, 0.0, Vec::new())
    };

    let total_frames_raw: usize = ordered.iter().map(|w| w.n_frames()).sum();
    let total_frames_used = pooled.n_total;

    Ok(FullLegAnalysis {
        temperature_k: pooled.temperature_k,
        n_windows: k,
        total_frames_raw,
        total_frames_used,
        mbar: mbar_res,
        ti_trapezoid,
        window_diagnostics: win_diags,
        overlap_recommendations,
        convergence,
        split_history_estimates_kcal: split_ests,
        split_history_spread_kcal: split_spread,
        max_fwd_rev_drift_kcal,
        warnings,
    })
}

fn slice_ukn_per_state<F>(
    u_kn: &[f64],
    n_k: &[usize],
    offsets: &[usize],
    n_total: usize,
    range_fn: F,
) -> (Vec<f64>, Vec<usize>)
where
    F: Fn(usize) -> (usize, usize),
{
    let k = n_k.len();
    let mut ranges = Vec::with_capacity(k);
    let mut nk_sub = Vec::with_capacity(k);
    for &ni in n_k {
        let (a, b) = range_fn(ni);
        ranges.push((a, b));
        nk_sub.push(b.saturating_sub(a));
    }
    let n_sub: usize = nk_sub.iter().sum();
    let mut u_sub = vec![0.0_f64; k * n_sub];
    for state in 0..k {
        let src_row = &u_kn[state * n_total..(state + 1) * n_total];
        let dst_row = &mut u_sub[state * n_sub..(state + 1) * n_sub];
        let mut dst_pos = 0usize;
        for w in 0..k {
            let (a, b) = ranges[w];
            let len = b - a;
            let src_start = offsets[w] + a;
            dst_row[dst_pos..dst_pos + len].copy_from_slice(&src_row[src_start..src_start + len]);
            dst_pos += len;
        }
    }
    (u_sub, nk_sub)
}
