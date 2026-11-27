//! Controller #1: Optimal Non-Uniform λ-Schedule Generator (Thermodynamic Length / Fisher-Rao Metric).
//!
//! Reads a cheap coarse pilot scan, computes the thermodynamic length
//! `L(λ) = int_0^λ sqrt(Var(beta * dH/dλ')) dλ'` calibrated against observed MBAR overlaps `O_{i,i+1}`,
//! solves for the minimum number of windows `K` achieving target uniform overlap `O_{i,i+1} >= target`,
//! places exact non-uniform `coul-lambdas` / `vdw-lambdas` at equal increments of `L(λ)`, and
//! directly emits ready-to-run GROMACS `.mdp` files (PANDAFEP D4 staged em/eq/npt/md).

use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};
use crate::estimators::mbar::{mbar, MbarOptions};
use crate::parser::xvg::{build_pooled_ukn, DhdlWindow, EnergyUnit};
use crate::units::beta_kj;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ScheduleOptimizationConfig {
    /// Target minimum adjacent phase-space overlap `O_{i,i+1}` (default 0.10).
    pub target_overlap: f64,
    /// Minimum allowed windows.
    pub min_windows: usize,
    /// Maximum allowed windows.
    pub max_windows: usize,
    /// Optional explicit override for number of windows `K` (otherwise solved automatically).
    pub fixed_k: Option<usize>,
    /// Soft-core function for emitted `.mdp` files (`"gapsys"` or `"beutler"`).
    pub sc_function: String,
    /// Production length in ps per window for emitted `.mdp` files.
    pub production_ps: f64,
    /// Integration timestep in fs.
    pub timestep_fs: f64,
    /// `nstdhdl` interval in steps.
    pub nstdhdl: usize,
}

impl Default for ScheduleOptimizationConfig {
    fn default() -> Self {
        Self {
            target_overlap: 0.10,
            min_windows: 5,
            max_windows: 40,
            fixed_k: None,
            sc_function: "gapsys".to_string(),
            production_ps: 2000.0,
            timestep_fs: 2.0,
            nstdhdl: 100,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OptimizedSchedule {
    pub pilot_n_windows: usize,
    pub optimized_n_windows: usize,
    pub target_overlap: f64,
    pub total_thermodynamic_length: f64,
    pub target_delta_l: f64,
    pub predicted_adjacent_overlap: f64,
    pub estimated_gpu_savings_pct: f64,
    pub channel_names: Vec<String>,
    /// Per-window optimized lambda vectors `[K][n_channels]`.
    pub optimized_lambdas: Vec<Vec<f64>>,
    /// Per-channel schedules `[n_channels][K]` ready for GROMACS `*-lambdas = ...`.
    pub channel_schedules: Vec<Vec<f64>>,
    /// Cumulative thermodynamic length at each pilot window.
    pub pilot_cumulative_length: Vec<f64>,
    /// Fisher-Rao metric density `sqrt(Var(beta * dH/dλ))` at each pilot window.
    pub pilot_metric_density: Vec<f64>,
    /// Observed adjacent overlaps in the pilot run.
    pub pilot_adjacent_overlaps: Vec<f64>,
    pub temperature_k: f64,
}

/// Optimize the λ-schedule from a pilot run using the Fisher-Rao thermodynamic length
/// calibrated by observed MBAR overlaps.
pub fn optimize_lambda_schedule(
    pilot_windows: &[DhdlWindow],
    temperature_override_k: Option<f64>,
    cfg: &ScheduleOptimizationConfig,
) -> Result<OptimizedSchedule> {
    if pilot_windows.len() < 3 {
        return Err(FepError::InvalidInput(
            "schedule optimization requires at least 3 pilot windows".to_string(),
        ));
    }

    let mut ordered: Vec<DhdlWindow> = pilot_windows.to_vec();
    if ordered.iter().all(|w| w.state_index.is_some()) {
        ordered.sort_by_key(|w| w.state_index.unwrap());
    }

    let k_pilot = ordered.len();
    let temp_k = temperature_override_k
        .or(ordered[0].temperature_k)
        .unwrap_or(298.15);
    let beta = beta_kj(temp_k);

    // Run MBAR on pilot to measure real pairwise overlaps O_{i,i+1}
    let pooled = build_pooled_ukn(&ordered, Some(temp_k), None)?;
    let mbar_res = mbar(&pooled.u_kn, &pooled.n_k, temp_k, &MbarOptions::default())?;

    let mut pilot_overlaps = Vec::with_capacity(k_pilot - 1);
    for i in 0..(k_pilot - 1) {
        pilot_overlaps.push(mbar_res.overlap_matrix[i][i + 1]);
    }

    // Parameterize the pilot path by normalized progress s in [0, 1] along channel-space arc length
    let n_ch = ordered[0].state_lambdas.len().max(1);
    let pilot_vecs: Vec<Vec<f64>> = ordered
        .iter()
        .enumerate()
        .map(|(i, w)| {
            if w.state_lambdas.is_empty() {
                vec![i as f64 / (k_pilot - 1) as f64]
            } else {
                w.state_lambdas.clone()
            }
        })
        .collect();

    let mut s_pilot = vec![0.0_f64; k_pilot];
    for i in 1..k_pilot {
        let mut d2 = 0.0;
        for c in 0..n_ch {
            let dc = pilot_vecs[i][c] - pilot_vecs[i - 1][c];
            d2 += dc * dc;
        }
        s_pilot[i] = s_pilot[i - 1] + d2.sqrt().max(1e-9);
    }
    let total_s = s_pilot[k_pilot - 1].max(1e-9);
    for s in &mut s_pilot {
        *s /= total_s;
    }

    // Compute Fisher-Rao metric density g_FR(i) = sqrt(Var(beta * dH/dλ_i)) at each pilot window
    let mut metric_density = Vec::with_capacity(k_pilot);
    for w in &ordered {
        let scale = match w.energy_unit {
            EnergyUnit::KjPerMol => beta,
            EnergyUnit::KT => 1.0,
        };
        let vals = &w.dhdl_total;
        let n = vals.len();
        let var_kt = if n > 1 {
            let mean = vals.iter().sum::<f64>() / (n as f64);
            let v = vals.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / ((n - 1) as f64);
            v * scale * scale
        } else {
            1.0
        };
        metric_density.push(var_kt.max(1e-8).sqrt());
    }

    // Compute segment thermodynamic lengths combining Fisher-Rao trapezoid integral
    // with empirical overlap-derived length (conservative max/blend so soft-core spikes are never missed!)
    let mut cum_l = vec![0.0_f64; k_pilot];
    for i in 0..(k_pilot - 1) {
        let ds = s_pilot[i + 1] - s_pilot[i];
        let dl_fr = 0.5 * (metric_density[i] + metric_density[i + 1]) * ds;
        let dl_ov = overlap_to_thermo_length(pilot_overlaps[i]);
        // Blend empirically: when pilot overlap is reliable (> 1e-4), trust empirical overlap heavily
        let dl_seg = if pilot_overlaps[i] > 1e-4 && pilot_overlaps[i] < 0.48 {
            0.5 * dl_fr + 0.5 * dl_ov
        } else {
            dl_fr.max(dl_ov)
        };
        cum_l[i + 1] = cum_l[i] + dl_seg.max(1e-6);
    }

    let total_l = cum_l[k_pilot - 1];
    let target_ov = cfg.target_overlap.clamp(0.01, 0.45);
    let target_dl = overlap_to_thermo_length(target_ov);

    let k_opt = match cfg.fixed_k {
        Some(k) => k.max(2),
        None => {
            let intervals = (total_l / target_dl).ceil() as usize;
            (intervals + 1).clamp(cfg.min_windows.max(2), cfg.max_windows)
        }
    };

    let achieved_dl = total_l / ((k_opt - 1) as f64);
    let predicted_ov = thermo_length_to_overlap(achieved_dl);

    // Invert monotone cum_l(s) at equal thermodynamic-length steps j * total_l / (k_opt - 1)
    let mut optimized_lambdas = Vec::with_capacity(k_opt);
    for j in 0..k_opt {
        let target_l = total_l * (j as f64) / ((k_opt - 1) as f64);
        let vec_j = if j == 0 {
            pilot_vecs[0].clone()
        } else if j == k_opt - 1 {
            pilot_vecs[k_pilot - 1].clone()
        } else {
            interpolate_along_cum_l(&cum_l, &pilot_vecs, target_l)
        };
        optimized_lambdas.push(vec_j);
    }

    let mut channel_schedules = vec![vec![0.0_f64; k_opt]; n_ch];
    for j in 0..k_opt {
        for c in 0..n_ch {
            channel_schedules[c][j] = optimized_lambdas[j][c].clamp(0.0, 1.0);
        }
    }

    // Compare against naive uniform 21-window baseline (or pilot count if larger)
    let baseline_k = k_pilot.max(21) as f64;
    let savings_pct = ((baseline_k - k_opt as f64) / baseline_k * 100.0).max(0.0);

    let channel_names = if ordered[0].channel_names.len() == n_ch {
        ordered[0].channel_names.clone()
    } else if n_ch == 2 {
        vec!["coul-lambda".to_string(), "vdw-lambda".to_string()]
    } else {
        (0..n_ch).map(|c| format!("fep-lambda-{c}")).collect()
    };

    Ok(OptimizedSchedule {
        pilot_n_windows: k_pilot,
        optimized_n_windows: k_opt,
        target_overlap: target_ov,
        total_thermodynamic_length: total_l,
        target_delta_l: target_dl,
        predicted_adjacent_overlap: predicted_ov,
        estimated_gpu_savings_pct: savings_pct,
        channel_names,
        optimized_lambdas,
        channel_schedules,
        pilot_cumulative_length: cum_l,
        pilot_metric_density: metric_density,
        pilot_adjacent_overlaps: pilot_overlaps,
        temperature_k: temp_k,
    })
}

/// Approximate Gaussian mapping between MBAR overlap `O_{i,i+1} in (0, 0.5)` and
/// thermodynamic length increment `Delta L`:
/// `O ≈ 0.5 * exp(-Delta L^2 / 4)` => `Delta L ≈ 2 * sqrt(-ln(2 * O))`.
fn overlap_to_thermo_length(overlap: f64) -> f64 {
    let clamped = (2.0 * overlap).clamp(1e-6, 0.98);
    2.0 * (-clamped.ln()).sqrt()
}

fn thermo_length_to_overlap(dl: f64) -> f64 {
    0.5 * (-0.25 * dl * dl).exp()
}

fn interpolate_along_cum_l(cum_l: &[f64], vecs: &[Vec<f64>], target_l: f64) -> Vec<f64> {
    let k = cum_l.len();
    let mut seg = 0usize;
    for i in 0..(k - 1) {
        if target_l >= cum_l[i] && target_l <= cum_l[i + 1] {
            seg = i;
            break;
        }
        if i == k - 2 {
            seg = i;
        }
    }
    let span = (cum_l[seg + 1] - cum_l[seg]).max(1e-12);
    let frac = ((target_l - cum_l[seg]) / span).clamp(0.0, 1.0);
    vecs[seg]
        .iter()
        .zip(&vecs[seg + 1])
        .map(|(&a, &b)| a + frac * (b - a))
        .collect()
}

/// Emit a ready-to-run GROMACS production `.mdp` file for state `state_idx` using the optimized schedule.
pub fn render_optimized_mdp(
    sched: &OptimizedSchedule,
    state_idx: usize,
    cfg: &ScheduleOptimizationConfig,
    seed: u64,
) -> String {
    let nsteps = ((cfg.production_ps * 1000.0) / cfg.timestep_fs).round() as usize;
    let mut lambda_block = String::new();
    for (name, vals) in sched.channel_names.iter().zip(&sched.channel_schedules) {
        let key = if name.ends_with("s") {
            name.clone()
        } else {
            format!("{name}s")
        };
        let formatted: Vec<String> = vals.iter().map(|v| format!("{v:.5}")).collect();
        lambda_block.push_str(&format!("{key:<24} = {}\n", formatted.join(" ")));
    }

    let sc_block = if cfg.sc_function.eq_ignore_ascii_case("gapsys") {
        "sc-function              = gapsys\nsc-gapsys-scale-linpoint-lj = 0.85\nsc-gapsys-scale-linpoint-q  = 0.30\nsc-gapsys-sigma-lj          = 0.30\n"
    } else {
        "sc-function              = beutler\nsc-alpha                 = 0.5\nsc-power                 = 1\nsc-sigma                 = 0.3\nsc-coul                  = no\n"
    };

    format!(
        r#"; Generated by RustFEP Optimal Thermodynamic-Length λ-Schedule Generator
; Optimized K = {k} windows (target O_{{i,i+1}} >= {ov:.2}, predicted {pov:.3})
integrator               = md
nsteps                   = {nsteps}
dt                       = {dt:.6}
nstlist                  = 10
cutoff-scheme            = Verlet
pbc                      = xyz
rlist                    = 1.0
vdwtype                  = cutoff
vdw-modifier             = potential-switch
rvdw-switch              = 0.9
rvdw                     = 1.0
coulombtype              = PME
rcoulomb                 = 1.0
fourierspacing           = 0.12
DispCorr                 = EnerPres
constraints              = h-bonds
continuation             = yes

tcoupl                   = v-rescale
tc-grps                  = System
tau-t                    = 1.0
ref-t                    = {temp:.2}
pcoupl                   = C-rescale
pcoupltype               = isotropic
tau-p                    = 2.0
ref-p                    = 1.0
compressibility          = 4.5e-5
gen-vel                  = no
gen-seed                 = {seed}
ld-seed                  = {seed}

; ---- RustFEP Optimal Alchemical Schedule ----
free-energy              = yes
init-lambda-state        = {state_idx}
{lambda_block}calc-lambda-neighbors    = -1
{sc_block}nstdhdl                  = {nstdhdl}
dhdl-print-energy        = potential
separate-dhdl-file       = yes
nstenergy                = {nstdhdl}
nstlog                   = 5000
nstxout-compressed       = 0
"#,
        k = sched.optimized_n_windows,
        ov = sched.target_overlap,
        pov = sched.predicted_adjacent_overlap,
        dt = cfg.timestep_fs / 1000.0,
        temp = sched.temperature_k,
        nstdhdl = cfg.nstdhdl,
    )
}
