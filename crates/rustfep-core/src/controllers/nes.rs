//! Controller #5: Non-Equilibrium Switching (NES / Crooks / pmx-style) Engine.
//!
//! Computes forward (`0 -> 1`) and reverse (`1 -> 0`) fast-growth switching work integrals
//! `W = int_0^1 (dH/dλ) dλ` in parallel, solves Crooks Maximum-Likelihood BAR + Crooks
//! Gaussian Intersection (CGI) + seeded bootstrap uncertainty, computes dissipated work
//! `<W_diss>`, recommends the minimum switching duration, and generates GROMACS `delta-lambda`
//! fast-growth `.mdp` files.

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
#[cfg(feature = "parallel")]
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};
use crate::estimators::bar::bar_crooks;
use crate::parser::xvg::{DhdlWindow, EnergyUnit};
use crate::units::{beta_kj, kj_to_kcal, kt_kcal};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NesResult {
    pub temperature_k: f64,
    pub n_forward: usize,
    pub n_reverse: usize,
    /// Crooks Maximum-Likelihood BAR ΔG in kcal/mol.
    pub delta_g_bar_kcal: f64,
    /// Analytical BAR standard error in kcal/mol.
    pub bar_sem_kcal: f64,
    /// Seeded bootstrap standard error in kcal/mol.
    pub bootstrap_sem_kcal: f64,
    /// Crooks Gaussian Intersection (CGI) ΔG estimate in kcal/mol (sanity check).
    pub delta_g_cgi_kcal: f64,
    /// Forward mean work `<W_F>` in kcal/mol.
    pub mean_w_fwd_kcal: f64,
    /// Reverse mean work `<W_R>` in kcal/mol (`1 -> 0`).
    pub mean_w_rev_kcal: f64,
    /// Forward dissipated work `<W_F> - ΔG` in kcal/mol.
    pub dissipated_work_fwd_kcal: f64,
    /// Reverse dissipated work `<W_R> + ΔG` in kcal/mol.
    pub dissipated_work_rev_kcal: f64,
    /// Average dissipated work in kT.
    pub mean_dissipated_work_kt: f64,
    /// Current switching duration in ps (inferred from trajectory duration).
    pub current_switch_ps: f64,
    /// Recommended minimum switching duration in ps to achieve `<W_diss> <= target_wdiss_kt`.
    pub recommended_switch_ps: f64,
    pub work_fwd_kcal: Vec<f64>,
    pub work_rev_kcal: Vec<f64>,
}

/// Integrate fast-growth switching work `W = int_0^1 (dH/dλ) dλ` from a single `dhdl.xvg`
/// trajectory where λ varies linearly from 0 -> 1 (`forward = true`) or 1 -> 0 (`forward = false`).
///
/// Returns work in kT units AND trajectory duration in ps.
pub fn integrate_switching_work(window: &DhdlWindow, temperature_k: f64, forward: bool) -> Result<(f64, f64)> {
    let n = window.dhdl_total.len();
    if n < 2 {
        return Err(FepError::InvalidInput(format!(
            "{}: switching trajectory needs >= 2 frames",
            window.source
        )));
    }
    let t_start = window.time_ps[0];
    let t_end = window.time_ps[n - 1];
    let duration_ps = (t_end - t_start).abs();
    if duration_ps <= 0.0 {
        return Err(FepError::InvalidInput(format!(
            "{}: zero switching duration",
            window.source
        )));
    }

    // Trapezoidal integral over time normalized by duration:
    // For forward (0 -> 1): dλ/dt = +1/T => W_F = +(1/T) * int (dH/dλ) dt
    // For reverse (1 -> 0): dλ/dt = -1/T => W_R = -(1/T) * int (dH/dλ) dt
    let mut integral = 0.0;
    for i in 0..(n - 1) {
        let dt = window.time_ps[i + 1] - window.time_ps[i];
        integral += 0.5 * (window.dhdl_total[i] + window.dhdl_total[i + 1]) * dt;
    }
    let work_raw = (integral / duration_ps) * if forward { 1.0 } else { -1.0 };
    let work_kt = match window.energy_unit {
        EnergyUnit::KjPerMol => work_raw * beta_kj(temperature_k),
        EnergyUnit::KT => work_raw,
    };
    Ok((work_kt, duration_ps))
}

/// Analyze a set of forward and reverse Non-Equilibrium Switching trajectories (or pre-integrated works).
pub fn analyze_nes_windows(
    fwd_windows: &[DhdlWindow],
    rev_windows: &[DhdlWindow],
    temperature_override_k: Option<f64>,
    n_bootstrap: usize,
    bootstrap_seed: u64,
    target_wdiss_kt: f64,
) -> Result<NesResult> {
    if fwd_windows.is_empty() || rev_windows.is_empty() {
        return Err(FepError::InvalidInput(
            "NES requires both forward and reverse trajectories".to_string(),
        ));
    }
    let temp_k = temperature_override_k
        .or(fwd_windows[0].temperature_k)
        .unwrap_or(298.15);

    #[cfg(feature = "parallel")]
    let fwd_res: Result<Vec<(f64, f64)>> = fwd_windows
        .par_iter()
        .map(|w| integrate_switching_work(w, temp_k, true))
        .collect();
    #[cfg(not(feature = "parallel"))]
    let fwd_res: Result<Vec<(f64, f64)>> = fwd_windows
        .iter()
        .map(|w| integrate_switching_work(w, temp_k, true))
        .collect();

    #[cfg(feature = "parallel")]
    let rev_res: Result<Vec<(f64, f64)>> = rev_windows
        .par_iter()
        .map(|w| integrate_switching_work(w, temp_k, false))
        .collect();
    #[cfg(not(feature = "parallel"))]
    let rev_res: Result<Vec<(f64, f64)>> = rev_windows
        .iter()
        .map(|w| integrate_switching_work(w, temp_k, false))
        .collect();

    let fwd_pairs = fwd_res?;
    let rev_pairs = rev_res?;

    let w_fwd_kt: Vec<f64> = fwd_pairs.iter().map(|(w, _)| *w).collect();
    let w_rev_kt: Vec<f64> = rev_pairs.iter().map(|(w, _)| *w).collect();
    let switch_ps = fwd_pairs.iter().map(|(_, t)| *t).sum::<f64>() / (fwd_pairs.len() as f64);

    analyze_nes_works(
        &w_fwd_kt,
        &w_rev_kt,
        temp_k,
        switch_ps,
        n_bootstrap,
        bootstrap_seed,
        target_wdiss_kt,
    )
}

/// Solve Crooks Maximum-Likelihood BAR + CGI + bootstrap directly from work arrays (in kT).
pub fn analyze_nes_works(
    w_fwd_kt: &[f64],
    w_rev_kt: &[f64],
    temperature_k: f64,
    current_switch_ps: f64,
    n_bootstrap: usize,
    bootstrap_seed: u64,
    target_wdiss_kt: f64,
) -> Result<NesResult> {
    let kt = kt_kcal(temperature_k);
    let bar = bar_crooks(w_fwd_kt, w_rev_kt, temperature_k)?;

    let mean_wf = w_fwd_kt.iter().sum::<f64>() / (w_fwd_kt.len() as f64);
    let mean_wr = w_rev_kt.iter().sum::<f64>() / (w_rev_kt.len() as f64);
    // Note: Crooks convention has P_F(W) / P_R(-W) = exp(W - df), so reverse distribution is centered at -mean_wr
    let neg_mean_wr = -mean_wr;
    let var_f = variance(w_fwd_kt, mean_wf);
    let var_r = variance(w_rev_kt, mean_wr);
    let cgi_df = crooks_gaussian_intersection(mean_wf, var_f, neg_mean_wr, var_r);

    // Seeded bootstrap over switching work draws
    let n_boot = n_bootstrap.max(10);
    let mut rng = ChaCha8Rng::seed_from_u64(bootstrap_seed);
    let mut boot_dgs = Vec::with_capacity(n_boot);
    let nf = w_fwd_kt.len();
    let nr = w_rev_kt.len();
    let mut bf = vec![0.0; nf];
    let mut br = vec![0.0; nr];
    for _ in 0..n_boot {
        for slot in &mut bf {
            *slot = w_fwd_kt[rng.gen_range(0..nf)];
        }
        for slot in &mut br {
            *slot = w_rev_kt[rng.gen_range(0..nr)];
        }
        if let Ok(b) = bar_crooks(&bf, &br, temperature_k) {
            boot_dgs.push(b.delta_g_kcal);
        }
    }
    let boot_sem = if boot_dgs.len() >= 2 {
        let m = boot_dgs.iter().sum::<f64>() / (boot_dgs.len() as f64);
        variance(&boot_dgs, m).sqrt()
    } else {
        bar.uncertainty_kcal
    };

    let wdiss_f_kt = (mean_wf - bar.delta_f).max(0.0);
    let wdiss_r_kt = (mean_wr + bar.delta_f).max(0.0);
    let mean_wdiss_kt = 0.5 * (wdiss_f_kt + wdiss_r_kt);

    // Linear-response near-equilibrium scaling: <W_diss> ~ C / t_switch
    // => t_opt = t_current * (<W_diss> / target_wdiss)
    let rec_ps = if mean_wdiss_kt > 1e-6 && target_wdiss_kt > 0.0 {
        (current_switch_ps * (mean_wdiss_kt / target_wdiss_kt)).clamp(10.0, 2000.0)
    } else {
        current_switch_ps
    };

    Ok(NesResult {
        temperature_k,
        n_forward: nf,
        n_reverse: nr,
        delta_g_bar_kcal: bar.delta_g_kcal,
        bar_sem_kcal: bar.uncertainty_kcal,
        bootstrap_sem_kcal: boot_sem,
        delta_g_cgi_kcal: cgi_df * kt,
        mean_w_fwd_kcal: mean_wf * kt,
        mean_w_rev_kcal: mean_wr * kt,
        dissipated_work_fwd_kcal: wdiss_f_kt * kt,
        dissipated_work_rev_kcal: wdiss_r_kt * kt,
        mean_dissipated_work_kt: mean_wdiss_kt,
        current_switch_ps,
        recommended_switch_ps: rec_ps,
        work_fwd_kcal: w_fwd_kt.iter().map(|&w| w * kt).collect(),
        work_rev_kcal: w_rev_kt.iter().map(|&w| w * kt).collect(),
    })
}

/// Emit GROMACS fast-growth Non-Equilibrium Switching `.mdp` file (`forward = true` for 0->1, `false` for 1->0).
pub fn render_nes_mdp(
    switch_ps: f64,
    timestep_fs: f64,
    temperature_k: f64,
    forward: bool,
) -> String {
    let nsteps = ((switch_ps * 1000.0) / timestep_fs).round().max(1.0) as usize;
    let init_lam = if forward { 0.0 } else { 1.0 };
    let delta_lam = if forward {
        1.0 / (nsteps as f64)
    } else {
        -1.0 / (nsteps as f64)
    };
    let dir = if forward { "forward (0 -> 1)" } else { "reverse (1 -> 0)" };
    let _ = kj_to_kcal(1.0);
    format!(
        r#"; Generated by RustFEP Non-Equilibrium Switching (NES / Crooks) Engine — {dir}
integrator               = md
nsteps                   = {nsteps}
dt                       = {dt:.6}
cutoff-scheme            = Verlet
pbc                      = xyz
coulombtype              = PME
rcoulomb                 = 1.0
rvdw                     = 1.0
constraints              = h-bonds
continuation             = yes

tcoupl                   = v-rescale
tc-grps                  = System
tau-t                    = 1.0
ref-t                    = {temperature_k:.2}
pcoupl                   = C-rescale
pcoupltype               = isotropic
tau-p                    = 2.0
ref-p                    = 1.0
compressibility          = 4.5e-5
gen-vel                  = no

; ---- Fast-Growth Alchemical Switching ----
free-energy              = yes
init-lambda              = {init_lam:.1}
delta-lambda             = {delta_lam:.10e}
sc-function              = gapsys
sc-gapsys-scale-linpoint-lj = 0.85
sc-gapsys-scale-linpoint-q  = 0.30
sc-gapsys-sigma-lj          = 0.30
nstdhdl                  = 10
separate-dhdl-file       = yes
nstxout-compressed       = 0
"#,
        dt = timestep_fs / 1000.0,
    )
}

fn variance(xs: &[f64], mean: f64) -> f64 {
    if xs.len() < 2 {
        return 0.0;
    }
    xs.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / ((xs.len() - 1) as f64)
}

fn crooks_gaussian_intersection(mf: f64, vf: f64, mr: f64, vr: f64) -> f64 {
    let sf = vf.max(1e-12).sqrt();
    let sr = vr.max(1e-12).sqrt();
    if (vf - vr).abs() < 1e-8 * (vf + vr).max(1.0) {
        return 0.5 * (mf + mr);
    }
    // Intersection of N(mf, vf) and N(mr, vr) lying between mf and mr
    let a = 1.0 / (2.0 * vr) - 1.0 / (2.0 * vf);
    let b = mf / vf - mr / vr;
    let c = (mr * mr) / (2.0 * vr) - (mf * mf) / (2.0 * vf) + (sr / sf).ln();
    let disc = (b * b - 4.0 * a * c).max(0.0).sqrt();
    let r1 = (-b + disc) / (2.0 * a);
    let r2 = (-b - disc) / (2.0 * a);
    let mid = 0.5 * (mf + mr);
    if (r1 - mid).abs() < (r2 - mid).abs() {
        r1
    } else {
        r2
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn test_crooks_nes_exact_gaussian_fluctuation_theorem() {
        // Exact Crooks Gaussian test: W_F ~ N(df + wd, 2*wd), W_R ~ N(-df + wd, 2*wd)
        let exact_df = 4.2_f64; // kT
        let wd = 1.5_f64;       // kT dissipated work
        let sigma = (2.0 * wd).sqrt();
        let mut rng = ChaCha8Rng::seed_from_u64(31415);
        let mut draw_norm = || {
            let u1: f64 = rng.gen::<f64>().max(1e-12);
            let u2: f64 = rng.gen::<f64>();
            (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
        };

        let w_f: Vec<f64> = (0..500).map(|_| exact_df + wd + sigma * draw_norm()).collect();
        let w_r: Vec<f64> = (0..500).map(|_| -exact_df + wd + sigma * draw_norm()).collect();
        let res = analyze_nes_works(&w_f, &w_r, 300.0, 50.0, 100, 42, 2.0).unwrap();
        let kt = kt_kcal(300.0);
        let exact_dg = exact_df * kt;
        assert!(
            (res.delta_g_bar_kcal - exact_dg).abs() < 3.0 * res.bar_sem_kcal.max(0.05),
            "NES BAR mismatch: got {:.3}, exact {:.3}",
            res.delta_g_bar_kcal,
            exact_dg
        );
        assert!(
            (res.mean_dissipated_work_kt - wd).abs() < 0.35,
            "dissipated work mismatch: got {:.3}, expected {:.3}",
            res.mean_dissipated_work_kt,
            wd
        );
    }
}
