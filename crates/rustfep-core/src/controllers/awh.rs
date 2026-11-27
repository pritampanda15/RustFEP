//! Controller #3: AWH-FEP & Expanded-Ensemble Pre-Conditioner.
//!
//! Solves approximate initial free energies `f_k^(0)` via MBAR on a short pilot run,
//! estimates the λ-space diffusion coefficient `D_λ` from autocorrelation times, and emits
//! ready-to-run pre-weighted GROMACS AWH (`awh1-dim1-coord-provider = fep-lambda`) and
//! Expanded-Ensemble (`free-energy = expanded`, `init-lambda-weights`) `.mdp` configurations
//! plus multi-walker `mpirun -multidir` commands.

use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};
use crate::estimators::mbar::{mbar, MbarOptions};
use crate::parser::xvg::{build_pooled_ukn, DhdlWindow};
use crate::timeseries::statistical_inefficiency;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AwhPreconditionConfig {
    /// Number of independent sharing walkers for multi-walker AWH (`mdrun -multidir`).
    pub n_walkers: usize,
    /// Production duration per walker in ns.
    pub production_ns: f64,
    /// Integration timestep in fs.
    pub timestep_fs: f64,
    /// Initial AWH error estimate in kJ/mol (smaller when pre-conditioned from pilot MBAR!).
    pub awh_error_init_kj: f64,
    /// Soft-core function (`"gapsys"` or `"beutler"`).
    pub sc_function: String,
}

impl Default for AwhPreconditionConfig {
    fn default() -> Self {
        Self {
            n_walkers: 4,
            production_ns: 10.0,
            timestep_fs: 2.0,
            awh_error_init_kj: 5.0,
            sc_function: "gapsys".to_string(),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AwhPreconditionResult {
    pub temperature_k: f64,
    pub n_states: usize,
    /// Initial dimensionless weights `init-lambda-weights` (= pilot MBAR `f_k` in kT).
    pub init_lambda_weights_kt: Vec<f64>,
    /// Estimated λ-space diffusion constant in `ps^-1` for `awh1-dim1-diffusion`.
    pub estimated_diffusion_per_ps: f64,
    pub channel_names: Vec<String>,
    pub channel_schedules: Vec<Vec<f64>>,
    pub awh_mdp: String,
    pub expanded_ensemble_mdp: String,
    pub multidir_command: String,
}

/// Generate pre-conditioned GROMACS AWH-FEP and Expanded-Ensemble `.mdp` files from pilot windows.
pub fn precondition_awh_and_ee(
    pilot_windows: &[DhdlWindow],
    temperature_override_k: Option<f64>,
    cfg: &AwhPreconditionConfig,
) -> Result<AwhPreconditionResult> {
    if pilot_windows.len() < 2 {
        return Err(FepError::InvalidInput(
            "AWH pre-conditioner requires at least 2 pilot windows".to_string(),
        ));
    }

    let mut ordered = pilot_windows.to_vec();
    if ordered.iter().all(|w| w.state_index.is_some()) {
        ordered.sort_by_key(|w| w.state_index.unwrap());
    }

    let pooled = build_pooled_ukn(&ordered, temperature_override_k, None)?;
    let mbar_res = mbar(&pooled.u_kn, &pooled.n_k, pooled.temperature_k, &MbarOptions::default())?;

    // Estimate mean autocorrelation time tau_corr in ps across pilot windows
    let mut tau_sum = 0.0;
    for w in &ordered {
        let g = statistical_inefficiency(&w.dhdl_total, 3);
        let dt_ps = if w.time_ps.len() >= 2 {
            (w.time_ps[1] - w.time_ps[0]).abs().max(1e-4)
        } else {
            0.2
        };
        tau_sum += g * dt_ps;
    }
    let mean_tau_ps = (tau_sum / (ordered.len() as f64)).max(0.2);
    // Conservative GROMACS AWH diffusion along fep-lambda (in states^2 / ps -> normalized [0,1] / ps)
    // GROMACS recommends ~1e-3 to 5e-3 ps^-1 for fep-lambda depending on correlation time
    let k = pooled.k_states;
    let est_diffusion = (1.0 / (mean_tau_ps * (k as f64))).clamp(1e-4, 5e-2);

    let n_ch = pooled.state_lambdas[0].len().max(1);
    let mut channel_schedules = vec![vec![0.0; k]; n_ch];
    for (s, vec) in pooled.state_lambdas.iter().enumerate() {
        for c in 0..n_ch {
            channel_schedules[c][s] = vec[c];
        }
    }
    let channel_names = if pooled.channel_names.len() == n_ch {
        pooled.channel_names.clone()
    } else if n_ch == 2 {
        vec!["coul-lambda".to_string(), "vdw-lambda".to_string()]
    } else {
        (0..n_ch).map(|c| format!("fep-lambda-{c}")).collect()
    };

    let mut lambda_block = String::new();
    for (name, vals) in channel_names.iter().zip(&channel_schedules) {
        let key = if name.ends_with('s') {
            name.clone()
        } else {
            format!("{name}s")
        };
        let s: Vec<String> = vals.iter().map(|v| format!("{v:.5}")).collect();
        lambda_block.push_str(&format!("{key:<24} = {}\n", s.join(" ")));
    }

    let weights_str: Vec<String> = mbar_res
        .free_energies
        .iter()
        .map(|f| format!("{f:.4}"))
        .collect();
    let weights_line = weights_str.join(" ");

    let nsteps = ((cfg.production_ns * 1e6) / cfg.timestep_fs).round() as usize;
    let sc_block = if cfg.sc_function.eq_ignore_ascii_case("gapsys") {
        "sc-function              = gapsys\nsc-gapsys-scale-linpoint-lj = 0.85\nsc-gapsys-scale-linpoint-q  = 0.30\nsc-gapsys-sigma-lj          = 0.30\n"
    } else {
        "sc-function              = beutler\nsc-alpha                 = 0.5\nsc-power                 = 1\nsc-sigma                 = 0.3\n"
    };

    let awh_mdp = format!(
        r#"; Generated by RustFEP AWH-FEP Pre-Conditioner (GROMACS 2022+)
; Collapses {k} static λ-windows into {walkers} sharing GPU-saturated AWH walker(s)
integrator               = md
nsteps                   = {nsteps}
dt                       = {dt:.6}
cutoff-scheme            = Verlet
pbc                      = xyz
coulombtype              = PME
rcoulomb                 = 1.0
rvdw                     = 1.0
constraints              = h-bonds
tcoupl                   = v-rescale
tc-grps                  = System
tau-t                    = 1.0
ref-t                    = {temp:.2}
pcoupl                   = C-rescale
pcoupltype               = isotropic
tau-p                    = 2.0
ref-p                    = 1.0
compressibility          = 4.5e-5

; ---- Pre-conditioned Alchemical AWH ----
free-energy              = yes
init-lambda-state        = 0
{lambda_block}init-lambda-weights      = {weights_line}
calc-lambda-neighbors    = -1
{sc_block}nstdhdl                  = 100
separate-dhdl-file       = yes

awh                      = yes
awh-nbias                = 1
awh-nstout               = 5000
awh-nstsample            = 10
awh-nsamples-update      = 10
awh-potential            = convolved
awh-share-multisim       = {share}
awh1-ndim                = 1
awh1-error-init          = {err_init:.2}
awh1-growth              = exp-linear
awh1-equilibrate-histogram = yes
awh1-share-group         = {share_grp}
awh1-dim1-coord-provider = fep-lambda
awh1-dim1-start          = 0
awh1-dim1-end            = {last_state}
awh1-dim1-diffusion      = {est_diffusion:.5}
"#,
        walkers = cfg.n_walkers,
        dt = cfg.timestep_fs / 1000.0,
        temp = pooled.temperature_k,
        share = if cfg.n_walkers > 1 { "yes" } else { "no" },
        err_init = cfg.awh_error_init_kj,
        share_grp = if cfg.n_walkers > 1 { 1 } else { 0 },
        last_state = k - 1,
    );

    let expanded_ensemble_mdp = format!(
        r#"; Generated by RustFEP Expanded-Ensemble Pre-Conditioner
; Pre-weighted with pilot MBAR f_k^(0) for immediate flat-histogram sampling
integrator               = md
nsteps                   = {nsteps}
dt                       = {dt:.6}
cutoff-scheme            = Verlet
pbc                      = xyz
coulombtype              = PME
rcoulomb                 = 1.0
rvdw                     = 1.0
constraints              = h-bonds
tcoupl                   = v-rescale
tc-grps                  = System
tau-t                    = 1.0
ref-t                    = {temp:.2}
pcoupl                   = C-rescale
pcoupltype               = isotropic
tau-p                    = 2.0
ref-p                    = 1.0
compressibility          = 4.5e-5

; ---- Pre-weighted Expanded Ensemble ----
free-energy              = expanded
init-lambda-state        = 0
{lambda_block}init-lambda-weights      = {weights_line}
calc-lambda-neighbors    = -1
{sc_block}nstdhdl                  = 100
separate-dhdl-file       = yes

nstexpanded              = 100
lmc-stats                = wang-landau
lmc-move                 = metropolized-gibbs
lmc-weights-equil        = wl-delta
weight-equil-wl-delta    = 0.001
init-wl-delta            = 0.5
wl-scale                 = 0.8
wl-ratio                 = 0.8
symmetrized-transition-matrix = yes
"#,
        dt = cfg.timestep_fs / 1000.0,
        temp = pooled.temperature_k,
    );

    let dirs: Vec<String> = (0..cfg.n_walkers.max(1))
        .map(|w| format!("walker{w:02}"))
        .collect();
    let multidir_command = if cfg.n_walkers > 1 {
        format!(
            "mpirun -np {} gmx_mpi mdrun -multidir {} -s md.tpr -deffnm md -awh awh.xvg",
            cfg.n_walkers,
            dirs.join(" ")
        )
    } else {
        "gmx mdrun -s md.tpr -deffnm md -awh awh.xvg".to_string()
    };

    Ok(AwhPreconditionResult {
        temperature_k: pooled.temperature_k,
        n_states: k,
        init_lambda_weights_kt: mbar_res.free_energies,
        estimated_diffusion_per_ps: est_diffusion,
        channel_names,
        channel_schedules,
        awh_mdp,
        expanded_ensemble_mdp,
        multidir_command,
    })
}
