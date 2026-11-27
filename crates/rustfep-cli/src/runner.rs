//! End-to-end closed-loop GROMACS FEP orchestrator (`rustfep run`).
//!
//! Implements PANDAFEP architectural guarantees D4, D5, D8, and D9 directly in Rust:
//! - D4: Per-window staged preparation (`em` at each window's own λ -> `eq` NVT -> `npt` NPT -> `md`),
//!       stripping GPU offload flags from non-dynamical steepest-descent minimisation.
//! - D5: Judge production completeness by `md.xvg` simulated time (within 1.5 dhdl intervals),
//!       not exit code alone; bounded same-seed retries resuming from the latest checkpoint (`md/npt/eq.cpt`).
//! - D8: Batched `mpirun -multidir` across ALL stages (prep + production `-replex`) in HREX mode,
//!       never silently downgrading HREX to non-exchange serial execution.
//! - Closed-loop adaptive mode: Pilot scan -> Controller #1 Optimal Thermodynamic-Length λ-Schedule ->
//!       Production chunks -> Controller #2 Adaptive Early Stopping & Bottleneck Extension (`-cpi -nsteps`) ->
//!       Exact MBAR + Block Bootstrap + Interactive HTML Report + Provenance Stamp.

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use anyhow::{bail, Context, Result};
use clap::ValueEnum;
use serde::{Deserialize, Serialize};

use rustfep_core::controllers::adaptive::{evaluate_adaptive_step, AdaptiveConfig, WindowAction};
use rustfep_core::controllers::rest2::parse_gromacs_exchange_log;
use rustfep_core::controllers::schedule::{optimize_lambda_schedule, ScheduleOptimizationConfig};
use rustfep_core::diagnostics::analyze_leg;
use rustfep_core::estimators::mbar::MbarOptions;
use rustfep_core::parser::xvg::DhdlWindow;
use rustfep_core::provenance::ProvenanceStamp;
use rustfep_core::report::generate_html_report;

use crate::io::load_xvg_parallel;

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum, Serialize, Deserialize)]
pub enum RunMode {
    /// Pilot scan -> Thermodynamic-Length λ-optimization -> Adaptive Early-Stopping production loop
    Adaptive,
    /// Batched MPI -multidir across all stages (em/eq/npt/md) with Hamiltonian Replica Exchange (-replex)
    Hrex,
    /// Independent serial windows with staged prep + checkpoint-resuming crash recovery
    Serial,
}

#[derive(Debug, Clone)]
pub struct RunSpec {
    pub top: PathBuf,
    pub gro: PathBuf,
    pub posres_ref: Option<PathBuf>,
    pub workdir: PathBuf,
    pub mode: RunMode,
    pub temperature_k: f64,
    pub timestep_fs: f64,
    pub nstdhdl: usize,
    pub sc_function: String,
    pub cutoff_nm: f64,
    pub r_switch_nm: f64,
    pub constraints: String,
    pub minimise_steps: usize,
    pub nvt_ps: f64,
    pub npt_ps: f64,
    pub production_ps: f64,
    /// Pilot settings (used in `Adaptive` mode, or when `--pilot-ps > 0` in `Hrex` mode)
    pub pilot_windows: usize,
    pub pilot_ps: f64,
    pub target_overlap: f64,
    pub fixed_k: Option<usize>,
    /// Adaptive loop settings
    pub chunk_ps: f64,
    pub max_production_ps: f64,
    pub target_sigma_kcal: f64,
    pub sigma_inflation: f64,
    pub min_n_eff: f64,
    /// HREX settings
    pub replex_steps: usize,
    /// Hardware & execution flags
    pub ntomp: usize,
    pub nb: Option<String>,
    pub pme: Option<String>,
    pub gpu_id: Option<String>,
    pub maxwarn: usize,
    pub seed: u64,
    pub retries: usize,
    pub accept_complete_on_crash: bool,
    pub bootstrap: usize,
    pub dry_run: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MdpStage {
    Minimise,
    NvtEq,
    NptEq,
    Production,
}

/// Locate a standard `gmx` or `gmx_mpi` executable.
fn find_gmx_serial() -> Result<String> {
    if let Ok(p) = env::var("FEPPLUS_GMX") {
        if Path::new(&p).is_file() || which_in_path(&p).is_some() {
            return Ok(p);
        }
    }
    for cand in ["gmx", "gmx_mpi"] {
        if let Some(found) = which_in_path(cand) {
            return Ok(found);
        }
    }
    // Check workspace-local .gmx-mpi install (PANDAFEP convention)
    for local in [".gmx-mpi/bin/gmx_mpi", "../.gmx-mpi/bin/gmx_mpi"] {
        if Path::new(local).is_file() {
            return Ok(fs::canonicalize(local)?.display().to_string());
        }
    }
    bail!("GROMACS (`gmx` or `gmx_mpi`) not found on PATH or in .gmx-mpi/")
}

/// Locate `(mpirun, gmx_mpi)` explicitly — NEVER silently downgrades to thread-MPI (PANDAFEP D8).
fn find_gmx_mpi() -> Result<(String, String)> {
    let mut cands: Vec<(String, String)> = Vec::new();
    if let Ok(root) = env::var("FEPPLUS_GMX_MPI_ROOT") {
        cands.push((format!("{root}/bin/mpirun"), format!("{root}/bin/gmx_mpi")));
    }
    if let (Ok(mp), Ok(gx)) = (env::var("FEPPLUS_MPIRUN"), env::var("FEPPLUS_GMX_MPI")) {
        cands.push((mp, gx));
    }
    // Check PANDAFEP's local .gmx-mpi environment
    for base in [".gmx-mpi", "../.gmx-mpi"] {
        let mp = format!("{base}/bin/mpirun");
        let gx = format!("{base}/bin/gmx_mpi");
        if Path::new(&mp).is_file() && Path::new(&gx).is_file() {
            cands.push((
                fs::canonicalize(&mp)?.display().to_string(),
                fs::canonicalize(&gx)?.display().to_string(),
            ));
        }
    }
    cands.push(("mpirun".to_string(), "gmx_mpi".to_string()));

    for (mp, gx) in cands {
        let mp_ok = Path::new(&mp).is_file() || which_in_path(&mp).is_some();
        let gx_ok = Path::new(&gx).is_file() || which_in_path(&gx).is_some();
        if mp_ok && gx_ok {
            return Ok((mp, gx));
        }
    }
    bail!(
        "HREX (-multidir / -replex) requires an external MPI GROMACS (`gmx_mpi` + `mpirun`). \
         Refusing to silently downgrade to thread-MPI. Set FEPPLUS_GMX_MPI_ROOT or install .gmx-mpi."
    )
}

fn which_in_path(name: &str) -> Option<String> {
    let path_var = env::var_os("PATH")?;
    for dir in env::split_paths(&path_var) {
        let full = dir.join(name);
        if full.is_file() {
            return Some(full.display().to_string());
        }
    }
    None
}

fn uniform_schedule(k: usize) -> Vec<f64> {
    if k <= 1 {
        return vec![0.0];
    }
    (0..k).map(|i| (i as f64) / ((k - 1) as f64)).collect()
}

fn ps_to_steps(ps: f64, timestep_fs: f64) -> usize {
    ((ps * 1000.0) / timestep_fs).round().max(0.0) as usize
}

/// Render a stage-appropriate GROMACS `.mdp` file (PANDAFEP D4).
fn render_stage_mdp(
    spec: &RunSpec,
    coul_lambdas: &[f64],
    vdw_lambdas: &[f64],
    state: usize,
    stage: MdpStage,
    nsteps: usize,
    restart: bool,
) -> String {
    let fmt = |vals: &[f64]| -> String {
        vals.iter()
            .map(|v| format!("{v:.5}"))
            .collect::<Vec<_>>()
            .join(" ")
    };

    let sc_block = if spec.sc_function.eq_ignore_ascii_case("gapsys") {
        "sc-function                 = gapsys\nsc-gapsys-scale-linpoint-lj = 0.85\nsc-gapsys-scale-linpoint-q  = 0.30\nsc-gapsys-sigma-lj          = 0.30"
    } else {
        "sc-function                 = beutler\nsc-alpha                    = 0.5\nsc-power                    = 1\nsc-sigma                    = 0.3\nsc-coul                     = no"
    };

    let vdw_mod = if spec.r_switch_nm < spec.cutoff_nm {
        format!(
            "vdw-modifier             = potential-switch\nrvdw-switch              = {:.5}",
            spec.r_switch_nm
        )
    } else {
        "vdw-modifier             = none".to_string()
    };

    let seed = spec.seed + 1000 * (state as u64) + match stage {
        MdpStage::Minimise => 0,
        MdpStage::NvtEq => 7,
        MdpStage::NptEq => 13,
        MdpStage::Production => 29,
    };

    if stage == MdpStage::Minimise {
        return format!(
            r#"; Generated by RustFEP Orchestrator (D4: per-window minimisation at own λ)
integrator               = steep
nsteps                   = {nsteps}
emtol                    = 100.0
nstlist                  = 10
cutoff-scheme            = Verlet
pbc                      = xyz
rlist                    = {rc:.5}
vdwtype                  = cutoff
{vdw_mod}
rvdw                     = {rc:.5}
coulombtype              = PME
rcoulomb                 = {rc:.5}
fourierspacing           = 0.12
DispCorr                 = no
constraints              = {constraints}

; ---- alchemy ----
free-energy              = yes
init-lambda-state        = {state}
coul-lambdas             = {coul}
vdw-lambdas              = {vdw}
calc-lambda-neighbors    = -1
{sc_block}
nstdhdl                  = {nstdhdl}
separate-dhdl-file       = yes
nstlog                   = 500
nstxout-compressed       = 0
"#,
            rc = spec.cutoff_nm,
            constraints = spec.constraints,
            coul = fmt(coul_lambdas),
            vdw = fmt(vdw_lambdas),
            nstdhdl = spec.nstdhdl,
        );
    }

    let pressure_block = match stage {
        MdpStage::NptEq | MdpStage::Production => {
            "pcoupl                   = C-rescale\npcoupltype               = isotropic\ntau-p                    = 2.0\nref-p                    = 1.0\ncompressibility          = 4.5e-5\n"
        }
        _ => "pcoupl                   = no\n",
    };

    let stage_label = match stage {
        MdpStage::Minimise => "minimisation",
        MdpStage::NvtEq => "NVT equilibration",
        MdpStage::NptEq => "NPT equilibration",
        MdpStage::Production => "production",
    };

    format!(
        r#"; Generated by RustFEP Orchestrator ({stage_label})
integrator               = md
nsteps                   = {nsteps}
dt                       = {dt:.6}
nstlist                  = 10
cutoff-scheme            = Verlet
pbc                      = xyz
rlist                    = {rc:.5}
vdwtype                  = cutoff
{vdw_mod}
rvdw                     = {rc:.5}
coulombtype              = PME
rcoulomb                 = {rc:.5}
fourierspacing           = 0.12
DispCorr                 = no
constraints              = {constraints}
continuation             = {cont}

tcoupl                   = v-rescale
tc-grps                  = System
tau-t                    = 1.0
ref-t                    = {temp:.4}
{pressure_block}gen-vel                  = {gen_vel}
gen-temp                 = {temp:.4}
gen-seed                 = {seed}
ld-seed                  = {seed}

; ---- alchemy ----
free-energy              = yes
init-lambda-state        = {state}
coul-lambdas             = {coul}
vdw-lambdas              = {vdw}
calc-lambda-neighbors    = -1
{sc_block}
nstdhdl                  = {nstdhdl}
dhdl-print-energy        = potential
separate-dhdl-file       = yes
nstenergy                = {nstdhdl}
nstlog                   = 5000
nstxout-compressed       = 0
"#,
        dt = spec.timestep_fs / 1000.0,
        rc = spec.cutoff_nm,
        constraints = spec.constraints,
        cont = if restart { "yes" } else { "no" },
        temp = spec.temperature_k,
        gen_vel = if restart { "no" } else { "yes" },
        coul = fmt(coul_lambdas),
        vdw = fmt(vdw_lambdas),
        nstdhdl = spec.nstdhdl,
    )
}

fn run_cmd(prog: &str, args: &[String], cwd: &Path, label: &str, dry_run: bool) -> Result<()> {
    if dry_run {
        println!("  [dry-run] ({}) {prog} {}", cwd.display(), args.join(" "));
        return Ok(());
    }
    let output = Command::new(prog)
        .args(args)
        .current_dir(cwd)
        .output()
        .with_context(|| format!("failed to spawn {prog} ({label})"))?;
    if !output.status.success() {
        let stderr = String::from_utf8_lossy(&output.stderr);
        let stdout = String::from_utf8_lossy(&output.stdout);
        let tail = if !stderr.is_empty() { stderr } else { stdout };
        let start = tail.len().saturating_sub(2500);
        bail!(
            "{label} failed (exit {:?}):\n{}",
            output.status.code(),
            &tail[start..]
        );
    }
    Ok(())
}

/// Check that `md.xvg` covers the requested production length (PANDAFEP D5).
fn assert_window_complete(xvg_path: &Path, want_ps: f64, spec: &RunSpec) -> Result<DhdlWindow> {
    if !xvg_path.is_file() {
        bail!("production output {} does not exist", xvg_path.display());
    }
    let wins = load_xvg_parallel(&[xvg_path.to_path_buf()])?;
    let w = wins.into_iter().next().unwrap();
    let tol_ps = 1.5 * (spec.nstdhdl as f64) * spec.timestep_fs / 1000.0;
    if w.final_time_ps() + tol_ps < want_ps {
        bail!(
            "INCOMPLETE window {}: md.xvg reached {:.3} ps of {:.3} ps requested",
            xvg_path.display(),
            w.final_time_ps(),
            want_ps
        );
    }
    Ok(w)
}

fn production_mdrun_flags(spec: &RunSpec, include_gpu: bool, is_mpi: bool) -> Vec<String> {
    let mut flags = Vec::new();
    if !is_mpi {
        // Thread-MPI gmx requires explicit -ntmpi 1 whenever -ntomp is set on a GPU host
        flags.push("-ntmpi".to_string());
        flags.push("1".to_string());
    }
    flags.push("-ntomp".to_string());
    flags.push(spec.ntomp.to_string());
    if include_gpu {
        if let Some(nb) = &spec.nb {
            flags.push("-nb".to_string());
            flags.push(nb.clone());
        }
        if let Some(pme) = &spec.pme {
            flags.push("-pme".to_string());
            flags.push(pme.clone());
        }
        if let Some(gid) = &spec.gpu_id {
            flags.push("-gpu_id".to_string());
            flags.push(gid.clone());
        }
    } else {
        // D4: Steepest descent must stay cleanly on CPU (never touch GPU PME/NB)
        flags.push("-nb".to_string());
        flags.push("cpu".to_string());
    }
    flags
}

/// Run a single window through staged preparation (em -> eq -> npt) + production with D5 crash recovery.
fn run_serial_window(
    gmx: &str,
    spec: &RunSpec,
    coul_lambdas: &[f64],
    vdw_lambdas: &[f64],
    state: usize,
    state_dir: &Path,
    prod_ps: f64,
) -> Result<()> {
    fs::create_dir_all(state_dir)?;
    let state_dir = fs::canonicalize(state_dir)?;
    let state_dir = state_dir.as_path();
    let top = fs::canonicalize(&spec.top)?;
    let gro = fs::canonicalize(&spec.gro)?;
    let ref_arg: Vec<String> = match &spec.posres_ref {
        Some(r) => vec!["-r".to_string(), fs::canonicalize(r)?.display().to_string()],
        None => Vec::new(),
    };
    let min_flags = production_mdrun_flags(spec, false, false); // D4: never pass GPU offload to steep!
    let md_flags = production_mdrun_flags(spec, true, false);

    let grompp = |mdp: &str, coord: &Path, cpt: Option<&Path>, tpr: &str| -> Result<()> {
        let mut args = vec![
            "-quiet".into(),
            "grompp".into(),
            "-f".into(),
            mdp.into(),
            "-c".into(),
            coord.display().to_string(),
            "-p".into(),
            top.display().to_string(),
        ];
        args.extend(ref_arg.clone());
        if let Some(c) = cpt {
            args.push("-t".into());
            args.push(c.display().to_string());
        }
        args.extend([
            "-o".into(),
            tpr.into(),
            "-maxwarn".into(),
            spec.maxwarn.to_string(),
        ]);
        run_cmd(
            gmx,
            &args,
            state_dir,
            &format!("grompp ({tpr}, state {state})"),
            spec.dry_run,
        )
    };

    let mdrun_stage = |tpr: &str, deffnm: &str, extra: &[String], cpt: Option<&str>| -> Result<()> {
        let mut args = vec![
            "-quiet".into(),
            "mdrun".into(),
            "-s".into(),
            tpr.into(),
            "-deffnm".into(),
            deffnm.into(),
            "-cpt".into(),
            "5".into(),
        ];
        if let Some(c) = cpt {
            args.push("-cpi".into());
            args.push(c.into());
        }
        args.extend(extra.iter().cloned());
        run_cmd(
            gmx,
            &args,
            state_dir,
            &format!("mdrun ({deffnm}, state {state})"),
            spec.dry_run,
        )
    };

    // 1. Minimisation at this window's own lambda
    let mut cur_gro = gro.clone();
    if spec.minimise_steps > 0 && !state_dir.join("em.gro").is_file() {
        let mdp = render_stage_mdp(
            spec,
            coul_lambdas,
            vdw_lambdas,
            state,
            MdpStage::Minimise,
            spec.minimise_steps,
            false,
        );
        fs::write(state_dir.join("em.mdp"), mdp)?;
        grompp("em.mdp", &cur_gro, None, "em.tpr")?;
        mdrun_stage("em.tpr", "em", &min_flags, None)?;
    }
    if state_dir.join("em.gro").is_file() {
        cur_gro = state_dir.join("em.gro");
    }

    // 2. NVT equilibration
    let nvt_steps = ps_to_steps(spec.nvt_ps, spec.timestep_fs);
    let mut prev_cpt: Option<PathBuf> = None;
    if nvt_steps > 0 && !state_dir.join("eq.gro").is_file() {
        let mdp = render_stage_mdp(
            spec,
            coul_lambdas,
            vdw_lambdas,
            state,
            MdpStage::NvtEq,
            nvt_steps,
            false,
        );
        fs::write(state_dir.join("eq.mdp"), mdp)?;
        grompp("eq.mdp", &cur_gro, None, "eq.tpr")?;
        mdrun_stage("eq.tpr", "eq", &md_flags, None)?;
    }
    if state_dir.join("eq.gro").is_file() {
        cur_gro = state_dir.join("eq.gro");
        if state_dir.join("eq.cpt").is_file() {
            prev_cpt = Some(state_dir.join("eq.cpt"));
        }
    }

    // 3. NPT equilibration
    let npt_steps = ps_to_steps(spec.npt_ps, spec.timestep_fs);
    if npt_steps > 0 && !state_dir.join("npt.gro").is_file() {
        let mdp = render_stage_mdp(
            spec,
            coul_lambdas,
            vdw_lambdas,
            state,
            MdpStage::NptEq,
            npt_steps,
            prev_cpt.is_some(),
        );
        fs::write(state_dir.join("npt.mdp"), mdp)?;
        grompp("npt.mdp", &cur_gro, prev_cpt.as_deref(), "npt.tpr")?;
        mdrun_stage("npt.tpr", "npt", &md_flags, None)?;
    }
    if state_dir.join("npt.gro").is_file() {
        cur_gro = state_dir.join("npt.gro");
        if state_dir.join("npt.cpt").is_file() {
            prev_cpt = Some(state_dir.join("npt.cpt"));
        }
    }

    // 4. Production with D5 crash recovery (same-seed checkpoint resume + dhdl length verification)
    let prod_steps = ps_to_steps(prod_ps, spec.timestep_fs);
    let mdp = render_stage_mdp(
        spec,
        coul_lambdas,
        vdw_lambdas,
        state,
        MdpStage::Production,
        prod_steps,
        prev_cpt.is_some(),
    );
    fs::write(state_dir.join("md.mdp"), mdp)?;
    grompp("md.mdp", &cur_gro, prev_cpt.as_deref(), "md.tpr")?;

    let mut attempt = 0usize;
    loop {
        let resume_cpt = if attempt > 0 && state_dir.join("md.cpt").is_file() {
            Some("md.cpt")
        } else {
            None
        };
        let res = mdrun_stage("md.tpr", "md", &md_flags, resume_cpt);
        if spec.dry_run {
            return Ok(());
        }
        match res {
            Ok(()) => {
                assert_window_complete(&state_dir.join("md.xvg"), prod_ps, spec)?;
                return Ok(());
            }
            Err(err) => {
                // D5: Judge by output, not exit code alone!
                if spec.accept_complete_on_crash
                    && assert_window_complete(&state_dir.join("md.xvg"), prod_ps, spec).is_ok()
                {
                    eprintln!(
                        "  [warn D5] state {state:02}: mdrun exited non-zero on teardown, \
                         but md.xvg reached full {prod_ps:.1} ps — accepting complete trajectory."
                    );
                    return Ok(());
                }
                if attempt >= spec.retries {
                    return Err(err);
                }
                attempt += 1;
                eprintln!(
                    "  [retry {attempt}/{}] state {state:02}: resuming from checkpoint with same seed...",
                    spec.retries
                );
            }
        }
    }
}

/// Extend an existing window from its checkpoint `md.cpt` to a new total duration `new_total_ps`.
fn extend_serial_window(
    gmx: &str,
    spec: &RunSpec,
    state: usize,
    state_dir: &Path,
    new_total_ps: f64,
) -> Result<()> {
    let new_steps = ps_to_steps(new_total_ps, spec.timestep_fs);
    let md_flags = production_mdrun_flags(spec, true, false);
    let mut args = vec![
        "-quiet".into(),
        "mdrun".into(),
        "-s".into(),
        "md.tpr".into(),
        "-deffnm".into(),
        "md".into(),
        "-cpi".into(),
        "md.cpt".into(),
        "-nsteps".into(),
        new_steps.to_string(),
        "-append".into(),
        "-cpt".into(),
        "5".into(),
    ];
    args.extend(md_flags);
    run_cmd(
        gmx,
        &args,
        state_dir,
        &format!("mdrun extend (state {state} -> {new_total_ps:.1} ps)"),
        spec.dry_run,
    )?;
    if !spec.dry_run {
        assert_window_complete(&state_dir.join("md.xvg"), new_total_ps, spec)?;
    }
    Ok(())
}

/// Run all windows as batched MPI `-multidir` jobs across ALL stages (PANDAFEP D8).
fn run_hrex_leg(
    spec: &RunSpec,
    coul_lambdas: &[f64],
    vdw_lambdas: &[f64],
    leg_dir: &Path,
    prod_ps: f64,
) -> Result<Vec<PathBuf>> {
    let (mpirun, gmx_mpi) = find_gmx_mpi()?;
    let k = vdw_lambdas.len();
    fs::create_dir_all(leg_dir)?;
    let top = fs::canonicalize(&spec.top)?;
    let gro0 = fs::canonicalize(&spec.gro)?;
    let ref_arg: Vec<String> = match &spec.posres_ref {
        Some(r) => vec!["-r".to_string(), fs::canonicalize(r)?.display().to_string()],
        None => Vec::new(),
    };

    let mut dirs = Vec::with_capacity(k);
    for s in 0..k {
        let d = leg_dir.join(format!("state{s:02}"));
        fs::create_dir_all(&d)?;
        dirs.push(fs::canonicalize(&d)?);
    }

    let grompp_all = |mdp: &str, tpr: &str, coord_of: &dyn Fn(&Path) -> PathBuf, cpt_name: Option<&str>| -> Result<()> {
        for (s, d) in dirs.iter().enumerate() {
            let mut args = vec![
                "-quiet".into(),
                "grompp".into(),
                "-f".into(),
                mdp.into(),
                "-c".into(),
                coord_of(d).display().to_string(),
                "-p".into(),
                top.display().to_string(),
            ];
            args.extend(ref_arg.clone());
            if let Some(cname) = cpt_name {
                let cp = d.join(cname);
                if cp.is_file() {
                    args.push("-t".into());
                    args.push(cp.display().to_string());
                }
            }
            args.extend([
                "-o".into(),
                tpr.into(),
                "-maxwarn".into(),
                spec.maxwarn.to_string(),
            ]);
            run_cmd(
                &gmx_mpi,
                &args,
                d,
                &format!("grompp ({tpr}, state {s})"),
                spec.dry_run,
            )?;
        }
        Ok(())
    };

    let multi = |tpr: &str, deffnm: &str, replex: usize, include_gpu: bool, label: &str| -> Result<()> {
        println!("  [hrex] {label}: {k} replicas at once (-multidir)");
        let mut args = vec![
            "-np".into(),
            k.to_string(),
            gmx_mpi.clone(),
            "-quiet".into(),
            "mdrun".into(),
            "-multidir".into(),
        ];
        for d in &dirs {
            args.push(d.display().to_string());
        }
        args.extend([
            "-s".into(),
            tpr.into(),
            "-deffnm".into(),
            deffnm.into(),
            "-cpt".into(),
            "5".into(),
        ]);
        if replex > 0 {
            args.push("-replex".into());
            args.push(replex.to_string());
        }
        args.extend(production_mdrun_flags(spec, include_gpu, true));
        run_cmd(&mpirun, &args, leg_dir, label, spec.dry_run)
    };

    // 1. Batched EM (D4+D8: no GPU offload for steep)
    if spec.minimise_steps > 0 {
        for (s, d) in dirs.iter().enumerate() {
            fs::write(
                d.join("em.mdp"),
                render_stage_mdp(
                    spec,
                    coul_lambdas,
                    vdw_lambdas,
                    s,
                    MdpStage::Minimise,
                    spec.minimise_steps,
                    false,
                ),
            )?;
        }
        grompp_all("em.mdp", "em.tpr", &|_| gro0.clone(), None)?;
        multi("em.tpr", "em", 0, false, "minimisation at each λ")?;
    }

    // 2. Batched NVT
    let nvt_steps = ps_to_steps(spec.nvt_ps, spec.timestep_fs);
    if nvt_steps > 0 {
        for (s, d) in dirs.iter().enumerate() {
            fs::write(
                d.join("eq.mdp"),
                render_stage_mdp(spec, coul_lambdas, vdw_lambdas, s, MdpStage::NvtEq, nvt_steps, false),
            )?;
        }
        grompp_all(
            "eq.mdp",
            "eq.tpr",
            &|d| {
                let p = d.join("em.gro");
                if p.is_file() { p } else { gro0.clone() }
            },
            None,
        )?;
        multi("eq.tpr", "eq", 0, true, "NVT equilibration")?;
    }

    // 3. Batched NPT
    let npt_steps = ps_to_steps(spec.npt_ps, spec.timestep_fs);
    if npt_steps > 0 {
        for (s, d) in dirs.iter().enumerate() {
            let has_eq = d.join("eq.cpt").is_file();
            fs::write(
                d.join("npt.mdp"),
                render_stage_mdp(spec, coul_lambdas, vdw_lambdas, s, MdpStage::NptEq, npt_steps, has_eq),
            )?;
        }
        grompp_all(
            "npt.mdp",
            "npt.tpr",
            &|d| {
                if d.join("eq.gro").is_file() {
                    d.join("eq.gro")
                } else if d.join("em.gro").is_file() {
                    d.join("em.gro")
                } else {
                    gro0.clone()
                }
            },
            Some("eq.cpt"),
        )?;
        multi("npt.tpr", "npt", 0, true, "NPT equilibration")?;
    }

    // 4. Batched HREX Production
    let prod_steps = ps_to_steps(prod_ps, spec.timestep_fs);
    for (s, d) in dirs.iter().enumerate() {
        let restart = d.join("npt.cpt").is_file() || d.join("eq.cpt").is_file();
        fs::write(
            d.join("md.mdp"),
            render_stage_mdp(spec, coul_lambdas, vdw_lambdas, s, MdpStage::Production, prod_steps, restart),
        )?;
    }
    grompp_all(
        "md.mdp",
        "md.tpr",
        &|d| {
            if d.join("npt.gro").is_file() {
                d.join("npt.gro")
            } else if d.join("eq.gro").is_file() {
                d.join("eq.gro")
            } else if d.join("em.gro").is_file() {
                d.join("em.gro")
            } else {
                gro0.clone()
            }
        },
        Some("npt.cpt"),
    )?;
    multi(
        "md.tpr",
        "md",
        spec.replex_steps,
        true,
        &format!("HREX production ({prod_ps:.1} ps, replex={})", spec.replex_steps),
    )?;

    if !spec.dry_run {
        if let Ok(log_txt) = fs::read_to_string(dirs[0].join("md.log")) {
            if let Ok(stats) = parse_gromacs_exchange_log(&log_txt) {
                println!(
                    "  [hrex] Exchange audit: mean acceptance = {:.3}, min = {:.3}",
                    stats.mean_acceptance, stats.min_acceptance
                );
            }
        }
    }

    Ok(dirs.into_iter().map(|d| d.join("md.xvg")).collect())
}

/// Execute the complete closed-loop `rustfep run` workflow!
pub fn execute_run(spec: &RunSpec) -> Result<()> {
    fs::create_dir_all(&spec.workdir)?;
    println!("═══════════════════════════════════════════════════════════════");
    println!(
        " RustFEP End-to-End Engine | mode = {:?} | workdir = {}",
        spec.mode,
        spec.workdir.display()
    );
    println!("═══════════════════════════════════════════════════════════════");

    // Resolve provenance BEFORE dynamics (PANDAFEP D9 hard constraint #5!)
    let mut science = BTreeMap::new();
    science.insert("top".into(), spec.top.display().to_string());
    science.insert("gro".into(), spec.gro.display().to_string());
    science.insert("temperature_k".into(), format!("{:.2}", spec.temperature_k));
    science.insert("timestep_fs".into(), format!("{:.3}", spec.timestep_fs));
    science.insert("sc_function".into(), spec.sc_function.clone());
    science.insert("cutoff_nm".into(), format!("{:.3}", spec.cutoff_nm));

    let mut protocol = BTreeMap::new();
    protocol.insert("adaptive".into(), format!("{:?}", spec.mode));
    protocol.insert("production_ps".into(), format!("{:.2}", spec.production_ps));
    protocol.insert("replex".into(), spec.replex_steps.to_string());
    protocol.insert("n_bootstrap".into(), spec.bootstrap.to_string());
    let stamp = ProvenanceStamp::build("rustfep-v0.1.0", science, protocol)?;
    stamp.verify()?;
    fs::write(
        spec.workdir.join("provenance.json"),
        serde_json::to_string_pretty(&stamp)?,
    )?;
    println!(
        " Provenance verified before dynamics: science_hash={} | protocol_hash={}",
        &stamp.science_hash[..12],
        &stamp.protocol_hash[..12]
    );

    let xvg_paths: Vec<PathBuf> = match spec.mode {
        RunMode::Serial => {
            let gmx = find_gmx_serial()?;
            let k = spec.fixed_k.unwrap_or(spec.pilot_windows);
            let lam = uniform_schedule(k);
            let runs_dir = spec.workdir.join("runs");
            let mut paths = Vec::with_capacity(k);
            for s in 0..k {
                let sd = runs_dir.join(format!("state{s:02}"));
                println!("  [serial] Running window {s:02}/{k} (λ={:.4})...", lam[s]);
                run_serial_window(&gmx, spec, &lam, &lam, s, &sd, spec.production_ps)?;
                paths.push(sd.join("md.xvg"));
            }
            paths
        }

        RunMode::Hrex => {
            let k = spec.fixed_k.unwrap_or(spec.pilot_windows);
            let lam = uniform_schedule(k);
            run_hrex_leg(spec, &lam, &lam, &spec.workdir.join("runs"), spec.production_ps)?
        }

        RunMode::Adaptive => {
            let gmx = find_gmx_serial()?;
            // ---- STAGE 1: Coarse Pilot Scan ----
            let k_pilot = spec.pilot_windows.max(3);
            let pilot_lam = uniform_schedule(k_pilot);
            let pilot_dir = spec.workdir.join("pilot");
            println!(
                "\n[Stage 1/3] Running coarse pilot scan ({k_pilot} windows × {:.1} ps)...",
                spec.pilot_ps
            );
            let mut pilot_xvgs = Vec::with_capacity(k_pilot);
            for s in 0..k_pilot {
                let sd = pilot_dir.join(format!("state{s:02}"));
                run_serial_window(&gmx, spec, &pilot_lam, &pilot_lam, s, &sd, spec.pilot_ps)?;
                pilot_xvgs.push(sd.join("md.xvg"));
            }

            // ---- STAGE 2: Controller #1 Optimal Non-Uniform λ-Schedule ----
            let (opt_coul, opt_vdw) = if spec.dry_run {
                println!(
                    "\n[Stage 2/3] [dry-run] Would optimize non-uniform λ-schedule from pilot dhdl.xvg (target O >= {:.2})",
                    spec.target_overlap
                );
                let k = spec.fixed_k.unwrap_or(k_pilot);
                let l = uniform_schedule(k);
                (l.clone(), l)
            } else {
                println!("\n[Stage 2/3] Solving Fisher-Rao thermodynamic-length optimal λ-schedule...");
                let pilot_wins = load_xvg_parallel(&pilot_xvgs)?;
                let sched_cfg = ScheduleOptimizationConfig {
                    target_overlap: spec.target_overlap,
                    fixed_k: spec.fixed_k,
                    sc_function: spec.sc_function.clone(),
                    production_ps: spec.chunk_ps,
                    timestep_fs: spec.timestep_fs,
                    nstdhdl: spec.nstdhdl,
                    ..Default::default()
                };
                let sched = optimize_lambda_schedule(&pilot_wins, Some(spec.temperature_k), &sched_cfg)?;
                fs::write(
                    spec.workdir.join("optimized_schedule.json"),
                    serde_json::to_string_pretty(&sched)?,
                )?;
                println!(
                    "  Optimized K: {} -> {} windows (predicted O_{{i,i+1}} = {:.3}, est. savings = {:.1}%)",
                    sched.pilot_n_windows,
                    sched.optimized_n_windows,
                    sched.predicted_adjacent_overlap,
                    sched.estimated_gpu_savings_pct
                );
                let c = sched.channel_schedules[0].clone();
                let v = sched
                    .channel_schedules
                    .get(1)
                    .cloned()
                    .unwrap_or_else(|| c.clone());
                (c, v)
            };

            // ---- STAGE 3: Adaptive Production & Early-Stopping Loop ----
            let k_opt = opt_vdw.len();
            let prod_dir = spec.workdir.join("production");
            println!(
                "\n[Stage 3/3] Adaptive production ({k_opt} optimized windows, initial chunk = {:.1} ps, max = {:.1} ps)...",
                spec.chunk_ps, spec.max_production_ps
            );
            let mut prod_xvgs = Vec::with_capacity(k_opt);
            let mut current_ps = vec![spec.chunk_ps; k_opt];
            for s in 0..k_opt {
                let sd = prod_dir.join(format!("state{s:02}"));
                run_serial_window(&gmx, spec, &opt_coul, &opt_vdw, s, &sd, spec.chunk_ps)?;
                prod_xvgs.push(sd.join("md.xvg"));
            }

            if !spec.dry_run {
                let adapt_cfg = AdaptiveConfig {
                    target_sigma_kcal: spec.target_sigma_kcal,
                    sigma_inflation: spec.sigma_inflation,
                    min_n_eff: spec.min_n_eff,
                    extend_chunk_ps: spec.chunk_ps,
                    timestep_fs: spec.timestep_fs,
                    baseline_window_ps: spec.max_production_ps,
                    ..Default::default()
                };
                let mut round = 1usize;
                loop {
                    let wins = load_xvg_parallel(&prod_xvgs)?;
                    let rep = evaluate_adaptive_step(&wins, Some(spec.temperature_k), &adapt_cfg)?;
                    println!(
                        "  [Adaptive round {round}] ΔG = {:+.4} kcal/mol | inflated σ = {:.4} (target {:.4}) | stop = {}",
                        rep.delta_g_kcal,
                        rep.inflated_sigma_kcal,
                        rep.target_sigma_kcal,
                        rep.global_stop_reached
                    );
                    if rep.global_stop_reached {
                        println!(
                            "  Converged early! Total MD = {:.3} ns vs baseline {:.3} ns ({:.1}% GPU savings).",
                            rep.total_simulated_ns,
                            rep.naive_baseline_ns,
                            rep.estimated_gpu_savings_pct
                        );
                        break;
                    }
                    let mut extended_any = false;
                    for d in &rep.decisions {
                        if d.action == WindowAction::ExtendSampling {
                            let s = d.state_index;
                            if current_ps[s] + 1e-6 < spec.max_production_ps {
                                let next_ps = (current_ps[s] + spec.chunk_ps).min(spec.max_production_ps);
                                let sd = prod_dir.join(format!("state{s:02}"));
                                println!(
                                    "    -> Extending bottleneck state {s:02}: {:.1} -> {:.1} ps ({})",
                                    current_ps[s], next_ps, d.reason
                                );
                                extend_serial_window(&gmx, spec, s, &sd, next_ps)?;
                                current_ps[s] = next_ps;
                                extended_any = true;
                            }
                        }
                    }
                    if !extended_any {
                        println!("  Reached max_production_ps on all bottleneck windows.");
                        break;
                    }
                    round += 1;
                }
            }
            prod_xvgs
        }
    };

    if spec.dry_run {
        println!("\n[dry-run complete] Inspect generated .mdp files in {}", spec.workdir.display());
        return Ok(());
    }

    // ---- FINAL ANALYSIS + HTML REPORT ----
    let final_wins = load_xvg_parallel(&xvg_paths)?;
    let opts = MbarOptions {
        n_bootstrap: spec.bootstrap,
        bootstrap_seed: spec.seed,
        ..Default::default()
    };
    let analysis = analyze_leg(&final_wins, Some(spec.temperature_k), true, false, &opts)?;

    let html_path = spec.workdir.join("rustfep_report.html");
    let json_path = spec.workdir.join("rustfep_result.json");
    fs::write(&html_path, generate_html_report(&spec.workdir.display().to_string(), &analysis))?;
    fs::write(&json_path, serde_json::to_string_pretty(&analysis)?)?;

    println!("\n═══════════════════════════════════════════════════════════════");
    println!(" RustFEP Run Complete!");
    println!(
        " MBAR ΔG        : {:+.5} ± {:.5} kcal/mol (analytic SE)",
        analysis.mbar.delta_g_kcal, analysis.mbar.analytical_sem_kcal
    );
    if let Some(bsem) = analysis.mbar.bootstrap_sem_kcal {
        println!(" Block Bootstrap: ± {:.5} kcal/mol", bsem);
    }
    println!(" Min Adj Overlap: {:.4}", analysis.mbar.min_adjacent_overlap);
    println!(" HTML Report    : {}", html_path.display());
    println!(" JSON Result    : {}", json_path.display());
    println!("═══════════════════════════════════════════════════════════════");
    Ok(())
}
