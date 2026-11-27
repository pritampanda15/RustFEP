mod io;
mod runner;

use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use anyhow::{Context, Result};
use clap::{Parser, Subcommand};

use rustfep_core::controllers::adaptive::{evaluate_adaptive_step, AdaptiveConfig, WindowAction};
use rustfep_core::controllers::awh::{precondition_awh_and_ee, AwhPreconditionConfig};
use rustfep_core::controllers::boresch::{select_optimal_boresch, BoreschConfig};
use rustfep_core::controllers::nes::{analyze_nes_windows, render_nes_mdp};
use rustfep_core::controllers::rest2::{
    generate_rest2_ladder, parse_gromacs_exchange_log, scale_topology_rest2,
};
use rustfep_core::controllers::schedule::{
    optimize_lambda_schedule, render_optimized_mdp, ScheduleOptimizationConfig,
};
use rustfep_core::diagnostics::analyze_leg;
use rustfep_core::estimators::mbar::MbarOptions;
use rustfep_core::network::{solve_perturbation_network, PerturbationEdge};
use rustfep_core::parser::gro::{parse_gro_trajectory, parse_pdb_trajectory};
use rustfep_core::report::generate_html_report;
use rustfep_core::topology_split::split_alchemical_itp;

use crate::runner::{execute_run, RunMode, RunSpec};

#[derive(Parser)]
#[command(
    name = "rustfep",
    version,
    about = "RustFEP: Ultra-fast MBAR/BAR/TI engine & closed-loop adaptive FEP accelerator"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// End-to-end closed-loop GROMACS FEP engine: pilot -> optimize λ -> em/eq/npt/md -> adaptive early stop -> MBAR + HTML report
    Run {
        /// Alchemical GROMACS topology (.top)
        #[arg(long)]
        top: PathBuf,
        /// Starting coordinates (.gro)
        #[arg(long)]
        gro: PathBuf,
        /// Output working directory for stages, MDPs, checkpoints, JSON, and HTML report
        #[arg(long)]
        workdir: PathBuf,
        /// Optional position-restraint reference structure (-r)
        #[arg(long)]
        posres_ref: Option<PathBuf>,
        /// Execution mode: adaptive (pilot->opt->early-stop), hrex (MPI -multidir -replex), or serial
        #[arg(long, value_enum, default_value_t = RunMode::Adaptive)]
        mode: RunMode,
        /// Temperature in Kelvin
        #[arg(long, default_value_t = 298.15)]
        temp: f64,
        /// Timestep in fs
        #[arg(long, default_value_t = 2.0)]
        dt_fs: f64,
        /// nstdhdl interval in steps
        #[arg(long, default_value_t = 100)]
        nstdhdl: usize,
        /// Soft-core function: "gapsys" or "beutler"
        #[arg(long, default_value = "gapsys")]
        sc_function: String,
        /// Nonbonded cutoff in nm
        #[arg(long, default_value_t = 0.9)]
        cutoff_nm: f64,
        /// vdW switch radius in nm
        #[arg(long, default_value_t = 0.8)]
        r_switch_nm: f64,
        /// Bond constraints (e.g. "h-bonds", "all-bonds", "none")
        #[arg(long, default_value = "h-bonds")]
        constraints: String,
        /// Per-window steepest-descent minimisation steps (0 disables)
        #[arg(long, default_value_t = 1000)]
        minimise_steps: usize,
        /// Per-window NVT equilibration duration in ps
        #[arg(long, default_value_t = 20.0)]
        nvt_ps: f64,
        /// Per-window NPT equilibration duration in ps
        #[arg(long, default_value_t = 20.0)]
        npt_ps: f64,
        /// Production duration per window in ps (for hrex/serial modes)
        #[arg(long, default_value_t = 1000.0)]
        production_ps: f64,
        /// Number of coarse pilot windows (or window count for hrex/serial unless --fixed-k is set)
        #[arg(long, default_value_t = 8)]
        pilot_windows: usize,
        /// Pilot scan duration per window in ps (adaptive mode)
        #[arg(long, default_value_t = 50.0)]
        pilot_ps: f64,
        /// Target minimum adjacent overlap for optimal λ-schedule generator
        #[arg(long, default_value_t = 0.15)]
        target_overlap: f64,
        /// Force exact number of production windows K
        #[arg(long)]
        fixed_k: Option<usize>,
        /// Production chunk size per adaptive iteration in ps
        #[arg(long, default_value_t = 250.0)]
        chunk_ps: f64,
        /// Maximum production cap per window in ps (adaptive mode)
        #[arg(long, default_value_t = 2000.0)]
        max_production_ps: f64,
        /// Target precision on ΔG in kcal/mol (adaptive stopping gate)
        #[arg(long, default_value_t = 0.20)]
        target_sigma: f64,
        /// Conservative inflation multiplier on single-run sigma (PANDAFEP default 2.0)
        #[arg(long, default_value_t = 2.0)]
        sigma_inflation: f64,
        /// Minimum N_eff per window before halting
        #[arg(long, default_value_t = 20.0)]
        min_neff: f64,
        /// Replica exchange interval in steps (hrex mode)
        #[arg(long, default_value_t = 500)]
        replex_steps: usize,
        /// OpenMP threads per rank (-ntomp)
        #[arg(long, default_value_t = 4)]
        ntomp: usize,
        /// Optional GROMACS -nb flag ("cpu" or "gpu")
        #[arg(long)]
        nb: Option<String>,
        /// Optional GROMACS -pme flag ("cpu" or "gpu")
        #[arg(long)]
        pme: Option<String>,
        /// Optional GROMACS -gpu_id flag
        #[arg(long)]
        gpu_id: Option<String>,
        /// grompp -maxwarn (default 0 per PANDAFEP discipline)
        #[arg(long, default_value_t = 0)]
        maxwarn: usize,
        /// Base RNG seed
        #[arg(long, default_value_t = 2026)]
        seed: u64,
        /// Bounded same-seed retries on crash resuming from checkpoint (D5)
        #[arg(long, default_value_t = 2)]
        retries: usize,
        /// Accept non-zero mdrun teardown exit IF md.xvg reached full requested time (D5)
        #[arg(long)]
        accept_complete_on_crash: bool,
        /// Block-bootstrap replicates for final MBAR report
        #[arg(long, default_value_t = 50)]
        bootstrap: usize,
        /// Write directory tree & .mdp files and print exact GROMACS commands without executing mdrun
        #[arg(long)]
        dry_run: bool,
    },

    /// Analyze a directory of GROMACS dhdl.xvg / md.xvg files (MBAR, TI, overlap, convergence, HTML report)
    Analyze {
        /// Directory containing per-window dhdl.xvg / md.xvg files
        dir: PathBuf,
        /// Optional filename filter (default: matches *dhdl*.xvg or md.xvg)
        #[arg(long)]
        filter: Option<String>,
        /// Override temperature in Kelvin (otherwise parsed from XVG subtitle)
        #[arg(long)]
        temp: Option<f64>,
        /// Disable automatic Chodera equilibration trimming (use all frames)
        #[arg(long)]
        no_equil: bool,
        /// Subsample frames by ceil(g) before MBAR
        #[arg(long)]
        subsample: bool,
        /// Number of seeded block-bootstrap replicates (0 = analytical SE only)
        #[arg(long, default_value_t = 0)]
        bootstrap: usize,
        /// Deterministic bootstrap RNG seed
        #[arg(long, default_value_t = 2026)]
        seed: u64,
        /// Skip forward/reverse convergence sweep (apples-to-apples fast MBAR+TI+overlap)
        #[arg(long)]
        no_convergence: bool,
        /// Write self-contained interactive HTML diagnostic report to this path
        #[arg(long)]
        html: Option<PathBuf>,
        /// Write complete structured JSON results to this path
        #[arg(long)]
        json: Option<PathBuf>,
    },

    /// Controller #1: Generate optimal non-uniform λ-schedule & GROMACS .mdp files from a pilot run
    Schedule {
        /// Directory containing coarse pilot dhdl.xvg / md.xvg files
        pilot_dir: PathBuf,
        /// Output directory for optimized GROMACS .mdp files
        #[arg(long)]
        out_dir: Option<PathBuf>,
        /// Target minimum adjacent phase-space overlap O_{i,i+1}
        #[arg(long, default_value_t = 0.10)]
        target_overlap: f64,
        /// Force exact window count K (otherwise solved automatically from thermodynamic length)
        #[arg(long)]
        fixed_k: Option<usize>,
        /// Soft-core function: "gapsys" or "beutler"
        #[arg(long, default_value = "gapsys")]
        sc_function: String,
        /// Production length per window in ps for emitted .mdp files
        #[arg(long, default_value_t = 2000.0)]
        production_ps: f64,
        #[arg(long)]
        filter: Option<String>,
        #[arg(long)]
        json: Option<PathBuf>,
    },

    /// Controller #2: Live adaptive sampling & early-stopping controller (single-shot or HPC daemon)
    Watch {
        /// Directory of active GROMACS window folders
        run_dir: PathBuf,
        /// Target precision on ΔG in kcal/mol
        #[arg(long, default_value_t = 0.20)]
        target_sigma: f64,
        /// Conservative inflation multiplier on single-run sigma (PANDAFEP default 2.0)
        #[arg(long, default_value_t = 2.0)]
        inflation: f64,
        /// Minimum N_eff per window before halting
        #[arg(long, default_value_t = 20.0)]
        min_neff: f64,
        /// Extension chunk in ps for bottleneck windows
        #[arg(long, default_value_t = 500.0)]
        extend_ps: f64,
        /// Baseline fixed window length in ps (for GPU savings estimate)
        #[arg(long, default_value_t = 5000.0)]
        baseline_ps: f64,
        /// Poll interval in seconds (`0` runs once and exits; >0 runs as a live daemon)
        #[arg(long, default_value_t = 0)]
        interval_secs: u64,
        #[arg(long)]
        filter: Option<String>,
        #[arg(long)]
        json: Option<PathBuf>,
    },

    /// Controller #3: Pre-condition GROMACS AWH-FEP & Expanded-Ensemble .mdp files from a pilot run
    Awh {
        /// Directory containing pilot dhdl.xvg / md.xvg files
        pilot_dir: PathBuf,
        /// Output directory to write awh.mdp, expanded.mdp, and launch_awh.sh
        #[arg(long)]
        out_dir: Option<PathBuf>,
        /// Number of multi-walker AWH replicas sharing the bias
        #[arg(long, default_value_t = 4)]
        walkers: usize,
        /// Production time per walker in ns
        #[arg(long, default_value_t = 10.0)]
        production_ns: f64,
        #[arg(long)]
        filter: Option<String>,
    },

    /// Controller #4: HREX / REST2 topology scaler & arched (λ, T_eff) ladder generator
    Rest2 {
        /// Input GROMACS .top or .itp file
        topology: PathBuf,
        /// Output directory for scaled replica topologies
        #[arg(long)]
        out_dir: PathBuf,
        /// Hot-region residue names (comma-separated, e.g. "LIG,ASP32")
        #[arg(long, default_value = "LIG")]
        hot_res: String,
        /// Number of replicas along the arched REST2+FEP ladder
        #[arg(long, default_value_t = 12)]
        n_replicas: usize,
        /// Base temperature in Kelvin
        #[arg(long, default_value_t = 298.15)]
        t_base: f64,
        /// Peak effective temperature at λ=0.5 in Kelvin
        #[arg(long, default_value_t = 450.0)]
        t_max: f64,
    },

    /// Audit replica-exchange acceptance probabilities from a GROMACS md.log
    Rest2Log {
        /// Path to GROMACS md.log from a -replex run
        md_log: PathBuf,
    },

    /// Controller #5: Non-Equilibrium Switching (NES / Crooks) BAR + CGI + switching-time optimizer
    Nes {
        /// Directory containing forward (0 -> 1) fast-growth dhdl.xvg files
        #[arg(long)]
        fwd_dir: PathBuf,
        /// Directory containing reverse (1 -> 0) fast-growth dhdl.xvg files
        #[arg(long)]
        rev_dir: PathBuf,
        #[arg(long)]
        temp: Option<f64>,
        #[arg(long, default_value_t = 200)]
        bootstrap: usize,
        /// Target dissipated work in kT for minimum switching-time recommendation
        #[arg(long, default_value_t = 2.0)]
        target_wdiss_kt: f64,
        /// Optional output directory for optimized forward/reverse delta-lambda .mdp files
        #[arg(long)]
        emit_mdp_dir: Option<PathBuf>,
        #[arg(long)]
        json: Option<PathBuf>,
    },

    /// Controller #6: Automated optimal Boresch restraint selector & Gapsys soft-core ABFE generator
    Boresch {
        /// Complex trajectory or structure (.gro or .pdb)
        trajectory: PathBuf,
        /// Ligand residue name (e.g. LIG)
        #[arg(long, default_value = "LIG")]
        ligand: String,
        #[arg(long, default_value_t = 298.15)]
        temp: f64,
        /// Optional output file for [ intermolecular_interactions ] block
        #[arg(long)]
        out_itp: Option<PathBuf>,
        #[arg(long)]
        json: Option<PathBuf>,
    },

    /// RBFE Perturbation Graph Weighted MLE & Cycle-Closure Solver
    Network {
        /// Input edges file (.json array of PerturbationEdge or .csv: ligA,ligB,ddg,sigma)
        edges_file: PathBuf,
        /// Cycle closure error threshold in kcal/mol for flagging broken cycles
        #[arg(long, default_value_t = 1.0)]
        cycle_threshold: f64,
        /// Optional experimental anchor "LIGNAME=-9.12"
        #[arg(long)]
        anchor: Option<String>,
        #[arg(long)]
        json: Option<PathBuf>,
    },

    /// PANDAFEP D6/D7: Split a dual-topology A->B .itp into safe A->I and I->B legs with hybrid exclusions
    SplitItp {
        /// Input dual-topology ligand .itp
        itp: PathBuf,
        /// Output directory for leg1_AtoI.itp and leg2_ItoB.itp
        #[arg(long)]
        out_dir: PathBuf,
    },
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Commands::Run {
            top,
            gro,
            workdir,
            posres_ref,
            mode,
            temp,
            dt_fs,
            nstdhdl,
            sc_function,
            cutoff_nm,
            r_switch_nm,
            constraints,
            minimise_steps,
            nvt_ps,
            npt_ps,
            production_ps,
            pilot_windows,
            pilot_ps,
            target_overlap,
            fixed_k,
            chunk_ps,
            max_production_ps,
            target_sigma,
            sigma_inflation,
            min_neff,
            replex_steps,
            ntomp,
            nb,
            pme,
            gpu_id,
            maxwarn,
            seed,
            retries,
            accept_complete_on_crash,
            bootstrap,
            dry_run,
        } => {
            let spec = RunSpec {
                top,
                gro,
                posres_ref,
                workdir,
                mode,
                temperature_k: temp,
                timestep_fs: dt_fs,
                nstdhdl,
                sc_function,
                cutoff_nm,
                r_switch_nm,
                constraints,
                minimise_steps,
                nvt_ps,
                npt_ps,
                production_ps,
                pilot_windows,
                pilot_ps,
                target_overlap,
                fixed_k,
                chunk_ps,
                max_production_ps,
                target_sigma_kcal: target_sigma,
                sigma_inflation,
                min_n_eff: min_neff,
                replex_steps,
                ntomp,
                nb,
                pme,
                gpu_id,
                maxwarn,
                seed,
                retries,
                accept_complete_on_crash,
                bootstrap,
                dry_run,
            };
            execute_run(&spec)?;
        }

        Commands::Analyze {
            dir,
            filter,
            temp,
            no_equil,
            subsample,
            bootstrap,
            seed,
            no_convergence,
            html,
            json,
        } => {
            let t0 = Instant::now();
            let paths = io::discover_xvg_files(&dir, filter.as_deref())?;
            let windows = io::load_xvg_parallel(&paths)?;
            let parse_ms = t0.elapsed().as_secs_f64() * 1000.0;

            let t1 = Instant::now();
            let opts = MbarOptions {
                n_bootstrap: bootstrap,
                bootstrap_seed: seed,
                ..Default::default()
            };
            let analysis = if no_convergence {
                rustfep_core::diagnostics::analyze_leg_with_options(
                    &windows,
                    temp,
                    !no_equil,
                    subsample,
                    false,
                    &opts,
                )?
            } else {
                analyze_leg(&windows, temp, !no_equil, subsample, &opts)?
            };
            let solve_ms = t1.elapsed().as_secs_f64() * 1000.0;

            println!("═══════════════════════════════════════════════════════════════");
            println!(" RustFEP Analysis — {}", dir.display());
            println!("═══════════════════════════════════════════════════════════════");
            println!(
                " Windows: {} | Frames: {} used / {} raw | T = {:.2} K",
                analysis.n_windows,
                analysis.total_frames_used,
                analysis.total_frames_raw,
                analysis.temperature_k
            );
            println!(
                " Timing : parse = {:.2} ms (mmap+rayon) | MBAR+diag = {:.2} ms | total = {:.2} ms",
                parse_ms,
                solve_ms,
                parse_ms + solve_ms
            );
            println!("───────────────────────────────────────────────────────────────");
            println!(
                " MBAR ΔG        : {:+.6} ± {:.6} kcal/mol (analytic SE, {} iters)",
                analysis.mbar.delta_g_kcal,
                analysis.mbar.analytical_sem_kcal,
                analysis.mbar.iterations
            );
            if let Some(bsem) = analysis.mbar.bootstrap_sem_kcal {
                println!(
                    " Block Bootstrap: ± {:.6} kcal/mol ({}/{} valid replicates)",
                    bsem, analysis.mbar.n_bootstrap_valid, bootstrap
                );
            }
            if let Some(ti) = &analysis.ti_trapezoid {
                println!(
                    " TI (Trapezoid) : {:+.6} ± {:.6} kcal/mol (g-corrected)",
                    ti.delta_g, ti.uncertainty
                );
            }
            println!(
                " Min Adj Overlap: {:.4} | Max Fwd/Rev Drift: {:.4} kcal/mol | Split Spread: {:.4} kcal/mol",
                analysis.mbar.min_adjacent_overlap,
                analysis.max_fwd_rev_drift_kcal,
                analysis.split_history_spread_kcal
            );

            if !analysis.overlap_recommendations.is_empty() {
                println!("───────────────────────────────────────────────────────────────");
                println!(" Overlap Recommendations:");
                for r in &analysis.overlap_recommendations {
                    println!("   • {}", r.message);
                }
            }
            if !analysis.warnings.is_empty() {
                println!("───────────────────────────────────────────────────────────────");
                println!(" Diagnostics ({} warnings):", analysis.warnings.len());
                for w in &analysis.warnings {
                    println!("   ! {w}");
                }
            }

            if let Some(html_path) = html {
                let report = generate_html_report(&dir.display().to_string(), &analysis);
                fs::write(&html_path, report)?;
                println!(" Wrote interactive HTML report: {}", html_path.display());
            }
            if let Some(json_path) = json {
                fs::write(&json_path, serde_json::to_string_pretty(&analysis)?)?;
                println!(" Wrote JSON summary: {}", json_path.display());
            }
        }

        Commands::Schedule {
            pilot_dir,
            out_dir,
            target_overlap,
            fixed_k,
            sc_function,
            production_ps,
            filter,
            json,
        } => {
            let paths = io::discover_xvg_files(&pilot_dir, filter.as_deref())?;
            let windows = io::load_xvg_parallel(&paths)?;
            let cfg = ScheduleOptimizationConfig {
                target_overlap,
                fixed_k,
                sc_function,
                production_ps,
                ..Default::default()
            };
            let sched = optimize_lambda_schedule(&windows, None, &cfg)?;

            println!("═══════════════════════════════════════════════════════════════");
            println!(" RustFEP Optimal Non-Uniform λ-Schedule (Thermodynamic Length)");
            println!("═══════════════════════════════════════════════════════════════");
            println!(
                " Pilot K = {} -> Optimized K = {} windows (Est. GPU savings vs 21+ win: {:.1}%)",
                sched.pilot_n_windows, sched.optimized_n_windows, sched.estimated_gpu_savings_pct
            );
            println!(
                " Total Thermo Length L = {:.3} | Target ΔL = {:.3} | Predicted Adj Overlap = {:.3}",
                sched.total_thermodynamic_length,
                sched.target_delta_l,
                sched.predicted_adjacent_overlap
            );
            for (name, vals) in sched.channel_names.iter().zip(&sched.channel_schedules) {
                let s: Vec<String> = vals.iter().map(|v| format!("{v:.4}")).collect();
                println!(" {name:<14} = {}", s.join(" "));
            }

            if let Some(out) = out_dir {
                fs::create_dir_all(&out)?;
                for k in 0..sched.optimized_n_windows {
                    let mdp = render_optimized_mdp(&sched, k, &cfg, 202600 + k as u64);
                    let state_dir = out.join(format!("state{k:02}"));
                    fs::create_dir_all(&state_dir)?;
                    fs::write(state_dir.join("md.mdp"), mdp)?;
                }
                println!(
                    " Wrote {} optimized GROMACS .mdp files into {}",
                    sched.optimized_n_windows,
                    out.display()
                );
            }
            if let Some(jp) = json {
                fs::write(&jp, serde_json::to_string_pretty(&sched)?)?;
            }
        }

        Commands::Watch {
            run_dir,
            target_sigma,
            inflation,
            min_neff,
            extend_ps,
            baseline_ps,
            interval_secs,
            filter,
            json,
        } => {
            let cfg = AdaptiveConfig {
                target_sigma_kcal: target_sigma,
                sigma_inflation: inflation,
                min_n_eff: min_neff,
                extend_chunk_ps: extend_ps,
                baseline_window_ps: baseline_ps,
                ..Default::default()
            };
            loop {
                let paths = io::discover_xvg_files(&run_dir, filter.as_deref())?;
                let windows = io::load_xvg_parallel(&paths)?;
                let rep = evaluate_adaptive_step(&windows, None, &cfg)?;

                println!("═══════════════════════════════════════════════════════════════");
                println!(
                    " RustFEP Adaptive Controller | ΔG = {:+.4} kcal/mol | Inflated σ = {:.4} (target {:.4})",
                    rep.delta_g_kcal, rep.inflated_sigma_kcal, rep.target_sigma_kcal
                );
                println!(
                    " Simulated: {:.2} ns vs naive {:.2} ns (Est. GPU savings: {:.1}%) | Global Stop: {}",
                    rep.total_simulated_ns,
                    rep.naive_baseline_ns,
                    rep.estimated_gpu_savings_pct,
                    rep.global_stop_reached
                );
                if !rep.blocking_signals.is_empty() {
                    println!(" Blocking signals: {}", rep.blocking_signals.join("; "));
                }
                for d in &rep.decisions {
                    let tag = match d.action {
                        WindowAction::HaltConverged => "HALT  ",
                        WindowAction::ExtendSampling => "EXTEND",
                        WindowAction::NeedsNeighborInsertion => "INSERT",
                    };
                    println!(
                        "   [state {:02}] {tag} | t={:6.1} ps | N_eff={:6.1} | VarShare={:5.1}% | {}",
                        d.state_index,
                        d.current_time_ps,
                        d.n_eff,
                        d.variance_share * 100.0,
                        d.reason
                    );
                    if let Some(cmd) = &d.gmx_extend_command {
                        println!("              -> {cmd}");
                    }
                }
                if let Some(jp) = &json {
                    fs::write(jp, serde_json::to_string_pretty(&rep)?)?;
                }
                if interval_secs == 0 || rep.global_stop_reached {
                    break;
                }
                std::thread::sleep(std::time::Duration::from_secs(interval_secs));
            }
        }

        Commands::Awh {
            pilot_dir,
            out_dir,
            walkers,
            production_ns,
            filter,
        } => {
            let paths = io::discover_xvg_files(&pilot_dir, filter.as_deref())?;
            let windows = io::load_xvg_parallel(&paths)?;
            let cfg = AwhPreconditionConfig {
                n_walkers: walkers,
                production_ns,
                ..Default::default()
            };
            let res = precondition_awh_and_ee(&windows, None, &cfg)?;
            println!("═══════════════════════════════════════════════════════════════");
            println!(" RustFEP AWH-FEP & Expanded-Ensemble Pre-Conditioner");
            println!("═══════════════════════════════════════════════════════════════");
            println!(
                " States: {} | Walkers: {} | Est. Diffusion: {:.5} ps^-1",
                res.n_states, walkers, res.estimated_diffusion_per_ps
            );
            println!(" Launch: {}", res.multidir_command);
            if let Some(out) = out_dir {
                fs::create_dir_all(&out)?;
                fs::write(out.join("awh.mdp"), &res.awh_mdp)?;
                fs::write(out.join("expanded.mdp"), &res.expanded_ensemble_mdp)?;
                fs::write(
                    out.join("launch_awh.sh"),
                    format!("#!/usr/bin/env bash\nset -euo pipefail\n{}\n", res.multidir_command),
                )?;
                println!(" Wrote awh.mdp, expanded.mdp, launch_awh.sh to {}", out.display());
            }
        }

        Commands::Rest2 {
            topology,
            out_dir,
            hot_res,
            n_replicas,
            t_base,
            t_max,
        } => {
            let text = fs::read_to_string(&topology)
                .with_context(|| format!("read {}", topology.display()))?;
            let residues: Vec<String> = hot_res
                .split(',')
                .map(|s| s.trim().to_string())
                .filter(|s| !s.is_empty())
                .collect();
            let ladder = generate_rest2_ladder(n_replicas, t_base, t_max, 0.30)?;
            fs::create_dir_all(&out_dir)?;
            println!("═══════════════════════════════════════════════════════════════");
            println!(" RustFEP HREX / REST2 Topology Scaler ({n_replicas} replicas)");
            println!("═══════════════════════════════════════════════════════════════");
            for pt in &ladder {
                let scaled = scale_topology_rest2(&text, &[], &residues, pt.scaling_alpha, t_base)?;
                let rep_path = out_dir.join(format!("rep{:02}.itp", pt.replica_index));
                fs::write(&rep_path, &scaled.scaled_topology)?;
                println!(
                    "   rep{:02}: λ={:.4} | T_eff={:6.2} K | α={:.4} | hot_atoms={} | cloned_types={} | dihedrals={}",
                    pt.replica_index,
                    pt.lambda,
                    pt.effective_temp_k,
                    pt.scaling_alpha,
                    scaled.hot_atoms_scaled,
                    scaled.atomtypes_cloned,
                    scaled.dihedrals_scaled
                );
            }
            println!(" Wrote scaled topologies to {}", out_dir.display());
        }

        Commands::Rest2Log { md_log } => {
            let text = fs::read_to_string(&md_log)?;
            let stats = parse_gromacs_exchange_log(&text)?;
            println!(
                " HREX Exchange Audit ({} replicas): mean={:.3}, min={:.3}",
                stats.n_replicas, stats.mean_acceptance, stats.min_acceptance
            );
            for (i, j, p) in &stats.bottleneck_pairs {
                println!("   ! Bottleneck pair ({i}, {j}): acceptance = {p:.3} (< 0.15)");
            }
        }

        Commands::Nes {
            fwd_dir,
            rev_dir,
            temp,
            bootstrap,
            target_wdiss_kt,
            emit_mdp_dir,
            json,
        } => {
            let fwd_paths = io::discover_xvg_files(&fwd_dir, None)?;
            let rev_paths = io::discover_xvg_files(&rev_dir, None)?;
            let fwd_wins = io::load_xvg_parallel(&fwd_paths)?;
            let rev_wins = io::load_xvg_parallel(&rev_paths)?;
            let res = analyze_nes_windows(&fwd_wins, &rev_wins, temp, bootstrap, 2026, target_wdiss_kt)?;

            println!("═══════════════════════════════════════════════════════════════");
            println!(" RustFEP Non-Equilibrium Switching (Crooks BAR / CGI)");
            println!("═══════════════════════════════════════════════════════════════");
            println!(
                " Trajectories: {} forward, {} reverse | switch = {:.1} ps",
                res.n_forward, res.n_reverse, res.current_switch_ps
            );
            println!(
                " Crooks BAR ΔG : {:+.4} ± {:.4} kcal/mol (boot ± {:.4})",
                res.delta_g_bar_kcal, res.bar_sem_kcal, res.bootstrap_sem_kcal
            );
            println!(" Crooks CGI ΔG : {:+.4} kcal/mol", res.delta_g_cgi_kcal);
            println!(
                " Dissipated W  : {:.3} kT (fwd={:.3}, rev={:.3} kcal/mol) -> Recommended switch: {:.1} ps",
                res.mean_dissipated_work_kt,
                res.dissipated_work_fwd_kcal,
                res.dissipated_work_rev_kcal,
                res.recommended_switch_ps
            );
            if let Some(dir) = emit_mdp_dir {
                fs::create_dir_all(&dir)?;
                fs::write(
                    dir.join("nes_forward.mdp"),
                    render_nes_mdp(res.recommended_switch_ps, 2.0, res.temperature_k, true),
                )?;
                fs::write(
                    dir.join("nes_reverse.mdp"),
                    render_nes_mdp(res.recommended_switch_ps, 2.0, res.temperature_k, false),
                )?;
                println!(" Wrote nes_forward.mdp and nes_reverse.mdp to {}", dir.display());
            }
            if let Some(jp) = json {
                fs::write(&jp, serde_json::to_string_pretty(&res)?)?;
            }
        }

        Commands::Boresch {
            trajectory,
            ligand,
            temp,
            out_itp,
            json,
        } => {
            let text = fs::read_to_string(&trajectory)?;
            let frames = if trajectory
                .extension()
                .and_then(|e| e.to_str())
                .map(|e| e.eq_ignore_ascii_case("pdb"))
                .unwrap_or(false)
            {
                parse_pdb_trajectory(&text)?
            } else {
                parse_gro_trajectory(&text)?
            };
            let cfg = BoreschConfig {
                ligand_resname: ligand,
                temperature_k: temp,
                ..Default::default()
            };
            let sel = select_optimal_boresch(&frames, &cfg)?;
            println!("═══════════════════════════════════════════════════════════════");
            println!(" RustFEP Automated Boresch Restraint Selector ({} frames)", frames.len());
            println!("═══════════════════════════════════════════════════════════════");
            println!(" Protein anchors : {:?}", sel.protein_labels);
            println!(" Ligand anchors  : {:?}", sel.ligand_labels);
            println!(
                " Geometry        : r0={:.4} nm (sd={:.4}) | θA={:.2}° | θB={:.2}° | φ=({:.1}°, {:.1}°, {:.1}°)",
                sel.r0_nm, sel.r_std_nm, sel.theta_a_deg, sel.theta_b_deg, sel.phi_a_deg, sel.phi_b_deg, sel.phi_c_deg
            );
            println!(
                " Analytical ΔG°  : {:+.4} kcal/mol ({:+.4} kJ/mol)",
                sel.dg_restr_analytical_kcal, sel.dg_restr_analytical_kj
            );
            if let Some(out) = out_itp {
                fs::write(&out, &sel.gromacs_intermolecular_block)?;
                println!(" Wrote GROMACS [ intermolecular_interactions ] to {}", out.display());
            } else {
                println!("\n{}", sel.gromacs_intermolecular_block);
            }
            if let Some(jp) = json {
                fs::write(&jp, serde_json::to_string_pretty(&sel)?)?;
            }
        }

        Commands::Network {
            edges_file,
            cycle_threshold,
            anchor,
            json,
        } => {
            let text = fs::read_to_string(&edges_file)?;
            let edges: Vec<PerturbationEdge> = if edges_file
                .extension()
                .and_then(|e| e.to_str())
                .map(|e| e.eq_ignore_ascii_case("json"))
                .unwrap_or(false)
            {
                serde_json::from_str(&text)?
            } else {
                let mut out = Vec::new();
                for line in text.lines() {
                    let t = line.trim();
                    if t.is_empty() || t.starts_with('#') || t.to_ascii_lowercase().starts_with("ligand") {
                        continue;
                    }
                    let cols: Vec<&str> = t.split(',').map(|c| c.trim()).collect();
                    if cols.len() >= 4 {
                        out.push(PerturbationEdge {
                            ligand_a: cols[0].to_string(),
                            ligand_b: cols[1].to_string(),
                            ddg_kcal: cols[2].parse()?,
                            sigma_kcal: cols[3].parse()?,
                        });
                    }
                }
                out
            };

            let parsed_anchor = anchor.as_deref().and_then(|s| {
                let (k, v) = s.split_once('=')?;
                Some((k.trim().to_string(), v.trim().parse::<f64>().ok()?))
            });
            let anchor_ref = parsed_anchor.as_ref().map(|(k, v)| (k.as_str(), *v));
            let res = solve_perturbation_network(&edges, cycle_threshold, anchor_ref)?;

            println!("═══════════════════════════════════════════════════════════════");
            println!(" RustFEP RBFE Perturbation Network MLE & Cycle-Closure Audit");
            println!("═══════════════════════════════════════════════════════════════");
            println!(
                " Ligands: {} | Edges: {} | Cycles: {} ({} broken > {:.2} kcal/mol) | χ²/dof = {:.2}",
                res.ligands.len(),
                res.edge_residuals.len(),
                res.cycles.len(),
                res.broken_cycles,
                cycle_threshold,
                res.reduced_chi_squared
            );
            println!(" Per-Ligand MLE ΔG (kcal/mol):");
            for l in &res.ligands {
                println!("   {:<16} {:+8.3} ± {:.3}", l.ligand, l.dg_kcal, l.sigma_kcal);
            }
            if !res.cycles.is_empty() {
                println!(" Cycle Closures:");
                for c in &res.cycles {
                    let flag = if c.broken { "BROKEN" } else { "OK    " };
                    println!(
                        "   [{flag}] {} : err = {:+.3} ± {:.3} kcal/mol (z={:+.2})",
                        c.ligands.join(" -> "),
                        c.closure_error_kcal,
                        c.propagated_sigma_kcal,
                        c.z_score
                    );
                }
            }
            if let Some(jp) = json {
                fs::write(&jp, serde_json::to_string_pretty(&res)?)?;
            }
        }

        Commands::SplitItp { itp, out_dir } => {
            let text = fs::read_to_string(&itp)?;
            let res = split_alchemical_itp(&text)?;
            fs::create_dir_all(&out_dir)?;
            fs::write(out_dir.join("leg1_AtoI.itp"), &res.leg1_a_to_i)?;
            fs::write(out_dir.join("leg2_ItoB.itp"), &res.leg2_i_to_b)?;
            println!(
                " Split {} safely (PANDAFEP D6/D7): vanishing={}, appearing={}, core={}, redistributed Δq={:+.5}, cross exclusions={}, cross 1-4 pairs removed={}",
                itp.display(),
                res.diagnostic.vanishing_atoms.len(),
                res.diagnostic.appearing_atoms.len(),
                res.diagnostic.core_atoms.len(),
                res.diagnostic.charge_deficit_redistributed,
                res.diagnostic.cross_exclusions_added,
                res.diagnostic.cross_pairs_removed
            );
        }
    }
    Ok(())
}
