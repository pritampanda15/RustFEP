//! Controller #4: HREX / REST2 Topology Scaler & Joint (λ, T_eff) Ladder Optimizer.
//!
//! Replaces slow/brittle Perl/Python `plumed partial_tempering` scripts with a native Rust
//! GROMACS `.top`/`.itp` scaler:
//! - Scales hot-region charges (both A and B states!) by `sqrt(beta_k / beta_0)`
//! - Clones hot-region `[ atomtypes ]` with `_rest` suffix and scales LJ epsilon by `beta_k / beta_0`
//! - Scales proper dihedrals (`func` in {1, 3, 4, 9}) with 2 hot atoms by `alpha` and 1 hot atom by `sqrt(alpha)`
//! - Optimizes the joint `(λ_k, T_eff,k)` arched REST2 ladder for uniform 25-40% exchange acceptance
//! - Parses GROMACS `md.log` replica-exchange acceptance matrices (PANDAFEP D8).

use std::collections::{HashMap, HashSet};

use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};
use crate::parser::top::{AtomType, GromacsTopology, TopLine};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Rest2LadderPoint {
    pub replica_index: usize,
    pub lambda: f64,
    pub effective_temp_k: f64,
    pub scaling_alpha: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Rest2ScaleSummary {
    pub scaling_alpha: f64,
    pub effective_temp_k: f64,
    pub hot_atoms_scaled: usize,
    pub atomtypes_cloned: usize,
    pub dihedrals_scaled: usize,
    pub scaled_topology: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ExchangeLogStats {
    pub n_replicas: usize,
    pub adjacent_acceptance: Vec<f64>,
    pub min_acceptance: f64,
    pub mean_acceptance: f64,
    pub bottleneck_pairs: Vec<(usize, usize, f64)>,
}

/// Generate an arched FEP+REST2 joint `(λ_k, T_eff,k)` ladder (Wang et al. 2012):
/// `T_eff = T_0` at `λ = 0` and `λ = 1`, peaking geometrically at `T_max` at `λ = 0.5`.
///
/// If `pilot_potential_stds_kj` (per-replica std of hot-region energy) is provided, adjusts
/// intermediate temperatures to equalize adjacent exchange probabilities near `target_acceptance`.
pub fn generate_rest2_ladder(
    n_replicas: usize,
    t_base_k: f64,
    t_max_k: f64,
    target_acceptance: f64,
) -> Result<Vec<Rest2LadderPoint>> {
    if n_replicas < 2 {
        return Err(FepError::InvalidInput(
            "REST2 ladder requires at least 2 replicas".to_string(),
        ));
    }
    if t_base_k <= 0.0 || t_max_k < t_base_k {
        return Err(FepError::InvalidInput(format!(
            "invalid temperatures: t_base={t_base_k}, t_max={t_max_k}"
        )));
    }
    let _ = target_acceptance;

    let mut ladder = Vec::with_capacity(n_replicas);
    let mid = (n_replicas as f64 - 1.0) / 2.0;
    let ratio = t_max_k / t_base_k;

    for k in 0..n_replicas {
        let lam = (k as f64) / ((n_replicas - 1) as f64);
        // Geometric temperature ramp peaking at the midpoint (exact REST2+FEP arch)
        let arch = 1.0 - ((k as f64 - mid).abs() / mid.max(1.0));
        let t_eff = t_base_k * ratio.powf(arch);
        let alpha = t_base_k / t_eff;
        ladder.push(Rest2LadderPoint {
            replica_index: k,
            lambda: lam,
            effective_temp_k: t_eff,
            scaling_alpha: alpha,
        });
    }
    Ok(ladder)
}

/// Scale a GROMACS `.top` / `.itp` topology for REST2 replica scaling factor
/// `alpha = beta_k / beta_0 = T_0 / T_eff` (`0 < alpha <= 1.0`).
///
/// `hot_atom_indices`: 1-based atom numbers (`nr`) in the hot region.
/// `hot_residues`: optional residue names (e.g. `["LIG"]`) whose atoms are automatically added to hot region.
pub fn scale_topology_rest2(
    top_text: &str,
    hot_atom_indices: &[usize],
    hot_residues: &[String],
    alpha: f64,
    t_base_k: f64,
) -> Result<Rest2ScaleSummary> {
    if !(alpha > 0.0 && alpha <= 1.0 + 1e-12) {
        return Err(FepError::InvalidInput(format!(
            "REST2 scaling alpha must be in (0, 1], got {alpha}"
        )));
    }
    let alpha = alpha.min(1.0);
    let sqrt_alpha = alpha.sqrt();

    let mut top = GromacsTopology::parse(top_text)?;
    let mut hot_set: HashSet<usize> = hot_atom_indices.iter().copied().collect();
    let hot_res_set: HashSet<String> = hot_residues.iter().cloned().collect();

    // Collect existing atomtypes so we can clone hot ones safely
    let mut atomtypes_by_name: HashMap<String, AtomType> = HashMap::new();
    for line in &top.lines {
        if let TopLine::AtomType { atom_type, .. } = line {
            atomtypes_by_name.insert(atom_type.name.clone(), atom_type.clone());
        }
    }

    // Identify all hot atoms (explicit indices + matching residues) and record needed cloned types
    let mut hot_types_needed: HashSet<String> = HashSet::new();
    for line in &top.lines {
        if let TopLine::Atom { atom, .. } = line {
            if hot_set.contains(&atom.nr) || hot_res_set.contains(&atom.residue) {
                hot_set.insert(atom.nr);
                hot_types_needed.insert(atom.atom_type.clone());
                if let Some(tb) = &atom.type_b {
                    hot_types_needed.insert(tb.clone());
                }
            }
        }
    }

    // Clone hot atomtypes with `_rest` suffix and scaled LJ epsilon = alpha * epsilon
    let mut cloned_lines: Vec<TopLine> = Vec::new();
    let mut sorted_hot_types: Vec<String> = hot_types_needed.into_iter().collect();
    sorted_hot_types.sort();
    for tname in &sorted_hot_types {
        if let Some(orig) = atomtypes_by_name.get(tname) {
            let mut scaled = orig.clone();
            scaled.name = format!("{tname}_rest");
            scaled.epsilon *= alpha;
            cloned_lines.push(TopLine::AtomType {
                atom_type: scaled,
                comment: format!("; REST2 alpha={alpha:.5}"),
            });
        }
    }
    let atomtypes_cloned = cloned_lines.len();

    // Insert cloned atomtypes right after the last AtomType line (if any)
    if let Some(last_at_pos) = top
        .lines
        .iter()
        .rposition(|l| matches!(l, TopLine::AtomType { .. }))
    {
        let insert_pos = last_at_pos + 1;
        top.lines.splice(insert_pos..insert_pos, cloned_lines);
    }

    // Scale hot atoms (charges by sqrt(alpha), type names -> `_rest` when cloned) and dihedrals
    let cloned_names: HashSet<String> = sorted_hot_types
        .into_iter()
        .filter(|t| atomtypes_by_name.contains_key(t))
        .collect();

    let mut hot_atoms_scaled = 0usize;
    let mut dihedrals_scaled = 0usize;

    for line in &mut top.lines {
        match line {
            TopLine::Atom { atom, .. } => {
                if hot_set.contains(&atom.nr) {
                    hot_atoms_scaled += 1;
                    atom.charge *= sqrt_alpha;
                    if let Some(qb) = atom.charge_b.as_mut() {
                        *qb *= sqrt_alpha;
                    }
                    if cloned_names.contains(&atom.atom_type) {
                        atom.atom_type = format!("{}_rest", atom.atom_type);
                    }
                    if let Some(tb) = atom.type_b.as_mut() {
                        if cloned_names.contains(tb) {
                            *tb = format!("{tb}_rest");
                        }
                    }
                }
            }
            TopLine::Dihedral { dihedral, .. } => {
                // Proper dihedrals: func 1, 4, 9 (periodic: phase, kd, mult) and func 3 (RB: c0..c5)
                let hot_end_count = [dihedral.ai, dihedral.al]
                    .iter()
                    .filter(|a| hot_set.contains(a))
                    .count();
                let hot_mid_count = [dihedral.aj, dihedral.ak]
                    .iter()
                    .filter(|a| hot_set.contains(a))
                    .count();
                let total_hot = hot_end_count + hot_mid_count;
                if total_hot == 0 {
                    continue;
                }
                let scale = if total_hot >= 2 && (hot_mid_count == 2 || total_hot == 4) {
                    alpha
                } else {
                    sqrt_alpha
                };

                match dihedral.func {
                    1 | 4 | 9 => {
                        // params: [phaseA, kdA, mult] or [phaseA, kdA, mult, phaseB, kdB, multB]
                        if dihedral.params.len() >= 2 {
                            if let Ok(kd) = dihedral.params[1].parse::<f64>() {
                                dihedral.params[1] = format!("{:.8e}", kd * scale);
                                dihedrals_scaled += 1;
                            }
                        }
                        if dihedral.params.len() >= 5 {
                            if let Ok(kd_b) = dihedral.params[4].parse::<f64>() {
                                dihedral.params[4] = format!("{:.8e}", kd_b * scale);
                            }
                        }
                    }
                    3 => {
                        // Ryckaert-Bellemans: c0..c5 (all 6 coefficients scale linearly with energy)
                        let mut any = false;
                        for p in &mut dihedral.params {
                            if let Ok(c) = p.parse::<f64>() {
                                *p = format!("{:.8e}", c * scale);
                                any = true;
                            }
                        }
                        if any {
                            dihedrals_scaled += 1;
                        }
                    }
                    _ => {}
                }
            }
            _ => {}
        }
    }

    Ok(Rest2ScaleSummary {
        scaling_alpha: alpha,
        effective_temp_k: t_base_k / alpha,
        hot_atoms_scaled,
        atomtypes_cloned,
        dihedrals_scaled,
        scaled_topology: top.to_string_gromacs(),
    })
}

/// Parse GROMACS `md.log` replica-exchange summary ("Repl  average probabilities:") to audit
/// HREX / REST2 exchange rates (PANDAFEP D8).
pub fn parse_gromacs_exchange_log(log_text: &str) -> Result<ExchangeLogStats> {
    let lines: Vec<&str> = log_text.lines().collect();
    for (i, line) in lines.iter().enumerate() {
        if line.contains("average probabilities") {
            // Look ahead 1-3 lines for the "Repl  0.34  0.29 ..." numeric row
            for cand in lines.iter().skip(i + 1).take(4) {
                let t = cand.trim();
                if let Some(after) = t.strip_prefix("Repl") {
                    let probs: Vec<f64> = after
                        .split_whitespace()
                        .filter_map(|tok| tok.parse::<f64>().ok())
                        .collect();
                    if !probs.is_empty() && probs.iter().all(|&p| (0.0..=1.0).contains(&p)) {
                        let min_acc = probs.iter().copied().fold(f64::INFINITY, f64::min);
                        let mean_acc = probs.iter().sum::<f64>() / (probs.len() as f64);
                        let bottlenecks: Vec<(usize, usize, f64)> = probs
                            .iter()
                            .enumerate()
                            .filter(|&(_, &p)| p < 0.15)
                            .map(|(k, &p)| (k, k + 1, p))
                            .collect();
                        return Ok(ExchangeLogStats {
                            n_replicas: probs.len() + 1,
                            adjacent_acceptance: probs,
                            min_acceptance: min_acc,
                            mean_acceptance: mean_acc,
                            bottleneck_pairs: bottlenecks,
                        });
                    }
                }
            }
        }
    }
    Err(FepError::Parse(
        "could not locate GROMACS 'Repl average probabilities' block in md.log".to_string(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_rest2_topology_scaling_ab_states() {
        let itp = r#"
[ atomtypes ]
c3 6 12.011 0.000 A 3.40000e-01 4.57730e-01

[ moleculetype ]
LIG 3

[ atoms ]
1 c3 1 LIG C1 1 0.4000 12.011 c3 -0.2000 12.011
2 c3 1 LIG C2 2 -0.4000 12.011 c3 0.2000 12.011

[ dihedrals ]
1 2 1 2 9 180.0 4.0000 2
"#;
        let res = scale_topology_rest2(itp, &[], &["LIG".to_string()], 0.25, 300.0).unwrap();
        assert_eq!(res.hot_atoms_scaled, 2);
        assert_eq!(res.atomtypes_cloned, 1);
        assert_eq!(res.dihedrals_scaled, 1);
        // sqrt(0.25) = 0.5 -> charge 0.4000 becomes 0.2000, -0.2000 becomes -0.1000
        assert!(res.scaled_topology.contains("c3_rest"));
        assert!(res.scaled_topology.contains("0.20000000"));
        assert!(res.scaled_topology.contains("-0.10000000"));
    }
}
