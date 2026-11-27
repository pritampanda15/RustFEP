//! Safe A -> I -> B Split Transformation & Hybrid-Topology Exclusion Guard (PANDAFEP D6 & D7).
//!
//! Guarantees that no atom ever carries nonzero partial charge while its LJ epsilon is zero
//! (which otherwise causes catastrophic 1/r coulomb collapse), preserves exact net charge
//! across legs by redistributing the charge deficit over core atoms, and emits vanishing x appearing
//! `[ exclusions ]` while filtering cross-group 1-4 `[ pairs ]`.

use std::collections::{HashMap, HashSet};

use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};
use crate::parser::top::{GromacsTopology, TopLine};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SplitDiagnostic {
    pub vanishing_atoms: Vec<usize>,
    pub appearing_atoms: Vec<usize>,
    pub core_atoms: Vec<usize>,
    pub net_charge_a: f64,
    pub net_charge_b: f64,
    pub charge_deficit_redistributed: f64,
    pub cross_exclusions_added: usize,
    pub cross_pairs_removed: usize,
}

/// Result of splitting a dual-topology ligand `.itp` into safe `leg1 (A -> I)` and `leg2 (I -> B)`.
#[derive(Debug, Clone)]
pub struct SplitTopologyResult {
    pub leg1_a_to_i: String,
    pub leg2_i_to_b: String,
    pub diagnostic: SplitDiagnostic,
}

/// Split a single A->B dual-topology GROMACS `.itp` into two safe legs `A -> I` and `I -> B`
/// with zero charged-dummy singularities and vanishing-x-appearing exclusions (D6 & D7).
pub fn split_alchemical_itp(itp_text: &str) -> Result<SplitTopologyResult> {
    let top = GromacsTopology::parse(itp_text)?;

    // Build atomtype -> epsilon map
    let mut eps_map: HashMap<String, f64> = HashMap::new();
    for line in &top.lines {
        if let TopLine::AtomType { atom_type, .. } = line {
            eps_map.insert(atom_type.name.clone(), atom_type.epsilon);
        }
    }

    let mut vanishing = Vec::new();
    let mut appearing = Vec::new();
    let mut core = Vec::new();
    let mut q_a_sum = 0.0;
    let mut q_b_sum = 0.0;
    let mut vanishing_q_a = 0.0;

    for line in &top.lines {
        if let TopLine::Atom { atom, .. } = line {
            let eps_a = eps_map.get(&atom.atom_type).copied().unwrap_or(1.0);
            let tb = atom.type_b.as_deref().unwrap_or(&atom.atom_type);
            let eps_b = eps_map.get(tb).copied().unwrap_or(eps_a);
            let qa = atom.charge;
            let qb = atom.charge_b.unwrap_or(qa);

            if eps_a <= 1e-12 && qa.abs() > 1e-6 {
                return Err(FepError::InvalidInput(format!(
                    "charged dummy in state A: atom {} ({}) has q={qa} with eps=0",
                    atom.nr, atom.atom_name
                )));
            }
            if eps_b <= 1e-12 && qb.abs() > 1e-6 {
                return Err(FepError::InvalidInput(format!(
                    "charged dummy in state B: atom {} ({}) has qB={qb} with epsB=0",
                    atom.nr, atom.atom_name
                )));
            }

            q_a_sum += qa;
            q_b_sum += qb;

            if eps_a > 1e-12 && eps_b <= 1e-12 {
                vanishing.push(atom.nr);
                vanishing_q_a += qa;
            } else if eps_a <= 1e-12 && eps_b > 1e-12 {
                appearing.push(atom.nr);
            } else {
                core.push(atom.nr);
            }
        }
    }

    if core.is_empty() && vanishing_q_a.abs() > 1e-6 {
        return Err(FepError::InvalidInput(
            "cannot redistribute vanishing charge deficit: no core atoms exist".to_string(),
        ));
    }

    let van_set: HashSet<usize> = vanishing.iter().copied().collect();
    let app_set: HashSet<usize> = appearing.iter().copied().collect();
    let core_set: HashSet<usize> = core.iter().copied().collect();
    let dq_core = if core.is_empty() {
        0.0
    } else {
        vanishing_q_a / (core.len() as f64)
    };

    // Build Leg 1 (A -> I):
    //   vanishing: (typeA, qA) -> (typeA, 0.0)   [discharged, LJ kept!]
    //   appearing: (typeA_dummy, 0) -> (typeB, 0) [LJ grown, uncharged!]
    //   core:      (typeA, qA) -> (typeA, qA + dq_core) [net charge conserved!]
    let mut leg1 = top.clone();
    let mut leg2 = top.clone();

    for line in &mut leg1.lines {
        if let TopLine::Atom { atom, .. } = line {
            if van_set.contains(&atom.nr) {
                atom.type_b = Some(atom.atom_type.clone());
                atom.charge_b = Some(0.0);
                atom.mass_b = Some(atom.mass);
            } else if app_set.contains(&atom.nr) {
                // keep typeA (dummy) -> typeB (real), both charges 0.0
                atom.charge = 0.0;
                atom.charge_b = Some(0.0);
            } else if core_set.contains(&atom.nr) {
                atom.type_b = Some(atom.atom_type.clone());
                atom.charge_b = Some(atom.charge + dq_core);
                atom.mass_b = Some(atom.mass);
            }
        }
    }

    // Build Leg 2 (I -> B):
    //   vanishing: (typeA, 0.0) -> (typeB_dummy, 0.0) [LJ removed, uncharged!]
    //   appearing: (typeB, 0.0) -> (typeB, qB)        [charged, LJ already present!]
    //   core:      (typeA, qA + dq_core) -> (typeB, qB)
    for line in &mut leg2.lines {
        if let TopLine::Atom { atom, .. } = line {
            if van_set.contains(&atom.nr) {
                atom.charge = 0.0;
                atom.charge_b = Some(0.0);
            } else if app_set.contains(&atom.nr) {
                let tb = atom.type_b.clone().unwrap_or_else(|| atom.atom_type.clone());
                atom.atom_type = tb.clone();
                atom.type_b = Some(tb);
                atom.charge = 0.0;
            } else if core_set.contains(&atom.nr) {
                atom.charge += dq_core;
            }
        }
    }

    // Filter cross-group 1-4 [ pairs ] and append [ exclusions ] block to both legs (D7)
    let (leg1_text, cross_removed) = apply_hybrid_exclusions(&leg1.to_string_gromacs(), &van_set, &app_set);
    let (leg2_text, _) = apply_hybrid_exclusions(&leg2.to_string_gromacs(), &van_set, &app_set);

    Ok(SplitTopologyResult {
        leg1_a_to_i: leg1_text,
        leg2_i_to_b: leg2_text,
        diagnostic: SplitDiagnostic {
            vanishing_atoms: vanishing.clone(),
            appearing_atoms: appearing.clone(),
            core_atoms: core,
            net_charge_a: q_a_sum,
            net_charge_b: q_b_sum,
            charge_deficit_redistributed: vanishing_q_a,
            cross_exclusions_added: vanishing.len() * appearing.len(),
            cross_pairs_removed: cross_removed,
        },
    })
}

fn apply_hybrid_exclusions(
    text: &str,
    van: &HashSet<usize>,
    app: &HashSet<usize>,
) -> (String, usize) {
    let mut out = String::with_capacity(text.len() + 256);
    let mut section = String::new();
    let mut removed = 0usize;

    for raw in text.lines() {
        let trimmed = raw.trim();
        if trimmed.starts_with('[') {
            if let Some(end) = trimmed.find(']') {
                section = trimmed[1..end].trim().to_ascii_lowercase();
            }
            out.push_str(raw);
            out.push('\n');
            continue;
        }
        if section == "pairs" && !trimmed.is_empty() && !trimmed.starts_with(';') {
            let toks: Vec<&str> = trimmed.split_whitespace().collect();
            if toks.len() >= 2 {
                if let (Ok(i), Ok(j)) = (toks[0].parse::<usize>(), toks[1].parse::<usize>()) {
                    let cross = (van.contains(&i) && app.contains(&j))
                        || (app.contains(&i) && van.contains(&j));
                    if cross {
                        removed += 1;
                        out.push_str("; [RustFEP D7] removed cross-group 1-4 pair: ");
                        out.push_str(raw);
                        out.push('\n');
                        continue;
                    }
                }
            }
        }
        out.push_str(raw);
        out.push('\n');
    }

    if !van.is_empty() && !app.is_empty() {
        out.push_str("\n; [RustFEP D7] hybrid-topology exclusions between vanishing and appearing atoms\n");
        out.push_str("[ exclusions ]\n");
        let mut van_sorted: Vec<usize> = van.iter().copied().collect();
        let mut app_sorted: Vec<usize> = app.iter().copied().collect();
        van_sorted.sort_unstable();
        app_sorted.sort_unstable();
        for &v in &van_sorted {
            out.push_str(&format!("{v}"));
            for &a in &app_sorted {
                out.push_str(&format!(" {a}"));
            }
            out.push('\n');
        }
    }

    (out, removed)
}
