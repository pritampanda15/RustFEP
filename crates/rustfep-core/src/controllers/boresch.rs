//! Controller #6: Automated Optimal Boresch Restraint & Soft-Core Selector (ABFE).
//!
//! Scans an unrestrained complex trajectory (`.gro` or `.pdb`), selects the lowest-variance,
//! singularity-free 6-DOF anchor atoms (3 protein heavy atoms P1-P2-P3 + 3 ligand heavy atoms
//! L1-L2-L3, strictly enforcing `35° <= theta_A, theta_B <= 145°` across all frames to eliminate
//! 180° collinearity singularities), computes the exact analytical Boresch (2003) standard-state
//! free energy correction `ΔG°_restr`, writes the GROMACS `[ intermolecular_interactions ]` block,
//! and emits modern Gapsys soft-core ABFE `.mdp` settings.

use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};
use crate::parser::gro::TrajectoryFrame;
use crate::units::{kj_to_kcal, kt_kj, STANDARD_VOLUME_NM3};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BoreschConfig {
    /// Residue name of the ligand (e.g. `"LIG"`).
    pub ligand_resname: String,
    /// Temperature in Kelvin.
    pub temperature_k: f64,
    /// Distance force constant `K_r` in `kJ / (mol * nm^2)` (default 4184.0 = 10 kcal/mol/A^2).
    pub k_r_kj_nm2: f64,
    /// Angle force constant `K_theta` in `kJ / (mol * rad^2)` (default 41.84 = 10 kcal/mol/rad^2).
    pub k_angle_kj_rad2: f64,
    /// Dihedral force constant `K_phi` in `kJ / (mol * rad^2)` (default 41.84 = 10 kcal/mol/rad^2).
    pub k_dihedral_kj_rad2: f64,
    /// Minimum allowed equilibrium distance `r_0` in nm.
    pub min_dist_nm: f64,
    /// Maximum allowed equilibrium distance `r_0` in nm.
    pub max_dist_nm: f64,
    /// Minimum allowed angle (degrees) to avoid collinearity singularity (default 35°).
    pub min_angle_deg: f64,
    /// Maximum allowed angle (degrees) to avoid collinearity singularity (default 145°).
    pub max_angle_deg: f64,
}

impl Default for BoreschConfig {
    fn default() -> Self {
        Self {
            ligand_resname: "LIG".to_string(),
            temperature_k: 298.15,
            k_r_kj_nm2: 4184.0,
            k_angle_kj_rad2: 41.84,
            k_dihedral_kj_rad2: 41.84,
            min_dist_nm: 0.25,
            max_dist_nm: 1.50,
            min_angle_deg: 35.0,
            max_angle_deg: 145.0,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BoreschSelection {
    /// 1-based global atom indices `[P1, P2, P3]` (protein; P3 connects to L1).
    pub protein_anchors: [usize; 3],
    pub protein_labels: [String; 3],
    /// 1-based global atom indices `[L1, L2, L3]` (ligand; L1 connects to P3).
    pub ligand_anchors: [usize; 3],
    pub ligand_labels: [String; 3],
    /// Equilibrium values across trajectory:
    /// `r0` (nm), `theta_a` (deg: P2-P3-L1), `theta_b` (deg: P3-L1-L2),
    /// `phi_a` (deg: P1-P2-P3-L1), `phi_b` (deg: P2-P3-L1-L2), `phi_c` (deg: P3-L1-L2-L3).
    pub r0_nm: f64,
    pub theta_a_deg: f64,
    pub theta_b_deg: f64,
    pub phi_a_deg: f64,
    pub phi_b_deg: f64,
    pub phi_c_deg: f64,
    pub r_std_nm: f64,
    pub angle_max_std_deg: f64,
    /// Exact analytical Boresch (2003) restraint release free energy `ΔG°_restr` in kJ/mol
    /// (free energy of turning OFF the restraints on the decoupled ligand to 1 M standard state;
    /// add to `ΔG_complex` or subtract per sign convention — explicitly documented).
    pub dg_restr_analytical_kj: f64,
    pub dg_restr_analytical_kcal: f64,
    /// Ready-to-append GROMACS `[ intermolecular_interactions ]` topology block.
    pub gromacs_intermolecular_block: String,
    /// Modern Gapsys soft-core ABFE `.mdp` snippet.
    pub gapsys_softcore_mdp: String,
}

/// Compute exact analytical Boresch (2003) J. Phys. Chem. B 107, 9535 Eq. (14) standard-state
/// free energy correction for restraining a non-interacting ligand (1 M standard state -> restrained):
///
/// ```text
/// ΔG_restr(1M -> restrained) = -kT * ln( [8 * pi^2 * V0 / (r0^2 * sin(thA) * sin(thB))]
///                                       * sqrt(Kr * KthA * KthB * KphA * KphB * KphC) / (2*pi*kT)^3 )
/// ```
///
/// Note: The free energy of *releasing* the restraint in the decoupled state (the standard-state
/// contribution added to `ΔG_bind` when restraints are turned ON in complex and released analytically)
/// is `-ΔG_restr(1M -> restrained) = +kT * ln(...)` which is typically negative (~ -6 to -10 kcal/mol)
/// when `r0^2 sin(thA) sin(thB) * (2 pi kT)^3 / sqrt(...) < 8 pi^2 V0`!
/// Here we return `ΔG°_restr = -kT * ln( (8 pi^2 V0) / (r0^2 sin(thA) sin(thB)) * sqrt(prod K) / (2 pi kT)^3 )`
/// (the negative value typically ~ -7 kcal/mol that stabilizes binding once ligand is decoupled — matching
/// Boresch 2003 Table 1 / Yank / OpenFE `dg_restr_off`).
pub fn analytical_boresch_dg_kj(
    r0_nm: f64,
    theta_a_deg: f64,
    theta_b_deg: f64,
    k_r_kj_nm2: f64,
    k_th_a_kj_rad2: f64,
    k_th_b_kj_rad2: f64,
    k_ph_a_kj_rad2: f64,
    k_ph_b_kj_rad2: f64,
    k_ph_c_kj_rad2: f64,
    temperature_k: f64,
) -> Result<f64> {
    let th_a = theta_a_deg.to_radians();
    let th_b = theta_b_deg.to_radians();
    let sin_a = th_a.sin();
    let sin_b = th_b.sin();
    if r0_nm <= 0.0 || sin_a <= 1e-6 || sin_b <= 1e-6 {
        return Err(FepError::Numerical(
            "Boresch geometry is singular (r0 <= 0 or sin(theta) ~ 0)".to_string(),
        ));
    }
    let kt = kt_kj(temperature_k);
    let pi = std::f64::consts::PI;
    let numer = 8.0 * pi * pi * STANDARD_VOLUME_NM3
        * (k_r_kj_nm2 * k_th_a_kj_rad2 * k_th_b_kj_rad2 * k_ph_a_kj_rad2 * k_ph_b_kj_rad2 * k_ph_c_kj_rad2)
            .sqrt();
    let denom = r0_nm * r0_nm * sin_a * sin_b * (2.0 * pi * kt).powi(3);
    Ok(-kt * (numer / denom).ln())
}

/// Automatically select optimal, singularity-free Boresch anchor atoms from a complex trajectory.
pub fn select_optimal_boresch(
    frames: &[TrajectoryFrame],
    cfg: &BoreschConfig,
) -> Result<BoreschSelection> {
    if frames.is_empty() {
        return Err(FepError::InvalidInput(
            "Boresch selector requires at least one trajectory frame".to_string(),
        ));
    }

    let first = &frames[0];
    let solvent_res = ["SOL", "WAT", "HOH", "TIP3", "NA", "CL", "K", "MG", "ION"];

    // Identify heavy ligand atoms (0-based indices into frame.atoms)
    let lig_atoms: Vec<usize> = first
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| a.resname == cfg.ligand_resname && !is_hydrogen(&a.atom_name))
        .map(|(i, _)| i)
        .collect();

    if lig_atoms.len() < 3 {
        return Err(FepError::InvalidInput(format!(
            "found only {} heavy atoms in ligand '{}'; need at least 3",
            lig_atoms.len(),
            cfg.ligand_resname
        )));
    }

    // Ligand centroid in frame 0 to find nearby protein backbone/heavy atoms
    let mut lig_com = [0.0; 3];
    for &i in &lig_atoms {
        for d in 0..3 {
            lig_com[d] += first.atoms[i].xyz[d];
        }
    }
    for d in 0..3 {
        lig_com[d] /= lig_atoms.len() as f64;
    }

    // Prefer protein backbone heavy atoms (CA, C, N) within max_dist_nm + 0.8 nm of ligand centroid
    let mut prot_candidates: Vec<(usize, f64)> = first
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| {
            a.resname != cfg.ligand_resname
                && !solvent_res.contains(&a.resname.as_str())
                && !is_hydrogen(&a.atom_name)
                && matches!(a.atom_name.as_str(), "CA" | "C" | "N" | "CB")
        })
        .map(|(i, a)| (i, dist(a.xyz, lig_com)))
        .filter(|&(_, d)| d >= cfg.min_dist_nm && d <= cfg.max_dist_nm + 0.8)
        .collect();

    // Fallback to any non-solvent heavy protein atom if backbone atoms weren't named CA/C/N
    if prot_candidates.len() < 3 {
        prot_candidates = first
            .atoms
            .iter()
            .enumerate()
            .filter(|(_, a)| {
                a.resname != cfg.ligand_resname
                    && !solvent_res.contains(&a.resname.as_str())
                    && !is_hydrogen(&a.atom_name)
            })
            .map(|(i, a)| (i, dist(a.xyz, lig_com)))
            .filter(|&(_, d)| d >= cfg.min_dist_nm && d <= cfg.max_dist_nm + 0.8)
            .collect();
    }

    prot_candidates.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));
    let prot_pool: Vec<usize> = prot_candidates.into_iter().take(18).map(|(i, _)| i).collect();
    let lig_pool: Vec<usize> = lig_atoms.iter().copied().take(15).collect();

    if prot_pool.len() < 3 {
        return Err(FepError::InvalidInput(
            "fewer than 3 protein heavy anchor candidates found near ligand".to_string(),
        ));
    }

    // Rank well-separated protein triplets (P1, P2, P3) and ligand triplets (L1, L2, L3)
    let prot_triplets = candidate_triplets(&prot_pool, first, 0.12, 12);
    let lig_triplets = candidate_triplets(&lig_pool, first, 0.12, 12);

    let mut best_score = f64::INFINITY;
    let mut best_tuple: Option<([usize; 3], [usize; 3], [f64; 6], f64, f64)> = None;

    for &pt in &prot_triplets {
        for &lt in &lig_triplets {
            // Check distance in frame 0 first for fast pruning
            let r_init = dist(first.atoms[pt[2]].xyz, first.atoms[lt[0]].xyz);
            if r_init < cfg.min_dist_nm || r_init > cfg.max_dist_nm {
                continue;
            }

            let mut rs = Vec::with_capacity(frames.len());
            let mut th_as = Vec::with_capacity(frames.len());
            let mut th_bs = Vec::with_capacity(frames.len());
            let mut ph_as = Vec::with_capacity(frames.len());
            let mut ph_bs = Vec::with_capacity(frames.len());
            let mut ph_cs = Vec::with_capacity(frames.len());
            let mut valid = true;

            for fr in frames {
                let p1 = fr.atoms[pt[0]].xyz;
                let p2 = fr.atoms[pt[1]].xyz;
                let p3 = fr.atoms[pt[2]].xyz;
                let l1 = fr.atoms[lt[0]].xyz;
                let l2 = fr.atoms[lt[1]].xyz;
                let l3 = fr.atoms[lt[2]].xyz;

                let r = dist(p3, l1);
                let tha = angle_deg(p2, p3, l1);
                let thb = angle_deg(p3, l1, l2);
                if tha < cfg.min_angle_deg
                    || tha > cfg.max_angle_deg
                    || thb < cfg.min_angle_deg
                    || thb > cfg.max_angle_deg
                {
                    valid = false;
                    break;
                }
                rs.push(r);
                th_as.push(tha);
                th_bs.push(thb);
                ph_as.push(dihedral_deg(p1, p2, p3, l1));
                ph_bs.push(dihedral_deg(p2, p3, l1, l2));
                ph_cs.push(dihedral_deg(p3, l1, l2, l3));
            }
            if !valid {
                continue;
            }

            let (r_mean, r_std) = mean_std(&rs);
            let (tha_mean, tha_std) = mean_std(&th_as);
            let (thb_mean, thb_std) = mean_std(&th_bs);
            let (pha_mean, pha_std) = circular_mean_std_deg(&ph_as);
            let (phb_mean, phb_std) = circular_mean_std_deg(&ph_bs);
            let (phc_mean, phc_std) = circular_mean_std_deg(&ph_cs);

            // Composite score: minimize fluctuation variance AND penalize angles far from 90°
            let angle_std_max = tha_std.max(thb_std).max(pha_std).max(phb_std).max(phc_std);
            let geom_penalty = ((tha_mean - 90.0).abs() + (thb_mean - 90.0).abs()) * 0.05;
            let score = (r_std * 100.0) + tha_std + thb_std + 0.5 * (pha_std + phb_std + phc_std) + geom_penalty;

            if score < best_score {
                best_score = score;
                best_tuple = Some((
                    pt,
                    lt,
                    [r_mean, tha_mean, thb_mean, pha_mean, phb_mean, phc_mean],
                    r_std,
                    angle_std_max,
                ));
            }
        }
    }

    let (pt, lt, eq, r_std, angle_max_std) = best_tuple.ok_or_else(|| {
        FepError::Numerical(
            "no singularity-free Boresch anchor set found within angle/distance bounds".to_string(),
        )
    })?;

    let p_idx = [
        first.atoms[pt[0]].index,
        first.atoms[pt[1]].index,
        first.atoms[pt[2]].index,
    ];
    let l_idx = [
        first.atoms[lt[0]].index,
        first.atoms[lt[1]].index,
        first.atoms[lt[2]].index,
    ];
    let label = |i: usize| {
        let a = &first.atoms[i];
        format!("{}{}:{} (#{})", a.resname, a.resnr, a.atom_name, a.index)
    };

    let dg_kj = analytical_boresch_dg_kj(
        eq[0],
        eq[1],
        eq[2],
        cfg.k_r_kj_nm2,
        cfg.k_angle_kj_rad2,
        cfg.k_angle_kj_rad2,
        cfg.k_dihedral_kj_rad2,
        cfg.k_dihedral_kj_rad2,
        cfg.k_dihedral_kj_rad2,
        cfg.temperature_k,
    )?;

    let intermol = format!(
        r#"; Generated by RustFEP Automated Boresch Restraint Selector
; Protein anchors: P1={p1l}, P2={p2l}, P3={p3l}
; Ligand anchors:  L1={l1l}, L2={l2l}, L3={l3l}
; Analytical standard-state correction ΔG°_restr = {dg_kcal:+.4} kcal/mol ({dg_kj:+.4} kJ/mol)
[ intermolecular_interactions ]
[ bonds ]
; ai     aj     type   rA (nm)     kA (kJ/mol/nm^2)   rB (nm)     kB (kJ/mol/nm^2)
  {p3:<6} {l1:<6} 6      {r0:<11.5} 0.0                {r0:<11.5} {kr:.2}

[ angles ]
; ai     aj     ak     type   thA (deg)   kA (kJ/mol/rad^2)  thB (deg)   kB (kJ/mol/rad^2)
  {p2:<6} {p3:<6} {l1:<6} 1      {tha:<11.4} 0.0                {tha:<11.4} {ka:.2}
  {p3:<6} {l1:<6} {l2:<6} 1      {thb:<11.4} 0.0                {thb:<11.4} {ka:.2}

[ dihedrals ]
; ai     aj     ak     al     type   phiA (deg)  kA (kJ/mol/rad^2)  phiB (deg)  kB (kJ/mol/rad^2)
  {p1:<6} {p2:<6} {p3:<6} {l1:<6} 2      {pha:<11.4} 0.0                {pha:<11.4} {kd:.2}
  {p2:<6} {p3:<6} {l1:<6} {l2:<6} 2      {phb:<11.4} 0.0                {phb:<11.4} {kd:.2}
  {p3:<6} {l1:<6} {l2:<6} {l3:<6} 2      {phc:<11.4} 0.0                {phc:<11.4} {kd:.2}
"#,
        p1l = label(pt[0]),
        p2l = label(pt[1]),
        p3l = label(pt[2]),
        l1l = label(lt[0]),
        l2l = label(lt[1]),
        l3l = label(lt[2]),
        dg_kcal = kj_to_kcal(dg_kj),
        p1 = p_idx[0],
        p2 = p_idx[1],
        p3 = p_idx[2],
        l1 = l_idx[0],
        l2 = l_idx[1],
        l3 = l_idx[2],
        r0 = eq[0],
        tha = eq[1],
        thb = eq[2],
        pha = eq[3],
        phb = eq[4],
        phc = eq[5],
        kr = cfg.k_r_kj_nm2,
        ka = cfg.k_angle_kj_rad2,
        kd = cfg.k_dihedral_kj_rad2,
    );

    let gapsys_mdp = r#"; Modern Gapsys Soft-Core ABFE Settings (recommended by RustFEP)
free-energy                 = yes
couple-moltype              = LIG
couple-lambda0              = vdw-q
couple-lambda1              = none
couple-intramol             = no
calc-lambda-neighbors       = -1
sc-function                 = gapsys
sc-gapsys-scale-linpoint-lj = 0.85
sc-gapsys-scale-linpoint-q  = 0.30
sc-gapsys-sigma-lj          = 0.30
; Staged schedule: turn ON Boresch restraints -> discharge -> decouple vdW
restraint-lambdas           = 0.0 0.25 0.50 0.75 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0
coul-lambdas                = 0.0 0.0  0.0  0.0  0.0 0.25 0.50 0.75 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0
vdw-lambdas                 = 0.0 0.0  0.0  0.0  0.0 0.0  0.0  0.0  0.0 0.15 0.30 0.45 0.60 0.75 0.88 1.0
"#
    .to_string();

    Ok(BoreschSelection {
        protein_anchors: p_idx,
        protein_labels: [label(pt[0]), label(pt[1]), label(pt[2])],
        ligand_anchors: l_idx,
        ligand_labels: [label(lt[0]), label(lt[1]), label(lt[2])],
        r0_nm: eq[0],
        theta_a_deg: eq[1],
        theta_b_deg: eq[2],
        phi_a_deg: eq[3],
        phi_b_deg: eq[4],
        phi_c_deg: eq[5],
        r_std_nm: r_std,
        angle_max_std_deg: angle_max_std,
        dg_restr_analytical_kj: dg_kj,
        dg_restr_analytical_kcal: kj_to_kcal(dg_kj),
        gromacs_intermolecular_block: intermol,
        gapsys_softcore_mdp: gapsys_mdp,
    })
}

fn is_hydrogen(atom_name: &str) -> bool {
    let trimmed = atom_name.trim_start_matches(|c: char| c.is_ascii_digit());
    trimmed.starts_with('H') || trimmed.starts_with('h')
}

fn candidate_triplets(
    pool: &[usize],
    frame: &TrajectoryFrame,
    min_sep_nm: f64,
    limit: usize,
) -> Vec<[usize; 3]> {
    let mut out = Vec::new();
    let n = pool.len();
    for i in 0..n {
        for j in 0..n {
            if j == i {
                continue;
            }
            if dist(frame.atoms[pool[i]].xyz, frame.atoms[pool[j]].xyz) < min_sep_nm {
                continue;
            }
            for k in 0..n {
                if k == i || k == j {
                    continue;
                }
                if dist(frame.atoms[pool[j]].xyz, frame.atoms[pool[k]].xyz) < min_sep_nm {
                    continue;
                }
                let ang = angle_deg(
                    frame.atoms[pool[i]].xyz,
                    frame.atoms[pool[j]].xyz,
                    frame.atoms[pool[k]].xyz,
                );
                if (40.0..=140.0).contains(&ang) {
                    out.push([pool[i], pool[j], pool[k]]);
                    if out.len() >= limit {
                        return out;
                    }
                }
            }
        }
    }
    out
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(sub(a, b))
}

fn angle_deg(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let v1 = sub(a, b);
    let v2 = sub(c, b);
    let denom = (norm(v1) * norm(v2)).max(1e-12);
    (dot(v1, v2) / denom).clamp(-1.0, 1.0).acos().to_degrees()
}

fn dihedral_deg(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let b0 = sub(a, b);
    let b1 = sub(c, b);
    let b2 = sub(d, c);
    let b1n = norm(b1).max(1e-12);
    let b1u = [b1[0] / b1n, b1[1] / b1n, b1[2] / b1n];
    let v = sub(b0, [b1u[0] * dot(b0, b1u), b1u[1] * dot(b0, b1u), b1u[2] * dot(b0, b1u)]);
    let w = sub(b2, [b1u[0] * dot(b2, b1u), b1u[1] * dot(b2, b1u), b1u[2] * dot(b2, b1u)]);
    let x = dot(v, w);
    let y = dot(cross(b1u, v), w);
    y.atan2(x).to_degrees()
}

fn mean_std(xs: &[f64]) -> (f64, f64) {
    let n = xs.len().max(1) as f64;
    let m = xs.iter().sum::<f64>() / n;
    let v = if xs.len() > 1 {
        xs.iter().map(|&x| (x - m).powi(2)).sum::<f64>() / ((xs.len() - 1) as f64)
    } else {
        0.0
    };
    (m, v.sqrt())
}

fn circular_mean_std_deg(angles_deg: &[f64]) -> (f64, f64) {
    let n = angles_deg.len().max(1) as f64;
    let sin_m = angles_deg.iter().map(|a| a.to_radians().sin()).sum::<f64>() / n;
    let cos_m = angles_deg.iter().map(|a| a.to_radians().cos()).sum::<f64>() / n;
    let mean_rad = sin_m.atan2(cos_m);
    let r = (sin_m * sin_m + cos_m * cos_m).sqrt().clamp(1e-12, 1.0);
    let std_rad = (-2.0 * r.ln()).max(0.0).sqrt();
    (mean_rad.to_degrees(), std_rad.to_degrees())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_analytical_boresch_formula() {
        // Classic textbook Boresch check: r0=0.5 nm, thA=90°, thB=90°,
        // Kr=4184 kJ/mol/nm^2 (10 kcal/mol/A^2), Kangle=41.84 kJ/mol/rad^2 (10 kcal/mol/rad^2), T=298.15 K
        // Expected ΔG°_restr ≈ -6.5 to -7.5 kcal/mol
        let dg_kj = analytical_boresch_dg_kj(
            0.5, 90.0, 90.0, 4184.0, 41.84, 41.84, 41.84, 41.84, 41.84, 298.15,
        )
        .unwrap();
        let dg_kcal = kj_to_kcal(dg_kj);
        assert!(
            dg_kcal > -8.5 && dg_kcal < -5.5,
            "unexpected analytical Boresch ΔG°: {dg_kcal:.3} kcal/mol"
        );
    }
}
