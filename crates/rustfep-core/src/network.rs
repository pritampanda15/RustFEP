//! RBFE Perturbation Graph & Cycle-Closure Solver (Weighted MLE / DiffNet / Cinnabar).
//!
//! Turns noisy pairwise perturbation edges `(i -> j, ddG_ij, sigma_ij)` into globally
//! consistent per-ligand free energies `Delta G_i` with exact propagated uncertainties,
//! enumerates thermodynamic cycles, and flags broken cycle closures (`|error| > threshold`).

use std::collections::{BTreeMap, HashMap, VecDeque};

use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};
use crate::linalg::{symmetric_pinv, Matrix};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PerturbationEdge {
    pub ligand_a: String,
    pub ligand_b: String,
    /// Measured `Delta G(B) - Delta G(A)` in kcal/mol.
    pub ddg_kcal: f64,
    /// Standard error `sigma_ij` in kcal/mol (must be > 0).
    pub sigma_kcal: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LigandEstimate {
    pub ligand: String,
    pub dg_kcal: f64,
    pub sigma_kcal: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EdgeResidual {
    pub ligand_a: String,
    pub ligand_b: String,
    pub observed_ddg_kcal: f64,
    pub mle_ddg_kcal: f64,
    pub residual_kcal: f64,
    pub sigma_kcal: f64,
    pub z_score: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CycleClosure {
    pub ligands: Vec<String>,
    pub closure_error_kcal: f64,
    pub propagated_sigma_kcal: f64,
    pub z_score: f64,
    pub broken: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NetworkMleResult {
    pub ligands: Vec<LigandEstimate>,
    pub edge_residuals: Vec<EdgeResidual>,
    pub cycles: Vec<CycleClosure>,
    pub broken_cycles: usize,
    pub chi_squared: f64,
    pub dof: usize,
    pub reduced_chi_squared: f64,
    pub covariance_matrix: Vec<Vec<f64>>,
    pub warnings: Vec<String>,
}

/// Solve the RBFE perturbation network via Weighted Maximum Likelihood Estimation (DiffNet/Cinnabar)
/// and audit all fundamental thermodynamic cycles.
///
/// `anchor_offset_kcal`: optional `(ligand_name, absolute_dg_kcal)` to shift all estimates
/// onto an experimental scale; otherwise centered at mean 0.
pub fn solve_perturbation_network(
    edges: &[PerturbationEdge],
    cycle_threshold_kcal: f64,
    anchor_offset_kcal: Option<(&str, f64)>,
) -> Result<NetworkMleResult> {
    if edges.is_empty() {
        return Err(FepError::InvalidInput(
            "perturbation network has no edges".to_string(),
        ));
    }

    // Collect sorted unique ligand names
    let mut name_to_idx: BTreeMap<String, usize> = BTreeMap::new();
    for e in edges {
        if e.sigma_kcal <= 0.0 || !e.sigma_kcal.is_finite() {
            return Err(FepError::InvalidInput(format!(
                "edge {}->{} has invalid sigma {}",
                e.ligand_a, e.ligand_b, e.sigma_kcal
            )));
        }
        if e.ligand_a == e.ligand_b {
            return Err(FepError::InvalidInput(format!(
                "self-loop edge on {}",
                e.ligand_a
            )));
        }
        let next_id = name_to_idx.len();
        name_to_idx.entry(e.ligand_a.clone()).or_insert(next_id);
        let next_id = name_to_idx.len();
        name_to_idx.entry(e.ligand_b.clone()).or_insert(next_id);
    }

    let names: Vec<String> = name_to_idx.keys().cloned().collect();
    let n_lig = names.len();
    let n_edges = edges.len();

    // Re-index in canonical alphabetical order
    let idx_map: HashMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();

    // Form weighted graph Laplacian L = A^T W A and RHS b = A^T W y
    // Edge (a -> b) represents g_b - g_a = ddg_ab with weight w = 1 / sigma^2
    let mut lap = Matrix::zeros(n_lig, n_lig);
    let mut rhs = vec![0.0_f64; n_lig];

    for e in edges {
        let ia = idx_map[e.ligand_a.as_str()];
        let ib = idx_map[e.ligand_b.as_str()];
        let w = 1.0 / (e.sigma_kcal * e.sigma_kcal);

        lap.add_assign(ia, ia, w);
        lap.add_assign(ib, ib, w);
        lap.add_assign(ia, ib, -w);
        lap.add_assign(ib, ia, -w);

        rhs[ia] -= w * e.ddg_kcal;
        rhs[ib] += w * e.ddg_kcal;
    }

    // Moore-Penrose pseudoinverse of L gives the exact minimum-norm covariance matrix Sigma = L^+
    // (gauge: sum_i g_i = 0 for each connected component)
    let cov = symmetric_pinv(&lap, 1e-12)?;

    let mut g_hat = vec![0.0_f64; n_lig];
    for i in 0..n_lig {
        let mut s = 0.0;
        for j in 0..n_lig {
            s += cov.get(i, j) * rhs[j];
        }
        g_hat[i] = s;
    }

    // Optional experimental anchor shift
    if let Some((anchor_name, anchor_val)) = anchor_offset_kcal {
        if let Some(&idx) = idx_map.get(anchor_name) {
            let shift = anchor_val - g_hat[idx];
            for g in &mut g_hat {
                *g += shift;
            }
        }
    }

    let ligands: Vec<LigandEstimate> = (0..n_lig)
        .map(|i| LigandEstimate {
            ligand: names[i].clone(),
            dg_kcal: g_hat[i],
            sigma_kcal: cov.get(i, i).max(0.0).sqrt(),
        })
        .collect();

    // Edge residuals and chi-squared
    let mut edge_residuals = Vec::with_capacity(n_edges);
    let mut chi_squared = 0.0;
    for e in edges {
        let ia = idx_map[e.ligand_a.as_str()];
        let ib = idx_map[e.ligand_b.as_str()];
        let mle_ddg = g_hat[ib] - g_hat[ia];
        let resid = e.ddg_kcal - mle_ddg;
        let z = resid / e.sigma_kcal;
        chi_squared += z * z;
        edge_residuals.push(EdgeResidual {
            ligand_a: e.ligand_a.clone(),
            ligand_b: e.ligand_b.clone(),
            observed_ddg_kcal: e.ddg_kcal,
            mle_ddg_kcal: mle_ddg,
            residual_kcal: resid,
            sigma_kcal: e.sigma_kcal,
            z_score: z,
        });
    }

    // Count connected components for exact DOF = |E| - |V| + #components
    let mut adj: Vec<Vec<(usize, usize, f64)>> = vec![Vec::new(); n_lig];
    for (ei, e) in edges.iter().enumerate() {
        let ia = idx_map[e.ligand_a.as_str()];
        let ib = idx_map[e.ligand_b.as_str()];
        adj[ia].push((ib, ei, 1.0));
        adj[ib].push((ia, ei, -1.0));
    }
    let mut visited = vec![false; n_lig];
    let mut n_components = 0usize;
    for start in 0..n_lig {
        if visited[start] {
            continue;
        }
        n_components += 1;
        let mut q = VecDeque::new();
        q.push_back(start);
        visited[start] = true;
        while let Some(u) = q.pop_front() {
            for &(v, _, _) in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    q.push_back(v);
                }
            }
        }
    }

    let dof = n_edges.saturating_sub(n_lig.saturating_sub(n_components));
    let reduced_chi_squared = if dof > 0 {
        chi_squared / (dof as f64)
    } else {
        0.0
    };

    // Extract fundamental cycles via BFS spanning forest (shortest-path cycles!)
    let cycles = find_fundamental_cycles(n_lig, &names, edges, &idx_map, cycle_threshold_kcal);
    let broken_cycles = cycles.iter().filter(|c| c.broken).count();

    let mut warnings = Vec::new();
    if n_components > 1 {
        warnings.push(format!(
            "Perturbation graph is disconnected ({n_components} components): relative ΔG between components is undefined"
        ));
    }
    for c in &cycles {
        if c.broken {
            warnings.push(format!(
                "Broken thermodynamic cycle ({}) : closure error = {:+.3} ± {:.3} kcal/mol (|err| > {:.2})",
                c.ligands.join(" -> "),
                c.closure_error_kcal,
                c.propagated_sigma_kcal,
                cycle_threshold_kcal
            ));
        }
    }

    Ok(NetworkMleResult {
        ligands,
        edge_residuals,
        cycles,
        broken_cycles,
        chi_squared,
        dof,
        reduced_chi_squared,
        covariance_matrix: cov.to_nested(),
        warnings,
    })
}

fn find_fundamental_cycles(
    n_lig: usize,
    names: &[String],
    edges: &[PerturbationEdge],
    idx_map: &HashMap<&str, usize>,
    threshold: f64,
) -> Vec<CycleClosure> {
    // Build spanning tree via BFS; every non-tree edge (u -> v) creates a fundamental cycle
    // along the shortest tree path v ~> u plus (u -> v).
    let mut adj: Vec<Vec<(usize, usize, f64)>> = vec![Vec::new(); n_lig];
    for (ei, e) in edges.iter().enumerate() {
        let ia = idx_map[e.ligand_a.as_str()];
        let ib = idx_map[e.ligand_b.as_str()];
        adj[ia].push((ib, ei, 1.0));
        adj[ib].push((ia, ei, -1.0));
    }

    let mut in_tree_edge = vec![false; edges.len()];
    let mut parent: Vec<Option<(usize, usize, f64)>> = vec![None; n_lig];
    let mut depth = vec![0usize; n_lig];
    let mut visited = vec![false; n_lig];

    for root in 0..n_lig {
        if visited[root] {
            continue;
        }
        let mut q = VecDeque::new();
        visited[root] = true;
        q.push_back(root);
        while let Some(u) = q.pop_front() {
            for &(v, ei, sign) in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    in_tree_edge[ei] = true;
                    // Moving from v to u along tree edge has sign `-sign`
                    parent[v] = Some((u, ei, -sign));
                    depth[v] = depth[u] + 1;
                    q.push_back(v);
                }
            }
        }
    }

    let mut cycles = Vec::new();
    for (ei, e) in edges.iter().enumerate() {
        if in_tree_edge[ei] {
            continue;
        }
        let u = idx_map[e.ligand_a.as_str()];
        let v = idx_map[e.ligand_b.as_str()];

        // Walk u and v up to their LCA to reconstruct path v -> ... -> lca -> ... -> u
        let mut path_v_to_lca: Vec<(usize, usize, f64)> = Vec::new(); // (node_after, edge_idx, sign)
        let mut path_u_to_lca: Vec<(usize, usize, f64)> = Vec::new();

        let mut cv = v;
        let mut cu = u;
        while depth[cv] > depth[cu] {
            if let Some((p, pe, s)) = parent[cv] {
                path_v_to_lca.push((p, pe, s));
                cv = p;
            } else {
                break;
            }
        }
        while depth[cu] > depth[cv] {
            if let Some((p, pe, s)) = parent[cu] {
                path_u_to_lca.push((p, pe, s));
                cu = p;
            } else {
                break;
            }
        }
        while cv != cu {
            if let Some((pv, pev, sv)) = parent[cv] {
                path_v_to_lca.push((pv, pev, sv));
                cv = pv;
            } else {
                break;
            }
            if let Some((pu, peu, su)) = parent[cu] {
                path_u_to_lca.push((pu, peu, su));
                cu = pu;
            } else {
                break;
            }
        }

        // Cycle: u -> v (edge ei, +1) -> path_v_to_lca -> reverse(path_u_to_lca with flipped signs)
        let mut closure_err = e.ddg_kcal;
        let mut var_sum = e.sigma_kcal * e.sigma_kcal;
        let mut cycle_ligs = vec![names[u].clone(), names[v].clone()];

        for &(next_node, pe, s) in &path_v_to_lca {
            closure_err += s * edges[pe].ddg_kcal;
            var_sum += edges[pe].sigma_kcal * edges[pe].sigma_kcal;
            cycle_ligs.push(names[next_node].clone());
        }
        for (idx_rev, &(_prev_node, pe, s)) in path_u_to_lca.iter().rev().enumerate() {
            // Reversing direction u->p gives p->u with sign `-s`
            closure_err += (-s) * edges[pe].ddg_kcal;
            var_sum += edges[pe].sigma_kcal * edges[pe].sigma_kcal;
            let dest = if idx_rev + 1 == path_u_to_lca.len() {
                u
            } else {
                path_u_to_lca[path_u_to_lca.len() - 2 - idx_rev].0
            };
            cycle_ligs.push(names[dest].clone());
        }

        let prop_sigma = var_sum.sqrt();
        let z = if prop_sigma > 0.0 {
            closure_err / prop_sigma
        } else {
            0.0
        };
        cycles.push(CycleClosure {
            ligands: cycle_ligs,
            closure_error_kcal: closure_err,
            propagated_sigma_kcal: prop_sigma,
            z_score: z,
            broken: closure_err.abs() > threshold,
        });
    }

    cycles.sort_by(|a, b| {
        b.closure_error_kcal
            .abs()
            .partial_cmp(&a.closure_error_kcal.abs())
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    cycles
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cycle_closure_and_mle() {
        // Exact triangle A->B (+1.0), B->C (+2.0), A->C (+3.0), plus broken edge A->D (+1.0), D->C (+3.5)
        // Cycle A->D->C->A has error 1.0 + 3.5 - 3.0 = +1.5 kcal/mol (> 1.0)
        let edges = vec![
            PerturbationEdge {
                ligand_a: "A".into(),
                ligand_b: "B".into(),
                ddg_kcal: 1.0,
                sigma_kcal: 0.2,
            },
            PerturbationEdge {
                ligand_a: "B".into(),
                ligand_b: "C".into(),
                ddg_kcal: 2.0,
                sigma_kcal: 0.2,
            },
            PerturbationEdge {
                ligand_a: "A".into(),
                ligand_b: "C".into(),
                ddg_kcal: 3.0,
                sigma_kcal: 0.2,
            },
            PerturbationEdge {
                ligand_a: "A".into(),
                ligand_b: "D".into(),
                ddg_kcal: 1.0,
                sigma_kcal: 0.2,
            },
            PerturbationEdge {
                ligand_a: "D".into(),
                ligand_b: "C".into(),
                ddg_kcal: 3.5,
                sigma_kcal: 0.2,
            },
        ];

        let res = solve_perturbation_network(&edges, 1.0, Some(("A", -8.0))).unwrap();
        assert_eq!(res.ligands.len(), 4);
        assert_eq!(res.cycles.len(), 2);
        assert_eq!(res.broken_cycles, 1);
        assert!((res.cycles[0].closure_error_kcal.abs() - 1.5).abs() < 1e-10);
        let lig_a = res.ligands.iter().find(|l| l.ligand == "A").unwrap();
        assert!((lig_a.dg_kcal - (-8.0)).abs() < 1e-10);
    }
}
