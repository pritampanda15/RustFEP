//! Bennett Acceptance Ratio (BAR) estimator.
//!
//! Uses the exact canonical logistic arguments (ERRATA 1.5.4-E2 verified):
//! - `C = ln(N_0 / N_1)`
//! - `z_F,n = C + w_F,n - df`
//! - `z_R,m = -C - w_R,m + df`
//! - Root equation: `sum_n f(z_F,n) = sum_m f(z_R,m)`, `f(z) = 1 / (1 + exp(z))`
//! - Degeneracy guard against floating-point saturation when states do not overlap
//! - Exact IID + `N_eff` asymptotic variance from the same `z_F, z_R`.

use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};
use crate::estimators::logsumexp::fermi;
use crate::units::kt_kcal;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BarResult {
    /// Dimensionless free energy difference `df = beta * Delta G`.
    pub delta_f: f64,
    /// Dimensionless uncertainty `sigma(df)`.
    pub uncertainty_reduced: f64,
    /// Free energy difference in kcal/mol.
    pub delta_g_kcal: f64,
    /// Uncertainty in kcal/mol.
    pub uncertainty_kcal: f64,
    pub n_0: usize,
    pub n_1: usize,
    pub n_eff_0: f64,
    pub n_eff_1: f64,
    pub mean_forward_work: f64,
    pub mean_reverse_work: f64,
    pub overlap_proxy: f64,
}

/// Solve BAR directly on dimensionless work arrays `w_f = beta * [U_1(x_0) - U_0(x_0)]`
/// and `w_r = beta * [U_1(x_1) - U_0(x_1)]` (note sign convention: `w_r` is `U_1 - U_0`
/// evaluated on state-1 samples, so reverse switching work `-w_r = U_0 - U_1`).
pub fn bar_reduced(
    w_f: &[f64],
    w_r: &[f64],
    temperature_k: f64,
    g_0: Option<f64>,
    g_1: Option<f64>,
) -> Result<BarResult> {
    let n_0 = w_f.len();
    let n_1 = w_r.len();
    if n_0 == 0 || n_1 == 0 {
        return Err(FepError::InvalidInput(
            "BAR requires at least one sample in both states".to_string(),
        ));
    }

    let c = (n_0 as f64 / n_1 as f64).ln();
    let df = solve_bar_root(w_f, w_r, c)?;

    let mut sum_f = 0.0;
    let mut sum_f2 = 0.0;
    for &w in w_f {
        let fv = fermi(c + w - df);
        sum_f += fv;
        sum_f2 += fv * fv;
    }

    let mut sum_r = 0.0;
    let mut sum_r2 = 0.0;
    for &w in w_r {
        let rv = fermi(-c - w + df);
        sum_r += rv;
        sum_r2 += rv * rv;
    }

    if sum_f < 1e-12 || sum_r < 1e-12 {
        return Err(FepError::DegenerateOverlap(format!(
            "BAR degenerate: forward/reverse work distributions have no usable overlap (sum_f={sum_f:.3e}, sum_r={sum_r:.3e})"
        )));
    }

    let g0 = g_0.unwrap_or(1.0).max(1.0);
    let g1 = g_1.unwrap_or(1.0).max(1.0);
    let n_eff_0 = (n_0 as f64) / g0;
    let n_eff_1 = (n_1 as f64) / g1;

    let mean_f = sum_f / (n_0 as f64);
    let mean_f2 = sum_f2 / (n_0 as f64);
    let mean_r = sum_r / (n_1 as f64);
    let mean_r2 = sum_r2 / (n_1 as f64);

    let term_0 = (mean_f2 / (mean_f * mean_f) - 1.0) / n_eff_0;
    let term_1 = (mean_r2 / (mean_r * mean_r) - 1.0) / n_eff_1;
    let sigma_f = (term_0 + term_1).max(0.0).sqrt();

    let kt = kt_kcal(temperature_k);
    let mean_wf = w_f.iter().sum::<f64>() / (n_0 as f64);
    let mean_wr = w_r.iter().sum::<f64>() / (n_1 as f64);

    Ok(BarResult {
        delta_f: df,
        uncertainty_reduced: sigma_f,
        delta_g_kcal: df * kt,
        uncertainty_kcal: sigma_f * kt,
        n_0,
        n_1,
        n_eff_0,
        n_eff_1,
        mean_forward_work: mean_wf,
        mean_reverse_work: mean_wr,
        overlap_proxy: overlap_proxy(w_f, w_r),
    })
}

/// Solve BAR where `w_fwd = U_1(x_0) - U_0(x_0)` and `w_rev_neg = U_0(x_1) - U_1(x_1)`
/// (the standard Crooks / Non-Equilibrium Switching convention where `W_R` is reverse work
/// along `1 -> 0`, i.e. `w_r = -w_rev_neg`).
pub fn bar_crooks(w_fwd_kt: &[f64], w_rev_kt: &[f64], temperature_k: f64) -> Result<BarResult> {
    let w_r: Vec<f64> = w_rev_kt.iter().map(|&w| -w).collect();
    bar_reduced(w_fwd_kt, &w_r, temperature_k, None, None)
}

#[inline]
fn bar_residual(df: f64, w_f: &[f64], w_r: &[f64], c: f64) -> f64 {
    let mut lhs = 0.0;
    for &w in w_f {
        lhs += fermi(c + w - df);
    }
    let mut rhs = 0.0;
    for &w in w_r {
        rhs += fermi(-c - w + df);
    }
    lhs - rhs
}

/// Bracketed Brent's method root-finder for the monotonically increasing BAR residual.
fn solve_bar_root(w_f: &[f64], w_r: &[f64], c: f64) -> Result<f64> {
    let mut min_w = f64::INFINITY;
    let mut max_w = f64::NEG_INFINITY;
    for &w in w_f.iter().chain(w_r.iter()) {
        if w < min_w {
            min_w = w;
        }
        if w > max_w {
            max_w = w;
        }
    }
    let mut lo = min_w - 50.0;
    let mut hi = max_w + 50.0;

    let mut f_lo = bar_residual(lo, w_f, w_r, c);
    let mut f_hi = bar_residual(hi, w_f, w_r, c);

    for _ in 0..30 {
        if f_lo * f_hi <= 0.0 {
            break;
        }
        let span = (hi - lo).max(1.0);
        lo -= span;
        hi += span;
        f_lo = bar_residual(lo, w_f, w_r, c);
        f_hi = bar_residual(hi, w_f, w_r, c);
    }
    if f_lo * f_hi > 0.0 {
        return Err(FepError::Convergence(format!(
            "BAR root not bracketed in [{lo:.3e}, {hi:.3e}]"
        )));
    }

    // Brent's method to 1e-13 tolerance
    let mut a = lo;
    let mut b = hi;
    let mut fa = f_lo;
    let mut fb = f_hi;
    let mut c_pt = a;
    let mut fc = fa;
    let mut d = b - a;
    let mut e = d;

    for _ in 0..200 {
        if fb.abs() == 0.0 {
            return Ok(b);
        }
        if (fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0) {
            c_pt = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c_pt;
            c_pt = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol = 2.0 * f64::EPSILON * b.abs() + 1e-13;
        let m = 0.5 * (c_pt - b);
        if m.abs() <= tol || fb.abs() < 1e-14 {
            return Ok(b);
        }
        if e.abs() >= tol && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (p, q) = if (a - c_pt).abs() < f64::EPSILON {
                (2.0 * m * s, 1.0 - s)
            } else {
                let q0 = fa / fc;
                let r = fb / fc;
                (
                    s * (2.0 * m * q0 * (q0 - r) - (b - a) * (r - 1.0)),
                    (q0 - 1.0) * (r - 1.0) * (s - 1.0),
                )
            };
            let (p, q) = if p > 0.0 { (p, -q) } else { (-p, q) };
            if 2.0 * p < (3.0 * m * q - (tol * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = m;
                e = d;
            }
        } else {
            d = m;
            e = d;
        }
        a = b;
        fa = fb;
        if d.abs() > tol {
            b += d;
        } else {
            b += if m > 0.0 { tol } else { -tol };
        }
        fb = bar_residual(b, w_f, w_r, c);
    }
    Ok(b)
}

fn overlap_proxy(w_f: &[f64], w_r: &[f64]) -> f64 {
    let min_f = w_f.iter().copied().fold(f64::INFINITY, f64::min);
    let max_f = w_f.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let min_r = w_r.iter().copied().fold(f64::INFINITY, f64::min);
    let max_r = w_r.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let lo = min_f.max(min_r);
    let hi = max_f.min(max_r);
    if hi <= lo {
        return 0.0;
    }
    let u_lo = min_f.min(min_r);
    let u_hi = max_f.max(max_r);
    ((hi - lo) / (u_hi - u_lo).max(1e-12)).clamp(0.0, 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn test_bar_unequal_samples_harmonic_exact() {
        // Two 1D harmonic oscillators: U_0(x) = 0.5*k0*x^2, U_1(x) = 0.5*k1*(x - d)^2
        // Exact reduced free energy difference: df = 0.5 * ln(k1 / k0)
        let k0 = 1.0_f64;
        let k1 = 2.0_f64;
        let d = 0.5_f64;
        let exact_df = 0.5 * (k1 / k0).ln();

        let mut rng = ChaCha8Rng::seed_from_u64(12345);
        let mut draw_norm = || {
            let u1: f64 = rng.gen::<f64>().max(1e-12);
            let u2: f64 = rng.gen::<f64>();
            (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
        };

        // Deliberately unequal N_0 = 20000, N_1 = 2500 to test ERRATA 1.5.4-E2!
        let n0 = 20000;
        let n1 = 2500;
        let w_f: Vec<f64> = (0..n0)
            .map(|_| {
                let x = draw_norm() / k0.sqrt();
                0.5 * k1 * (x - d).powi(2) - 0.5 * k0 * x * x
            })
            .collect();
        let w_r: Vec<f64> = (0..n1)
            .map(|_| {
                let x = d + draw_norm() / k1.sqrt();
                0.5 * k1 * (x - d).powi(2) - 0.5 * k0 * x * x
            })
            .collect();

        let res = bar_reduced(&w_f, &w_r, 300.0, None, None).unwrap();
        assert!(
            (res.delta_f - exact_df).abs() < 3.0 * res.uncertainty_reduced.max(0.02),
            "BAR unequal-N mismatch: got {}, exact {}, sigma {}",
            res.delta_f,
            exact_df,
            res.uncertainty_reduced
        );
    }
}
