//! Thermodynamic Integration (TI) with Trapezoid, Simpson, and Natural Cubic Spline quadrature,
//! explicit multi-channel chain rule, and correlation-corrected error propagation.

use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};
use crate::linalg::{solve_linear_system, Matrix};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum QuadratureRule {
    Trapezoid,
    Simpson,
    CubicSpline,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TiResult {
    pub delta_g: f64,
    pub uncertainty: f64,
    pub lambdas: Vec<f64>,
    pub dudl_mean: Vec<f64>,
    pub dudl_variance: Vec<f64>,
    pub dudl_stderr: Vec<f64>,
    pub quadrature_weights: Vec<f64>,
    pub g_per_window: Vec<f64>,
    pub rule: QuadratureRule,
}

/// Compute exact quadrature weights for Trapezoid, Simpson (uniform odd-point grid),
/// or Natural Cubic Spline integration of `int y(x) dx` as a linear combination `sum_i w_i y_i`.
pub fn quadrature_weights(lambdas: &[f64], rule: QuadratureRule) -> Result<Vec<f64>> {
    let n = lambdas.len();
    if n < 2 {
        return Err(FepError::InvalidInput(
            "TI requires at least 2 lambda windows".to_string(),
        ));
    }
    for i in 1..n {
        if lambdas[i] <= lambdas[i - 1] {
            return Err(FepError::InvalidInput(format!(
                "lambdas must be strictly increasing (index {i}: {} <= {})",
                lambdas[i],
                lambdas[i - 1]
            )));
        }
    }

    match rule {
        QuadratureRule::Trapezoid => {
            let mut w = vec![0.0; n];
            w[0] = 0.5 * (lambdas[1] - lambdas[0]);
            w[n - 1] = 0.5 * (lambdas[n - 1] - lambdas[n - 2]);
            for i in 1..(n - 1) {
                w[i] = 0.5 * (lambdas[i + 1] - lambdas[i - 1]);
            }
            Ok(w)
        }
        QuadratureRule::Simpson => {
            if n % 2 == 0 {
                return Err(FepError::InvalidInput(format!(
                    "Simpson's rule requires an odd number of points (even intervals); got {n}"
                )));
            }
            let h0 = lambdas[1] - lambdas[0];
            for i in 1..n {
                let h = lambdas[i] - lambdas[i - 1];
                if (h - h0).abs() > 1e-7 * h0.abs().max(1.0) {
                    return Err(FepError::InvalidInput(
                        "Simpson's rule requires uniform lambda spacing; use Trapezoid or CubicSpline"
                            .to_string(),
                    ));
                }
            }
            let mut w = vec![1.0; n];
            for i in (1..(n - 1)).step_by(2) {
                w[i] = 4.0;
            }
            for i in (2..(n - 1)).step_by(2) {
                w[i] = 2.0;
            }
            for wi in &mut w {
                *wi *= h0 / 3.0;
            }
            Ok(w)
        }
        QuadratureRule::CubicSpline => {
            if n == 2 {
                return quadrature_weights(lambdas, QuadratureRule::Trapezoid);
            }
            // Integral of a natural cubic spline S(x) is linear in y_0..y_{n-1}:
            // Compute exact quadrature weights by evaluating the integral on basis vectors e_j.
            let mut w = vec![0.0; n];
            let mut basis = vec![0.0; n];
            for j in 0..n {
                basis[j] = 1.0;
                w[j] = natural_cubic_spline_integral(lambdas, &basis)?;
                basis[j] = 0.0;
            }
            Ok(w)
        }
    }
}

/// Integrate `y(x)` over `[x[0], x[n-1]]` using a natural cubic spline (`S''(x_0) = S''(x_{n-1}) = 0`).
pub fn natural_cubic_spline_integral(x: &[f64], y: &[f64]) -> Result<f64> {
    let n = x.len();
    if n < 2 || y.len() != n {
        return Err(FepError::InvalidInput(
            "spline requires matching x and y of length >= 2".to_string(),
        ));
    }
    if n == 2 {
        return Ok(0.5 * (x[1] - x[0]) * (y[0] + y[1]));
    }

    let h: Vec<f64> = (0..(n - 1)).map(|i| x[i + 1] - x[i]).collect();
    let m_dim = n - 2; // interior second derivatives M_1 .. M_{n-2}
    let mut a = Matrix::zeros(m_dim, m_dim);
    let mut rhs = vec![0.0; m_dim];

    for i in 0..m_dim {
        let hi = h[i];
        let hi1 = h[i + 1];
        a.set(i, i, 2.0 * (hi + hi1));
        if i > 0 {
            a.set(i, i - 1, hi);
        }
        if i + 1 < m_dim {
            a.set(i, i + 1, hi1);
        }
        rhs[i] = 6.0 * ((y[i + 2] - y[i + 1]) / hi1 - (y[i + 1] - y[i]) / hi);
    }

    let m_int = solve_linear_system(&a, &rhs)?;
    let mut m = vec![0.0; n];
    m[1..(n - 1)].copy_from_slice(&m_int);

    // Exact integral of cubic spline on [x_i, x_{i+1}]:
    // (h_i / 2) * (y_i + y_{i+1}) - (h_i^3 / 24) * (M_i + M_{i+1})
    let mut integral = 0.0;
    for i in 0..(n - 1) {
        let hi = h[i];
        integral += 0.5 * hi * (y[i] + y[i + 1]) - (hi.powi(3) / 24.0) * (m[i] + m[i + 1]);
    }
    Ok(integral)
}

/// Evaluate Thermodynamic Integration across windows (units match input `dudl_samples`).
///
/// If `statistical_inefficiencies` is provided, per-window standard error is
/// `sqrt(Var(dU/dλ) * g_k / N_k)`; otherwise `g_k = 1.0`.
pub fn ti(
    lambdas: &[f64],
    dudl_samples: &[&[f64]],
    rule: QuadratureRule,
    statistical_inefficiencies: Option<&[f64]>,
) -> Result<TiResult> {
    let k = lambdas.len();
    if dudl_samples.len() != k {
        return Err(FepError::InvalidInput(format!(
            "expected {k} dU/dλ sample arrays, got {}",
            dudl_samples.len()
        )));
    }
    let weights = quadrature_weights(lambdas, rule)?;

    let mut means = Vec::with_capacity(k);
    let mut vars = Vec::with_capacity(k);
    let mut stderrs = Vec::with_capacity(k);
    let mut gs = Vec::with_capacity(k);

    for (i, s) in dudl_samples.iter().enumerate() {
        let n = s.len();
        if n == 0 {
            return Err(FepError::InvalidInput(format!(
                "window {i} has empty dU/dλ samples"
            )));
        }
        let mean = s.iter().sum::<f64>() / (n as f64);
        let var = if n > 1 {
            s.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / ((n - 1) as f64)
        } else {
            0.0
        };
        let g = statistical_inefficiencies
            .and_then(|arr| arr.get(i).copied())
            .unwrap_or(1.0)
            .max(1.0);
        let n_eff = ((n as f64) / g).max(1.0);
        let se = (var / n_eff).sqrt();
        means.push(mean);
        vars.push(var);
        stderrs.push(se);
        gs.push(g);
    }

    let delta_g: f64 = weights.iter().zip(&means).map(|(w, m)| w * m).sum();
    let var_dg: f64 = weights
        .iter()
        .zip(&stderrs)
        .map(|(w, se)| (w * se).powi(2))
        .sum();

    Ok(TiResult {
        delta_g,
        uncertainty: var_dg.sqrt(),
        lambdas: lambdas.to_vec(),
        dudl_mean: means,
        dudl_variance: vars,
        dudl_stderr: stderrs,
        quadrature_weights: weights,
        g_per_window: gs,
        rule,
    })
}

/// Multi-channel TI: integrates each alchemical channel `c` against its own monotonic
/// lambda coordinate `channel_lambdas[c]` (handling staged schedules where some channels
/// are constant over segments, e.g. discharge then vdW!).
pub fn ti_multichannel(
    channel_lambdas: &[Vec<f64>],
    channel_dudl_means: &[Vec<f64>],
    channel_dudl_stderrs: &[Vec<f64>],
) -> Result<(f64, f64)> {
    let n_ch = channel_lambdas.len();
    if channel_dudl_means.len() != n_ch || channel_dudl_stderrs.len() != n_ch {
        return Err(FepError::InvalidInput(
            "multichannel TI input lengths do not match".to_string(),
        ));
    }
    let mut total_dg = 0.0;
    let mut total_var = 0.0;
    for c in 0..n_ch {
        let lam = &channel_lambdas[c];
        let means = &channel_dudl_means[c];
        let errs = &channel_dudl_stderrs[c];
        let k = lam.len();
        if k < 2 || means.len() != k || errs.len() != k {
            return Err(FepError::InvalidInput(format!(
                "channel {c} has invalid length {k}"
            )));
        }
        // Trapezoidal integration handles repeated/flat channel segments cleanly (dl = 0 -> 0 contribution)
        let mut w = vec![0.0; k];
        for i in 0..(k - 1) {
            let dl = lam[i + 1] - lam[i];
            w[i] += 0.5 * dl;
            w[i + 1] += 0.5 * dl;
        }
        for i in 0..k {
            total_dg += w[i] * means[i];
            total_var += (w[i] * errs[i]).powi(2);
        }
    }
    Ok((total_dg, total_var.sqrt()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ti_polynomial_exactness() {
        // f(x) = 3 x^2 => integral from 0 to 1 is 1.0
        let lam: Vec<f64> = (0..=10).map(|i| i as f64 / 10.0).collect();
        let vals: Vec<Vec<f64>> = lam.iter().map(|&x| vec![3.0 * x * x; 5]).collect();
        let refs: Vec<&[f64]> = vals.iter().map(|v| v.as_slice()).collect();

        let r_trap = ti(&lam, &refs, QuadratureRule::Trapezoid, None).unwrap();
        let r_simp = ti(&lam, &refs, QuadratureRule::Simpson, None).unwrap();
        let r_spline = ti(&lam, &refs, QuadratureRule::CubicSpline, None).unwrap();

        assert!((r_trap.delta_g - 1.005).abs() < 1e-12);
        assert!((r_simp.delta_g - 1.0).abs() < 1e-12);
        assert!((r_spline.delta_g - 1.0).abs() < 1e-3);
    }
}
