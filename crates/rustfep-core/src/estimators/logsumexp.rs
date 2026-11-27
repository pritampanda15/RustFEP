//! Numerically stable log-sum-exp primitives.

/// Compute `ln(sum_i exp(x_i))` without overflow or underflow.
#[inline]
pub fn logsumexp(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        return f64::NEG_INFINITY;
    }
    let mut max_val = f64::NEG_INFINITY;
    for &x in xs {
        if x > max_val {
            max_val = x;
        }
    }
    if !max_val.is_finite() {
        return max_val;
    }
    let mut sum = 0.0;
    for &x in xs {
        sum += (x - max_val).exp();
    }
    max_val + sum.ln()
}

/// Compute `ln(exp(a) + exp(b))` without overflow or underflow.
#[inline]
pub fn logaddexp(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let (hi, lo) = if a >= b { (a, b) } else { (b, a) };
    hi + (lo - hi).exp().ln_1p()
}

/// Numerically stable Fermi-Dirac logistic function `f(z) = 1 / (1 + exp(z))`.
#[inline]
pub fn fermi(z: f64) -> f64 {
    if z >= 0.0 {
        let e = (-z).exp();
        e / (1.0 + e)
    } else {
        1.0 / (1.0 + z.exp())
    }
}
