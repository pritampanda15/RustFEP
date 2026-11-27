//! Time-series statistical mechanics: autocorrelation, statistical inefficiency `g`,
//! automatic equilibration detection (Chodera 2016 `detect_equilibration`),
//! subsampling, and block-averaging plateau diagnostics.

use serde::{Deserialize, Serialize};

/// Result of automatic equilibration detection (Chodera 2016, JCTC 12:1799).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EquilibrationResult {
    /// Optimal equilibration cutoff index `t0` (discard `0..t0`).
    pub t0: usize,
    /// Statistical inefficiency `g` of the equilibrated segment `series[t0..]`.
    pub g: f64,
    /// Maximized effective number of uncorrelated samples `N_eff = (N - t0) / g`.
    pub n_eff: f64,
    /// Fraction of frames discarded as burn-in (`t0 / N`).
    pub discarded_fraction: f64,
}

/// Block-averaging variance plateau diagnostic (ERRATA 1.5.4-E4).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BlockPlateauResult {
    pub g_autocorr: f64,
    pub g_block_max: f64,
    pub recommended_block_length: usize,
    pub plateaued: bool,
    pub curve: Vec<(usize, f64)>,
}

/// Estimate statistical inefficiency `g >= 1.0` via Chodera et al. (2007) truncated
/// autocorrelation sum:
///
/// ```text
/// g = 1 + 2 * sum_{t=1}^{T} (1 - t/N) * C(t)
/// ```
///
/// truncated at the first lag `t > mintime` where `C(t) <= 0`.
/// Uses O(N log N) Radix-2 FFT autocorrelation for large `N >= 512` and direct O(N * T)
/// summation for short series.
pub fn statistical_inefficiency(series: &[f64], mintime: usize) -> f64 {
    let n = series.len();
    if n < 2 {
        return 1.0;
    }

    let mean = series.iter().sum::<f64>() / (n as f64);
    let mut dx = Vec::with_capacity(n);
    let mut var_sum = 0.0;
    for &x in series {
        let d = x - mean;
        dx.push(d);
        var_sum += d * d;
    }
    let sigma_sq = var_sum / (n as f64);
    if sigma_sq <= 1e-30 || !sigma_sq.is_finite() {
        return 1.0;
    }

    if n >= 512 {
        // Compute full autocorrelation via FFT in O(N log N)
        let acf = autocorrelation_fft(&dx, sigma_sq);
        let mut g = 1.0;
        let nf = n as f64;
        for t in 1..(n - 1) {
            let c = acf[t];
            if c <= 0.0 && t > mintime {
                break;
            }
            g += 2.0 * c * (1.0 - (t as f64) / nf);
        }
        return g.max(1.0);
    }

    let mut g = 1.0;
    let nf = n as f64;
    for t in 1..(n - 1) {
        let m = n - t;
        let mut cov = 0.0;
        for i in 0..m {
            cov += dx[i] * dx[i + t];
        }
        let c = (cov / (m as f64)) / sigma_sq;
        if c <= 0.0 && t > mintime {
            break;
        }
        g += 2.0 * c * (1.0 - (t as f64) / nf);
    }
    g.max(1.0)
}

/// Automatic equilibration detection maximizing `N_eff(t0) = (N - t0) / g(series[t0..])`
/// (Chodera 2016, *J. Chem. Theory Comput.* 12, 1799–1805).
///
/// `nskip`: evaluates candidate `t0` every `nskip` frames (auto-chosen to cap runtime when `None`).
pub fn detect_equilibration(series: &[f64], nskip: Option<usize>) -> EquilibrationResult {
    let n = series.len();
    if n < 6 {
        let g = statistical_inefficiency(series, 3);
        return EquilibrationResult {
            t0: 0,
            g,
            n_eff: (n as f64) / g,
            discarded_fraction: 0.0,
        };
    }

    // Search at most ~100 candidate t0 positions up to 80% of trajectory for O(N log N) speed
    let step = nskip.unwrap_or_else(|| (n / 100).max(1)).max(1);
    let max_t0 = (n * 4 / 5).min(n.saturating_sub(4));

    let mut best_t0 = 0usize;
    let mut best_g = 1.0_f64;
    let mut best_neff = -1.0_f64;

    let mut t = 0usize;
    while t <= max_t0 {
        let slice = &series[t..];
        let g = statistical_inefficiency(slice, 3);
        let neff = (slice.len() as f64) / g;
        if neff > best_neff {
            best_neff = neff;
            best_t0 = t;
            best_g = g;
        }
        t += step;
    }

    EquilibrationResult {
        t0: best_t0,
        g: best_g,
        n_eff: best_neff.max(1.0),
        discarded_fraction: (best_t0 as f64) / (n as f64),
    }
}

/// Subsample indices starting at `t0` with stride `ceil(g)`.
pub fn subsample_indices(n: usize, t0: usize, g: f64) -> Vec<usize> {
    let stride = (g.ceil() as usize).max(1);
    (t0..n).step_by(stride).collect()
}

/// Independent block-averaging statistical inefficiency & plateau detector (ERRATA 1.5.4-E4).
pub fn block_plateau_diagnostic(series: &[f64], plateau_tolerance: f64) -> BlockPlateauResult {
    let n = series.len();
    let g_ac = statistical_inefficiency(series, 3);
    let base_b = (g_ac.ceil() as usize).max(1);
    if n < 8 {
        return BlockPlateauResult {
            g_autocorr: g_ac,
            g_block_max: g_ac,
            recommended_block_length: base_b,
            plateaued: true,
            curve: Vec::new(),
        };
    }

    let mean = series.iter().sum::<f64>() / (n as f64);
    let var = series.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / ((n - 1) as f64);
    if var <= 1e-30 {
        return BlockPlateauResult {
            g_autocorr: 1.0,
            g_block_max: 1.0,
            recommended_block_length: 1,
            plateaued: true,
            curve: Vec::new(),
        };
    }

    let mut curve = Vec::new();
    let mut g_block_max = 1.0_f64;
    let mut b = 1usize;
    while n / b >= 5 {
        let nb = n / b;
        let mut means = Vec::with_capacity(nb);
        for blk in 0..nb {
            let s = &series[blk * b..(blk + 1) * b];
            means.push(s.iter().sum::<f64>() / (b as f64));
        }
        let bm = means.iter().sum::<f64>() / (nb as f64);
        let bvar = means.iter().map(|m| (m - bm).powi(2)).sum::<f64>() / ((nb - 1) as f64);
        let g_b = ((b as f64) * bvar / var).max(0.0);
        if g_b > g_block_max {
            g_block_max = g_b;
        }
        curve.push((b, g_b));
        b *= 2;
    }

    // Check multiples of ceil(g) for plateau
    let mut mult_curve = Vec::new();
    for m in [1usize, 2, 4, 8] {
        let bl = base_b * m;
        let nb = n / bl;
        if nb < 3 {
            break;
        }
        let mut means = Vec::with_capacity(nb);
        for blk in 0..nb {
            let s = &series[blk * bl..(blk + 1) * bl];
            means.push(s.iter().sum::<f64>() / (bl as f64));
        }
        let bm = means.iter().sum::<f64>() / (nb as f64);
        let bvar = means.iter().map(|m| (m - bm).powi(2)).sum::<f64>() / ((nb - 1) as f64);
        mult_curve.push((bl, (bl as f64) * bvar / var));
    }

    let mut rec_b = base_b;
    let mut plateaued = false;
    if mult_curve.len() >= 2 {
        rec_b = mult_curve.last().unwrap().0;
        for i in 1..mult_curve.len() {
            let prev = mult_curve[i - 1].1;
            let cur = mult_curve[i].1;
            if prev > 0.0 && (cur - prev) / prev <= plateau_tolerance {
                rec_b = mult_curve[i - 1].0;
                plateaued = true;
                break;
            }
        }
    }

    BlockPlateauResult {
        g_autocorr: g_ac,
        g_block_max,
        recommended_block_length: rec_b,
        plateaued,
        curve,
    }
}

/// Zero-padded Radix-2 Cooley-Tukey FFT autocorrelation of zero-mean `dx`.
fn autocorrelation_fft(dx: &[f64], sigma_sq: f64) -> Vec<f64> {
    let n = dx.len();
    let fft_len = (2 * n).next_power_of_two();
    let mut re = vec![0.0_f64; fft_len];
    let mut im = vec![0.0_f64; fft_len];
    re[..n].copy_from_slice(dx);

    fft_in_place(&mut re, &mut im, false);
    for i in 0..fft_len {
        let p = re[i] * re[i] + im[i] * im[i];
        re[i] = p;
        im[i] = 0.0;
    }
    fft_in_place(&mut re, &mut im, true);

    let mut out = Vec::with_capacity(n);
    for t in 0..n {
        let m = (n - t) as f64;
        out.push((re[t] / m) / sigma_sq);
    }
    out
}

fn fft_in_place(re: &mut [f64], im: &mut [f64], inverse: bool) {
    let n = re.len();
    // Bit-reversal permutation
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while (j & bit) != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            re.swap(i, j);
            im.swap(i, j);
        }
    }

    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        let angle = sign * 2.0 * std::f64::consts::PI / (len as f64);
        let wlen_re = angle.cos();
        let wlen_im = angle.sin();
        let mut i = 0usize;
        while i < n {
            let mut w_re = 1.0;
            let mut w_im = 0.0;
            for k in 0..half {
                let u_re = re[i + k];
                let u_im = im[i + k];
                let v_re = re[i + k + half] * w_re - im[i + k + half] * w_im;
                let v_im = re[i + k + half] * w_im + im[i + k + half] * w_re;
                re[i + k] = u_re + v_re;
                im[i + k] = u_im + v_im;
                re[i + k + half] = u_re - v_re;
                im[i + k + half] = u_im - v_im;

                let next_w_re = w_re * wlen_re - w_im * wlen_im;
                w_im = w_re * wlen_im + w_im * wlen_re;
                w_re = next_w_re;
            }
            i += len;
        }
        len <<= 1;
    }

    if inverse {
        let inv_n = 1.0 / (n as f64);
        for i in 0..n {
            re[i] *= inv_n;
            im[i] *= inv_n;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn test_statistical_inefficiency_ar1() {
        // AR(1): x_{t+1} = phi * x_t + eps has theoretical g = (1 + phi)/(1 - phi)
        let phi = 0.7_f64;
        let expected_g = (1.0 + phi) / (1.0 - phi); // 5.667
        let mut rng = ChaCha8Rng::seed_from_u64(42);
        let n = 4000;
        let mut x = vec![0.0; n];
        for i in 1..n {
            let u1: f64 = rng.gen::<f64>().max(1e-12);
            let u2: f64 = rng.gen::<f64>();
            let z = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
            x[i] = phi * x[i - 1] + z;
        }
        let g = statistical_inefficiency(&x, 3);
        assert!(
            (g - expected_g).abs() < 1.2,
            "expected g ~ {expected_g:.2}, got {g:.2}"
        );
    }

    #[test]
    fn test_detect_equilibration_catches_drift() {
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let mut x = Vec::with_capacity(1000);
        for i in 0..1000 {
            let drift = if i < 250 {
                10.0 * (-(i as f64) / 60.0).exp()
            } else {
                0.0
            };
            let noise: f64 = rng.gen::<f64>() - 0.5;
            x.push(drift + noise);
        }
        let eq = detect_equilibration(&x, Some(10));
        assert!(
            eq.t0 >= 100 && eq.t0 <= 400,
            "expected t0 near burn-in end, got {}",
            eq.t0
        );
    }
}
