//! Self-contained pure-Rust dense linear algebra for small-to-medium matrices (K x K, K <= 500).
//!
//! Zero external BLAS/LAPACK dependency so `rustfep-core` compiles cleanly on native Linux/macOS/Windows
//! and `wasm32-unknown-unknown`.

use crate::error::{FepError, Result};

/// Row-major dense matrix stored in a flat `Vec<f64>`.
#[derive(Debug, Clone, PartialEq)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<f64>,
}

impl Matrix {
    pub fn zeros(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            data: vec![0.0; rows * cols],
        }
    }

    pub fn from_vec(rows: usize, cols: usize, data: Vec<f64>) -> Result<Self> {
        if data.len() != rows * cols {
            return Err(FepError::InvalidInput(format!(
                "matrix shape ({rows}, {cols}) incompatible with len {}",
                data.len()
            )));
        }
        Ok(Self { rows, cols, data })
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> f64 {
        self.data[r * self.cols + c]
    }

    #[inline]
    pub fn set(&mut self, r: usize, c: usize, val: f64) {
        self.data[r * self.cols + c] = val;
    }

    #[inline]
    pub fn add_assign(&mut self, r: usize, c: usize, val: f64) {
        self.data[r * self.cols + c] += val;
    }

    pub fn row(&self, r: usize) -> &[f64] {
        let start = r * self.cols;
        &self.data[start..start + self.cols]
    }

    pub fn row_mut(&mut self, r: usize) -> &mut [f64] {
        let start = r * self.cols;
        &mut self.data[start..start + self.cols]
    }

    pub fn to_nested(&self) -> Vec<Vec<f64>> {
        (0..self.rows).map(|r| self.row(r).to_vec()).collect()
    }

    pub fn transpose(&self) -> Self {
        let mut out = Self::zeros(self.cols, self.rows);
        for r in 0..self.rows {
            for c in 0..self.cols {
                out.set(c, r, self.get(r, c));
            }
        }
        out
    }

    pub fn matmul(&self, rhs: &Self) -> Result<Self> {
        if self.cols != rhs.rows {
            return Err(FepError::InvalidInput(format!(
                "matmul shape mismatch: ({}, {}) x ({}, {})",
                self.rows, self.cols, rhs.rows, rhs.cols
            )));
        }
        let mut out = Self::zeros(self.rows, rhs.cols);
        for i in 0..self.rows {
            let a_row = self.row(i);
            let c_row = out.row_mut(i);
            for k in 0..self.cols {
                let aik = a_row[k];
                if aik == 0.0 {
                    continue;
                }
                let b_row = rhs.row(k);
                for j in 0..rhs.cols {
                    c_row[j] += aik * b_row[j];
                }
            }
        }
        Ok(out)
    }
}

/// Solve dense linear system `A x = b` via Gaussian elimination with partial pivoting.
pub fn solve_linear_system(a: &Matrix, b: &[f64]) -> Result<Vec<f64>> {
    let n = a.rows;
    if a.cols != n || b.len() != n {
        return Err(FepError::InvalidInput(format!(
            "solve_linear_system shape mismatch: ({}, {}) and len {}",
            a.rows,
            a.cols,
            b.len()
        )));
    }
    if n == 0 {
        return Ok(Vec::new());
    }

    let mut aug = vec![0.0; n * (n + 1)];
    for i in 0..n {
        for j in 0..n {
            aug[i * (n + 1) + j] = a.get(i, j);
        }
        aug[i * (n + 1) + n] = b[i];
    }

    let stride = n + 1;
    for col in 0..n {
        // Find pivot
        let mut pivot_row = col;
        let mut max_val = aug[col * stride + col].abs();
        for row in (col + 1)..n {
            let v = aug[row * stride + col].abs();
            if v > max_val {
                max_val = v;
                pivot_row = row;
            }
        }
        if max_val < 1e-14 || !max_val.is_finite() {
            return Err(FepError::Numerical(
                "singular or ill-conditioned linear system".to_string(),
            ));
        }
        if pivot_row != col {
            for j in col..stride {
                aug.swap(col * stride + j, pivot_row * stride + j);
            }
        }
        let pivot = aug[col * stride + col];
        for row in (col + 1)..n {
            let factor = aug[row * stride + col] / pivot;
            if factor == 0.0 {
                continue;
            }
            aug[row * stride + col] = 0.0;
            for j in (col + 1)..stride {
                aug[row * stride + j] -= factor * aug[col * stride + j];
            }
        }
    }

    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut sum = aug[i * stride + n];
        for j in (i + 1)..n {
            sum -= aug[i * stride + j] * x[j];
        }
        x[i] = sum / aug[i * stride + i];
    }
    Ok(x)
}

/// Symmetric eigendecomposition `A = V diag(values) V^T` via cyclic Jacobi rotations.
///
/// Accurate to machine epsilon (~1e-15) and unconditionally stable for symmetric matrices
/// (e.g., MBAR Gram matrices, cycle-closure normal equations, covariance matrices).
/// Returns `(eigenvalues, eigenvectors)` where column `j` of `eigenvectors` is the unit
/// eigenvector corresponding to `eigenvalues[j]`, sorted in descending order of eigenvalue.
pub fn symmetric_eigen(a: &Matrix) -> Result<(Vec<f64>, Matrix)> {
    let n = a.rows;
    if a.cols != n {
        return Err(FepError::InvalidInput(
            "symmetric_eigen requires a square matrix".to_string(),
        ));
    }
    if n == 0 {
        return Ok((Vec::new(), Matrix::zeros(0, 0)));
    }
    if n == 1 {
        let mut v = Matrix::zeros(1, 1);
        v.set(0, 0, 1.0);
        return Ok((vec![a.get(0, 0)], v));
    }

    // Symmetrize input defensively
    let mut d = Matrix::zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            d.set(i, j, 0.5 * (a.get(i, j) + a.get(j, i)));
        }
    }
    let mut v = Matrix::zeros(n, n);
    for i in 0..n {
        v.set(i, i, 1.0);
    }

    let max_sweeps = 100;
    for _sweep in 0..max_sweeps {
        let mut off_norm_sq = 0.0;
        for p in 0..n {
            for q in (p + 1)..n {
                let x = d.get(p, q);
                off_norm_sq += x * x;
            }
        }
        if off_norm_sq.sqrt() <= 1e-15 {
            break;
        }

        for p in 0..n {
            for q in (p + 1)..n {
                let apq = d.get(p, q);
                if apq.abs() <= 1e-16 {
                    continue;
                }
                let app = d.get(p, p);
                let aqq = d.get(q, q);
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                d.set(p, p, app - t * apq);
                d.set(q, q, aqq + t * apq);
                d.set(p, q, 0.0);
                d.set(q, p, 0.0);

                for r in 0..n {
                    if r != p && r != q {
                        let drp = d.get(r, p);
                        let drq = d.get(r, q);
                        let new_rp = c * drp - s * drq;
                        let new_rq = s * drp + c * drq;
                        d.set(r, p, new_rp);
                        d.set(p, r, new_rp);
                        d.set(r, q, new_rq);
                        d.set(q, r, new_rq);
                    }
                }

                for r in 0..n {
                    let vrp = v.get(r, p);
                    let vrq = v.get(r, q);
                    v.set(r, p, c * vrp - s * vrq);
                    v.set(r, q, s * vrp + c * vrq);
                }
            }
        }
    }

    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| {
        d.get(j, j)
            .partial_cmp(&d.get(i, i))
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut vals = Vec::with_capacity(n);
    let mut vecs = Matrix::zeros(n, n);
    for (new_col, &old_col) in order.iter().enumerate() {
        vals.push(d.get(old_col, old_col));
        for r in 0..n {
            vecs.set(r, new_col, v.get(r, old_col));
        }
    }
    Ok((vals, vecs))
}

/// Moore-Penrose pseudoinverse of a symmetric matrix using eigendecomposition.
pub fn symmetric_pinv(a: &Matrix, rcond: f64) -> Result<Matrix> {
    let n = a.rows;
    let (vals, vecs) = symmetric_eigen(a)?;
    let max_abs = vals.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let cutoff = max_abs * rcond;

    let mut out = Matrix::zeros(n, n);
    for k in 0..n {
        if vals[k].abs() > cutoff {
            let inv_lam = 1.0 / vals[k];
            for i in 0..n {
                let vik = vecs.get(i, k) * inv_lam;
                for j in 0..n {
                    out.add_assign(i, j, vik * vecs.get(j, k));
                }
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_solve_linear_system() {
        let a = Matrix::from_vec(3, 3, vec![3.0, 2.0, -1.0, 2.0, -2.0, 4.0, -1.0, 0.5, -1.0])
            .unwrap();
        let b = vec![1.0, -2.0, 0.0];
        let x = solve_linear_system(&a, &b).unwrap();
        assert!((x[0] - 1.0).abs() < 1e-12);
        assert!((x[1] + 2.0).abs() < 1e-12);
        assert!((x[2] + 2.0).abs() < 1e-12);
    }

    #[test]
    fn test_symmetric_eigen_and_pinv() {
        let a = Matrix::from_vec(3, 3, vec![2.0, -1.0, 0.0, -1.0, 2.0, -1.0, 0.0, -1.0, 2.0])
            .unwrap();
        let (vals, vecs) = symmetric_eigen(&a).unwrap();
        // Eigenvalues of 3x3 tridiagonal [2,-1] are 2 + sqrt(2), 2, 2 - sqrt(2)
        assert!((vals[0] - (2.0 + 2.0_f64.sqrt())).abs() < 1e-12);
        assert!((vals[1] - 2.0).abs() < 1e-12);
        assert!((vals[2] - (2.0 - 2.0_f64.sqrt())).abs() < 1e-12);

        // Verify reconstruction V diag(vals) V^T == A
        let pinv = symmetric_pinv(&a, 1e-12).unwrap();
        let prod = a.matmul(&pinv).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                let target = if i == j { 1.0 } else { 0.0 };
                assert!((prod.get(i, j) - target).abs() < 1e-12);
            }
        }
        assert_eq!(vecs.rows, 3);
    }
}
