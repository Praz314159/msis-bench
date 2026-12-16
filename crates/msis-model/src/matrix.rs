use std::ops::{Index, IndexMut};

use serde::{Deserialize, Serialize};

/// Contiguous row-major dense matrix.
///
/// Using a single flat `Vec<T>` instead of `Vec<Vec<T>>` eliminates pointer chasing
/// inside LLL, BKZ, GSO updates, and GaussSieve inner products while keeping row
/// slicing (`&mat[i]`) zero-cost and auto-vectorizable.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Matrix<T> {
    rows: usize,
    cols: usize,
    data: Vec<T>,
}

impl<T> Matrix<T> {
    #[inline]
    pub const fn rows(&self) -> usize {
        self.rows
    }

    #[inline]
    pub const fn cols(&self) -> usize {
        self.cols
    }

    #[inline]
    pub fn as_slice(&self) -> &[T] {
        &self.data
    }

    #[inline]
    pub fn as_mut_slice(&mut self) -> &mut [T] {
        &mut self.data
    }

    #[inline]
    pub fn row(&self, r: usize) -> &[T] {
        let start = r * self.cols;
        &self.data[start..start + self.cols]
    }

    #[inline]
    pub fn row_mut(&mut self, r: usize) -> &mut [T] {
        let start = r * self.cols;
        &mut self.data[start..start + self.cols]
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> &T {
        &self.data[r * self.cols + c]
    }

    #[inline]
    pub fn get_mut(&mut self, r: usize, c: usize) -> &mut T {
        &mut self.data[r * self.cols + c]
    }

    /// Iterate over row slices `&[T]`.
    #[inline]
    pub fn row_iter(&self) -> impl ExactSizeIterator<Item = &[T]> {
        self.data.chunks_exact(self.cols)
    }

    /// Swap two rows in place with zero heap allocation.
    pub fn swap_rows(&mut self, a: usize, b: usize) {
        if a == b {
            return;
        }
        let (lo, hi) = if a < b { (a, b) } else { (b, a) };
        let split = hi * self.cols;
        let (left, right) = self.data.split_at_mut(split);
        let ra = &mut left[lo * self.cols..(lo + 1) * self.cols];
        let rb = &mut right[..self.cols];
        ra.swap_with_slice(rb);
    }

    /// Split two distinct rows mutably without copying.
    #[inline]
    pub fn two_rows_mut(&mut self, a: usize, b: usize) -> (&mut [T], &mut [T]) {
        assert_ne!(a, b, "two_rows_mut requires distinct row indices");
        if a < b {
            let (left, right) = self.data.split_at_mut(b * self.cols);
            (
                &mut left[a * self.cols..(a + 1) * self.cols],
                &mut right[..self.cols],
            )
        } else {
            let (left, right) = self.data.split_at_mut(a * self.cols);
            (
                &mut right[..self.cols],
                &mut left[b * self.cols..(b + 1) * self.cols],
            )
        }
    }
}

impl<T: Clone + Default> Matrix<T> {
    pub fn zeros(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            data: vec![T::default(); rows * cols],
        }
    }
}

impl<T: Clone> Matrix<T> {
    pub fn from_flat(rows: usize, cols: usize, data: Vec<T>) -> Self {
        assert_eq!(
            rows * cols,
            data.len(),
            "flat buffer length {} does not match {rows}x{cols}",
            data.len()
        );
        Self { rows, cols, data }
    }

    pub fn from_rows(rows_vec: &[Vec<T>]) -> Self {
        let rows = rows_vec.len();
        let cols = rows_vec.first().map(|r| r.len()).unwrap_or(0);
        let mut data = Vec::with_capacity(rows * cols);
        for r in rows_vec {
            assert_eq!(r.len(), cols, "ragged matrix row");
            data.extend_from_slice(r);
        }
        Self { rows, cols, data }
    }

    pub fn to_rows(&self) -> Vec<Vec<T>> {
        self.row_iter().map(|r| r.to_vec()).collect()
    }
}

impl<T> Index<usize> for Matrix<T> {
    type Output = [T];
    #[inline]
    fn index(&self, r: usize) -> &Self::Output {
        self.row(r)
    }
}

impl<T> IndexMut<usize> for Matrix<T> {
    #[inline]
    fn index_mut(&mut self, r: usize) -> &mut Self::Output {
        self.row_mut(r)
    }
}

/// Exact `l_infty` norm of an integer slice.
#[inline]
pub fn linf_norm(v: &[i64]) -> i64 {
    v.iter().map(|&x| x.abs()).max().unwrap_or(0)
}

/// Exact `l_1` norm of an integer slice.
#[inline]
pub fn l1_norm(v: &[i64]) -> i128 {
    v.iter().map(|&x| (x as i128).abs()).sum()
}

/// Euclidean (`l_2`) norm of an integer slice.
#[inline]
pub fn l2_norm(v: &[i64]) -> f64 {
    let s: f64 = v.iter().map(|&x| (x as f64) * (x as f64)).sum();
    s.sqrt()
}

/// `l_4` norm of an integer slice.
#[inline]
pub fn l4_norm(v: &[i64]) -> f64 {
    let s: f64 = v
        .iter()
        .map(|&x| {
            let xf = x as f64;
            let x2 = xf * xf;
            x2 * x2
        })
        .sum();
    s.powf(0.25)
}

/// Inner product of two `f64` slices.
#[inline]
pub fn dot_f64(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(&x, &y)| x * y).sum()
}

/// Inner product of two `i64` slices computed in `f64`.
#[inline]
pub fn dot_i64_f64(a: &[i64], b: &[i64]) -> f64 {
    a.iter()
        .zip(b.iter())
        .map(|(&x, &y)| (x as f64) * (y as f64))
        .sum()
}

/// Canonicalize the sign of a nonzero integer vector so its first nonzero entry is positive.
#[inline]
pub fn canonicalize_sign(v: &mut [i64]) {
    for &x in v.iter() {
        if x != 0 {
            if x < 0 {
                for c in v.iter_mut() {
                    *c = -*c;
                }
            }
            return;
        }
    }
}

/// Smooth `l_infty` proxy score `||v||_infty + 0.05 * ||v||_8`.
#[inline]
pub fn smooth_linf_score(v: &[i64], scale: f64) -> f64 {
    let linf = linf_norm(v) as f64;
    let inv = 1.0 / scale.max(1.0);
    let mut sum_p = 0.0f64;
    for &x in v {
        let t = (x as f64) * inv;
        let t2 = t * t;
        let t4 = t2 * t2;
        sum_p += t4 * t4;
    }
    linf + 0.05 * sum_p.powf(0.125) * scale
}
