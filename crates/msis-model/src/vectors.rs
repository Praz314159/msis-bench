use serde::{Deserialize, Serialize};

use crate::matrix::{canonicalize_sign, l2_norm, linf_norm};

/// A vector in the full ambient space `Z^m` (`x = (z, r)` for systematic `H = [A | I_n]`).
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct FullVec(Vec<i64>);

impl FullVec {
    #[inline]
    pub fn new(coords: Vec<i64>) -> Self {
        Self(coords)
    }

    #[inline]
    pub fn as_slice(&self) -> &[i64] {
        &self.0
    }

    #[inline]
    pub fn as_mut_slice(&mut self) -> &mut [i64] {
        &mut self.0
    }

    #[inline]
    pub fn into_inner(self) -> Vec<i64> {
        self.0
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.0.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    #[inline]
    pub fn linf(&self) -> i64 {
        linf_norm(&self.0)
    }

    #[inline]
    pub fn l2(&self) -> f64 {
        l2_norm(&self.0)
    }
}

/// A vector in the peeled Zone-2 sublattice `Lambda_2 subset Z^{m_2}` (`v = (z, r_2)`).
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct Zone2Vec(Vec<i64>);

impl Zone2Vec {
    #[inline]
    pub fn new(coords: Vec<i64>) -> Self {
        Self(coords)
    }

    #[inline]
    pub fn from_canonical(mut coords: Vec<i64>) -> Self {
        canonicalize_sign(&mut coords);
        Self(coords)
    }

    #[inline]
    pub fn as_slice(&self) -> &[i64] {
        &self.0
    }

    #[inline]
    pub fn as_mut_slice(&mut self) -> &mut [i64] {
        &mut self.0
    }

    #[inline]
    pub fn into_inner(self) -> Vec<i64> {
        self.0
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.0.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    #[inline]
    pub fn l2(&self) -> f64 {
        l2_norm(&self.0)
    }
}

/// A `k1`-coordinate Zone-1 modular residue `u(v) = -A_1 z mod q` with every entry in `[0, q)`.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct Zone1Residue(Vec<i64>);

impl Zone1Residue {
    #[inline]
    pub fn new(coords: Vec<i64>) -> Self {
        Self(coords)
    }

    #[inline]
    pub fn as_slice(&self) -> &[i64] {
        &self.0
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.0.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// Independent verification report for a candidate full-space vector `x in Z^m`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VerificationReport {
    pub valid: bool,
    pub nonzero: bool,
    pub modular_ok: bool,
    pub norm_ok: bool,
    pub linf: i64,
    /// `l_infty` norm on the first `m - n` coordinates (`z` on `A`).
    pub linf_z: i64,
    /// `l_infty` norm on the last `n` coordinates (`r` on `I_n`).
    pub linf_r: i64,
    pub l2: f64,
    pub l4: f64,
    pub l1: i128,
    pub nnz: usize,
    pub l2_over_q: f64,
    /// Worst coordinate ratio `max_j |x_j| / bound(j)`.
    pub max_bound_ratio: f64,
}

/// Proof-carrying valid solution: can only be constructed by `SisInstance::verify`,
/// guaranteeing `H x == 0 (mod q)`, `x != 0 (mod q)`, and exact `i128`-checked norm bounds.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VerifiedSolution {
    vector: FullVec,
    report: VerificationReport,
}

impl VerifiedSolution {
    pub(crate) fn new_verified(vector: FullVec, report: VerificationReport) -> Self {
        debug_assert!(report.valid);
        Self { vector, report }
    }

    #[inline]
    pub fn vector(&self) -> &FullVec {
        &self.vector
    }

    #[inline]
    pub fn report(&self) -> &VerificationReport {
        &self.report
    }
}
