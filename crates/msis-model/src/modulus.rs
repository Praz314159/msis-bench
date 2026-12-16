use serde::{Deserialize, Serialize};

/// Overflow-safe modular arithmetic over `Z_q` (`q >= 2`).
///
/// Centralizing `i128` modular reduction in a small `Copy` type prevents accidental
/// signed-remainder (`%`) vs. Euclidean (`rem_euclid`) or centered-residue bugs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct Modulus(i64);

impl Modulus {
    /// Exact FIPS 204 ML-DSA prime modulus `2^23 - 2^13 + 1 = 8_380_417`.
    pub const MLDSA_Q: Self = Self(8_380_417);

    /// Construct a validated modulus `q >= 2`.
    #[inline]
    pub fn new(q: i64) -> Self {
        assert!(q >= 2, "modulus q must be >= 2 (got {q})");
        Self(q)
    }

    #[inline]
    pub const fn value(self) -> i64 {
        self.0
    }

    #[inline]
    pub const fn as_i128(self) -> i128 {
        self.0 as i128
    }

    #[inline]
    pub const fn as_f64(self) -> f64 {
        self.0 as f64
    }

    /// Positive canonical residue in `[0, q)`.
    #[inline]
    pub const fn pos(self, a: i128) -> i64 {
        a.rem_euclid(self.0 as i128) as i64
    }

    /// Centered canonical residue in `(-q/2, q/2]`.
    #[inline]
    pub const fn center(self, a: i128) -> i64 {
        let q128 = self.0 as i128;
        let mut r = a.rem_euclid(q128);
        if r > q128 / 2 {
            r -= q128;
        }
        r as i64
    }

    /// Negate a residue `u in [0, q)` while staying in `[0, q)`.
    #[inline]
    pub const fn neg_pos(self, u: i64) -> i64 {
        let r = u.rem_euclid(self.0);
        if r == 0 {
            0
        } else {
            self.0 - r
        }
    }

    /// Centered difference `(a - b) mod q` in `(-q/2, q/2]`.
    #[inline]
    pub const fn sub_center(self, a: i64, b: i64) -> i64 {
        self.center(a as i128 - b as i128)
    }

    /// Multiplicative inverse of `a` modulo `q` via the extended Euclidean algorithm.
    pub fn inv(self, a: i64) -> Option<i64> {
        let q128 = self.0 as i128;
        let mut t: i128 = 0;
        let mut new_t: i128 = 1;
        let mut r: i128 = q128;
        let mut new_r: i128 = (a as i128).rem_euclid(q128);
        while new_r != 0 {
            let quot = r / new_r;
            (t, new_t) = (new_t, t - quot * new_t);
            (r, new_r) = (new_r, r - quot * new_r);
        }
        if r != 1 {
            return None;
        }
        Some(t.rem_euclid(q128) as i64)
    }

    /// Center every coordinate of `v` in place into `(-q/2, q/2]`.
    #[inline]
    pub fn center_slice(self, v: &mut [i64]) {
        let half = self.0 / 2;
        for x in v.iter_mut() {
            if x.abs() > half {
                *x = self.center(*x as i128);
            }
        }
    }

    /// Returns true if at least one coordinate of `v` is nonzero modulo `q`.
    #[inline]
    pub fn is_nontrivial(self, v: &[i64]) -> bool {
        v.iter().any(|&x| x.rem_euclid(self.0) != 0)
    }
}

impl From<i64> for Modulus {
    #[inline]
    fn from(q: i64) -> Self {
        Self::new(q)
    }
}
