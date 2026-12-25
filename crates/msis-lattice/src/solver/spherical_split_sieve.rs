use std::collections::HashSet;
use std::time::Instant;

use msis_estimate::theoretical_zshape_log2_profile;
use msis_model::{dot_i64_f64, l2_norm, SisInstance, Zone2Vec};
use rand::SeedableRng;
use rand_chacha::ChaCha20Rng;

use crate::bkz::{bkz_reduce, BkzParams};
use crate::gso::GsoState;
use crate::sieve::gauss_sieve_sublattice;

use super::{
    build_base_entries, BestCandidate, SisSolver, SolveOutcome, SolveStats, SolverConfig,
    SplitSieveEntry,
};

/// Parameters for one intermediate level of Staggered Spherical Zone-1 Split-Sieve.
///
/// Filters accumulated Zone-1 residues `0..g_active` inside the Euclidean ball
/// `B_2^{g_active}(sqrt(r_sq_limit))` while pruning Zone-2 pairs by `|cos(v_i, v_j)| >= tau_ell`.
#[derive(Debug, Clone)]
pub struct SphericalMergeLevelParams {
    pub g_active: usize,
    pub r_sq_limit: f64,
    pub tau_ell: f64,
    pub target_out: usize,
}

/// Execute one intermediate level of Staggered Spherical Zone-1 merging deterministically
/// over canonical pairs `(i, j)` (`i < j`) with sign `sigma = sign(<v_i, v_j>)`.
pub fn spherical_merge_level(
    inst: &SisInstance,
    k1: usize,
    list_in: &[SplitSieveEntry],
    params: &SphericalMergeLevelParams,
) -> Vec<SplitSieveEntry> {
    let q = inst.modulus();
    let n = list_in.len();
    let mut out = Vec::with_capacity(params.target_out.min(8192));
    let mut seen: HashSet<Zone2Vec> = HashSet::new();

    'outer: for i in 0..n {
        let ei = &list_in[i];
        let ui = ei.u_z1.as_slice();
        let ni = ei.norm2;
        for ej in &list_in[(i + 1)..n] {
            let dot_v = dot_i64_f64(ei.v_z2.as_slice(), ej.v_z2.as_slice());
            let cos_abs = dot_v.abs() / (ni * ej.norm2);
            if cos_abs < params.tau_ell {
                continue;
            }
            let sigma: i64 = if dot_v >= 0.0 { 1 } else { -1 };
            let uj = ej.u_z1.as_slice();
            let mut sq = 0.0_f64;
            let mut ok = true;
            for r in 0..params.g_active {
                let d = q.center((ui[r] - sigma * uj[r]) as i128) as f64;
                sq += d * d;
                if sq > params.r_sq_limit {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            let diff: Vec<i64> = ei
                .v_z2
                .as_slice()
                .iter()
                .zip(ej.v_z2.as_slice().iter())
                .map(|(&x, &y)| x - sigma * y)
                .collect();
            let norm2 = l2_norm(&diff);
            if norm2 < 1e-6 {
                continue;
            }
            let v_z2 = Zone2Vec::from_canonical(diff);
            if !seen.insert(v_z2.clone()) {
                continue;
            }
            let u_z1 = inst.zone1_residue(&v_z2, k1);
            out.push(SplitSieveEntry { v_z2, u_z1, norm2 });
            if out.len() >= params.target_out {
                break 'outer;
            }
        }
    }
    out
}

/// Configuration for the concrete Staggered Spherical Zone-1 Split-Sieve solver.
#[derive(Debug, Clone)]
pub struct SphericalSplitSieveConfig {
    pub k1_override: Option<usize>,
    pub beta_sub_override: Option<usize>,
    pub pool_size: usize,
    pub max_collisions: usize,
    pub tau_z2: f64,
    pub list_cap: usize,
}

impl Default for SphericalSplitSieveConfig {
    fn default() -> Self {
        Self {
            k1_override: None,
            beta_sub_override: None,
            pool_size: 4200,
            max_collisions: 9500,
            tau_z2: 0.22,
            list_cap: 4200,
        }
    }
}

struct SphericalTreeSummary {
    best: BestCandidate,
    notes: String,
    iters: u64,
}

/// Concrete Staggered Spherical Zone-1 Split-Sieve solver.
///
/// Uses progressive Euclidean-ball Zone-1 filtering (`B_2^{G_l}(sigma_l sqrt(G_l))`)
/// across intermediate merge levels followed by exact hybrid final-level `l_infty` box
/// matching across all `k1` Zone-1 coordinates and exact 128-bit witness verification.
#[derive(Debug, Clone, Default)]
pub struct SphericalSplitSieveSolver {
    pub cfg: SphericalSplitSieveConfig,
}

impl SphericalSplitSieveSolver {
    pub fn with_config(cfg: SphericalSplitSieveConfig) -> Self {
        Self { cfg }
    }

    fn choose_k1(&self, inst: &SisInstance, beta_bkz: usize) -> usize {
        if let Some(k1) = self.cfg.k1_override {
            return k1.min(inst.spec().n().saturating_sub(1));
        }
        let n = inst.spec().n();
        let m = inst.spec().m();
        let q = inst.modulus();
        let (_, nat_qplat, _) = theoretical_zshape_log2_profile(n, m, q.value(), beta_bkz.max(2));
        let bits_per_coord = (q.as_f64() / (2.0 * inst.spec().bound.bound_r() as f64))
            .log2()
            .max(0.5);
        let pool_bits = (self.cfg.pool_size.max(16) as f64).log2();
        let max_tractable_k1 = ((1.5 * pool_bits) / bits_per_coord).floor() as usize;
        let desired = if nat_qplat > 0 {
            nat_qplat + 2
        } else {
            (n / 8).max(2)
        };
        desired.clamp(2, max_tractable_k1.clamp(4, n / 3))
    }

    fn final_box_scan(
        inst: &SisInstance,
        k1: usize,
        list_in: &[SplitSieveEntry],
        tau_z2: f64,
        best: &mut BestCandidate,
    ) -> (usize, usize) {
        let q = inst.modulus();
        let s_r = inst.spec().bound.bound_r();
        let n = list_in.len();
        let mut z1_hits = 0usize;
        let mut verified_hits = 0usize;

        for i in 0..n {
            let ei = &list_in[i];
            let ui = ei.u_z1.as_slice();
            let ni = ei.norm2;
            for ej in &list_in[(i + 1)..n] {
                let dot_v = dot_i64_f64(ei.v_z2.as_slice(), ej.v_z2.as_slice());
                let cos_abs = dot_v.abs() / (ni * ej.norm2);
                if cos_abs < tau_z2 {
                    continue;
                }
                let sigma: i64 = if dot_v >= 0.0 { 1 } else { -1 };
                let uj = ej.u_z1.as_slice();
                let mut z1_ok = true;
                for r in 0..k1 {
                    if q.center((ui[r] - sigma * uj[r]) as i128).abs() > s_r {
                        z1_ok = false;
                        break;
                    }
                }
                if !z1_ok {
                    continue;
                }
                z1_hits += 1;
                let diff: Vec<i64> = ei
                    .v_z2
                    .as_slice()
                    .iter()
                    .zip(ej.v_z2.as_slice().iter())
                    .map(|(&x, &y)| x - sigma * y)
                    .collect();
                let v_z2 = Zone2Vec::from_canonical(diff);
                let u_z1 = inst.zone1_residue(&v_z2, k1);
                let x = inst.lift_zone2(&v_z2, &u_z1);
                if !q.is_nontrivial(x.as_slice()) {
                    continue;
                }
                if best.inspect(inst, x, true) {
                    verified_hits += 1;
                }
            }
        }
        (z1_hits, verified_hits)
    }

    /// Run Staggered Spherical Zone-1 merging directly on an externally supplied Zone-2 sieve pool.
    pub fn solve_from_pool(
        &self,
        inst: &SisInstance,
        k1: usize,
        raw_pool: Vec<Vec<i64>>,
        backend_label: &str,
    ) -> Result<SolveOutcome, String> {
        let t0 = Instant::now();
        if !inst.spec().systematic {
            return Err("solve_from_pool requires a systematic H = [A | I_n] instance".into());
        }
        if k1 >= inst.spec().n() {
            return Err(format!(
                "peeled rows k1 ({k1}) must be < n ({})",
                inst.spec().n()
            ));
        }
        let expected_m2 = inst.spec().m() - k1;
        if raw_pool.is_empty() {
            return Err("external sieve pool is empty".into());
        }
        for (idx, v) in raw_pool.iter().enumerate() {
            if v.len() != expected_m2 {
                return Err(format!(
                    "pool vector {idx} has length {}, expected m - k1 = {expected_m2}",
                    v.len()
                ));
            }
        }
        let l0 = build_base_entries(inst, k1, raw_pool);
        let res = self.run_spherical_trees(inst, k1, &l0);
        let solver_name = if backend_label.is_empty() {
            "spherical-split-sieve-pool".into()
        } else {
            format!("spherical-split-sieve({backend_label})")
        };
        Ok(SolveOutcome {
            solver: solver_name,
            verified: res.best.verified,
            best_vector: res.best.best_vector,
            best_linf: res.best.best_linf,
            best_l2: res.best.best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: 0,
                max_blocksize_used: 0,
                iterations: res.iters,
                q_plateau_len: None,
                notes: format!("external_pool={backend_label}, {}", res.notes),
            },
        })
    }

    fn run_spherical_trees(
        &self,
        inst: &SisInstance,
        k1: usize,
        l0: &[SplitSieveEntry],
    ) -> SphericalTreeSummary {
        let q = inst.modulus();
        let qv = q.as_f64();
        let mut best = BestCandidate::default();

        for entry in l0 {
            let x = inst.lift_zone2(&entry.v_z2, &entry.u_z1);
            if !q.is_nontrivial(x.as_slice()) {
                continue;
            }
            best.inspect(inst, x, true);
        }
        if k1 == 0 {
            return SphericalTreeSummary {
                best,
                notes: format!("k1=0, |L0|={}", l0.len()),
                iters: l0.len() as u64,
            };
        }

        // Depth-2 staggered spherical tree: B_2^{g1}(0.175 q sqrt(g1)) -> final exact box on all k1.
        let g1_d2 = ((k1 * 3) / 5).max(1).min(k1);
        let d2_l1 = spherical_merge_level(
            inst,
            k1,
            l0,
            &SphericalMergeLevelParams {
                g_active: g1_d2,
                r_sq_limit: (g1_d2 as f64) * (0.175 * qv).powi(2),
                tau_ell: self.cfg.tau_z2,
                target_out: self.cfg.list_cap,
            },
        );
        let (d2_z1, d2_hits) = Self::final_box_scan(inst, k1, &d2_l1, self.cfg.tau_z2, &mut best);

        // Depth-3 staggered spherical tree when k1 >= 10: B_2^{g1}(0.185q) -> B_2^{g1+g2}(0.145q) -> final exact box.
        let mut d3_l1_len = 0usize;
        let mut d3_l2_len = 0usize;
        let mut d3_hits = 0usize;
        if k1 >= 10 {
            let g1 = ((k1 * 2) / 5).max(2);
            let g2 = (((k1 - g1) * 5) / 9).max(2).min(k1 - g1);
            let d3_l1 = spherical_merge_level(
                inst,
                k1,
                l0,
                &SphericalMergeLevelParams {
                    g_active: g1,
                    r_sq_limit: (g1 as f64) * (0.185 * qv).powi(2),
                    tau_ell: self.cfg.tau_z2,
                    target_out: self.cfg.list_cap,
                },
            );
            let d3_l2 = spherical_merge_level(
                inst,
                k1,
                &d3_l1,
                &SphericalMergeLevelParams {
                    g_active: g1 + g2,
                    r_sq_limit: ((g1 + g2) as f64) * (0.145 * qv).powi(2),
                    tau_ell: self.cfg.tau_z2,
                    target_out: self.cfg.list_cap,
                },
            );
            d3_l1_len = d3_l1.len();
            d3_l2_len = d3_l2.len();
            let (_, hits) = Self::final_box_scan(inst, k1, &d3_l2, self.cfg.tau_z2, &mut best);
            d3_hits = hits;
        }

        let iters = (l0.len() + d2_l1.len() + d3_l1_len + d3_l2_len) as u64;
        let notes = format!(
            "k1={k1}, |L0|={}, d2(|L1|={}, z1_hits={d2_z1}, hits={d2_hits}), d3(|L1|={d3_l1_len}, |L2|={d3_l2_len}, hits={d3_hits})",
            l0.len(),
            d2_l1.len(),
        );
        SphericalTreeSummary { best, notes, iters }
    }
}

impl SisSolver for SphericalSplitSieveSolver {
    fn name(&self) -> &str {
        "spherical-split-sieve"
    }

    fn solve(&self, inst: &SisInstance, cfg: &SolverConfig) -> SolveOutcome {
        let t0 = Instant::now();
        if !inst.spec().systematic || inst.spec().n() < 4 {
            return SolveOutcome {
                solver: self.name().into(),
                verified: None,
                best_vector: None,
                best_linf: i64::MAX,
                best_l2: f64::INFINITY,
                stats: SolveStats {
                    notes: "requires systematic H = [A | I_n] with n >= 4".into(),
                    ..SolveStats::default()
                },
            };
        }

        let q = inst.modulus();
        let beta_bkz = cfg.max_blocksize.clamp(2, 48);
        let k1 = self.choose_k1(inst, beta_bkz);
        let z2_basis = inst.zone2_lattice_basis(k1);
        let m2 = z2_basis.cols();
        let beta_sub = self
            .cfg
            .beta_sub_override
            .unwrap_or_else(|| ((m2 * 11) / 40).clamp(16, 44))
            .min(m2);

        let mut z2_gso = GsoState::new(z2_basis, None);
        let bkz_res = bkz_reduce(
            &mut z2_gso,
            &BkzParams {
                max_blocksize: beta_bkz,
                max_tours_per_beta: 5,
                delta: 0.99,
                time_budget_ms: cfg.time_budget_ms,
                target_s: None,
                ..BkzParams::default()
            },
        );
        let peeled_qplat = z2_gso.q_plateau_len(q);

        let mut rng = ChaCha20Rng::seed_from_u64(cfg.seed ^ 0x5912_5F1E);
        let raw_pool = gauss_sieve_sublattice(
            &z2_gso,
            0,
            beta_sub,
            self.cfg.pool_size,
            self.cfg.max_collisions,
            &mut rng,
        );
        let l0 = build_base_entries(inst, k1, raw_pool);
        let res = self.run_spherical_trees(inst, k1, &l0);

        SolveOutcome {
            solver: self.name().into(),
            verified: res.best.verified,
            best_vector: res.best.best_vector,
            best_linf: res.best.best_linf,
            best_l2: res.best.best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: bkz_res.svp_calls,
                max_blocksize_used: bkz_res.max_beta_reached,
                iterations: res.iters,
                q_plateau_len: Some(peeled_qplat),
                notes: format!("beta_sub={beta_sub}, {}", res.notes),
            },
        }
    }
}
