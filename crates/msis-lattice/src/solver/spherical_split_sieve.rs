use std::collections::HashSet;
use std::time::Instant;

use msis_estimate::theoretical_zshape_log2_profile;
use msis_model::{dot_i64_f64, l2_norm, SisInstance, Zone2Vec};
use rand::SeedableRng;
use rand_chacha::ChaCha20Rng;

use crate::bkz::{bkz_reduce, BkzParams};
use crate::gso::GsoState;
use crate::sieve::{enumerate_short_pool, gauss_sieve_sublattice, EnumPoolParams};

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

/// Platykurtic `L_4 / L_infty` shaping score favoring vectors that are both short in `l_2`
/// and free of coordinate spikes (higher `Pr[||u - v||_infty <= s]`).
#[inline]
fn l4_shape_score(v: &[i64]) -> f64 {
    let mut s2 = 0.0f64;
    let mut s4 = 0.0f64;
    let mut mx = 0i64;
    for &x in v {
        let a = x.abs();
        if a > mx {
            mx = a;
        }
        let f = a as f64;
        let f2 = f * f;
        s2 += f2;
        s4 += f2 * f2;
    }
    s2.sqrt() + 0.65 * s4.powf(0.25) + 0.40 * (mx as f64)
}

const MAX_FAST_Z1_COORDS: usize = 32;

#[derive(Clone)]
struct SignedZ1Entry {
    u: [i16; MAX_FAST_Z1_COORDS],
    v: Vec<i64>,
    norm_sq: f64,
}

fn expand_signed_z1(entries: &[SplitSieveEntry], k1: usize, q_val: i64) -> Vec<SignedZ1Entry> {
    debug_assert!(k1 <= MAX_FAST_Z1_COORDS && q_val <= i16::MAX as i64);
    let half = q_val / 2;
    let take_k = k1.min(MAX_FAST_Z1_COORDS);
    let mut out = Vec::with_capacity(entries.len() * 2);
    for e in entries {
        let mut u_pos = [0i16; MAX_FAST_Z1_COORDS];
        let mut u_neg = [0i16; MAX_FAST_Z1_COORDS];
        for (idx, &x) in e.u_z1.as_slice().iter().enumerate().take(take_k) {
            let r = x.rem_euclid(q_val);
            let cp = (if r > half { r - q_val } else { r }) as i16;
            u_pos[idx] = cp;
            let rn = (-i64::from(cp)).rem_euclid(q_val);
            u_neg[idx] = (if rn > half { rn - q_val } else { rn }) as i16;
        }
        let v_pos = e.v_z2.as_slice().to_vec();
        let v_neg: Vec<i64> = v_pos.iter().map(|&x| -x).collect();
        let nsq = e.norm2 * e.norm2;
        out.push(SignedZ1Entry {
            u: u_pos,
            v: v_pos,
            norm_sq: nsq,
        });
        out.push(SignedZ1Entry {
            u: u_neg,
            v: v_neg,
            norm_sq: nsq,
        });
    }
    out
}

struct BucketMergeCfg {
    k1: usize,
    coord_off: usize,
    active_end: usize,
    r_z1_sq: i64,
    r2_max_sq: f64,
    n_shifts: usize,
    target_out: usize,
}

fn bucketed_z1_spherical_merge(
    inst: &SisInstance,
    input: &[SignedZ1Entry],
    cfg: &BucketMergeCfg,
) -> Vec<SplitSieveEntry> {
    let q = inst.modulus();
    let q_val = q.value();
    if cfg.k1 == 0 || cfg.k1 > MAX_FAST_Z1_COORDS || q_val > i16::MAX as i64 {
        return Vec::new();
    }
    let q_i32 = q_val as i32;
    let half_q = (q_val / 2) as i32;
    let n_bins = 4usize;
    let kc = 4usize.min(cfg.active_end).max(1);
    let n_buckets = n_bins.pow(kc as u32);
    let mut seen: HashSet<Zone2Vec> = HashSet::with_capacity(cfg.target_out.min(65536));
    let mut out: Vec<SplitSieveEntry> = Vec::with_capacity(cfg.target_out.min(65536));
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); n_buckets];
    let mut shifts = vec![0i64; kc];

    'shifts: for s_idx in 0..cfg.n_shifts {
        for b in &mut buckets {
            b.clear();
        }
        for (c, slot) in shifts.iter_mut().enumerate() {
            *slot = (((s_idx as i64) * 79 + (c as i64) * 53 + (cfg.coord_off as i64) * 31 + 17)
                % q_val)
                .abs();
        }
        for (idx, e) in input.iter().enumerate() {
            let mut h = 0usize;
            for (c, &sh) in shifts.iter().enumerate() {
                let rc = (cfg.coord_off + c) % cfg.k1;
                let u_val = (i64::from(e.u[rc]) + sh).rem_euclid(q_val);
                let bin = ((u_val as usize) * n_bins / (q_val as usize)).min(n_bins - 1);
                h = h * n_bins + bin;
            }
            buckets[h].push(idx);
        }

        for bucket in &buckets {
            let blen = bucket.len();
            if blen < 2 {
                continue;
            }
            for bi in 0..blen {
                let ei = &input[bucket[bi]];
                let ui = &ei.u;
                for bj in (bi + 1)..blen {
                    let ej = &input[bucket[bj]];
                    let uj = &ej.u;
                    let mut sq: i64 = 0;
                    let mut z1_ok = true;
                    for r in 0..cfg.active_end {
                        let rc = (cfg.coord_off + r) % cfg.k1;
                        let d = i64::from(center_diff_mod_q(ui[rc], uj[rc], q_i32, half_q));
                        sq += d * d;
                        if sq > cfg.r_z1_sq {
                            z1_ok = false;
                            break;
                        }
                    }
                    if !z1_ok {
                        continue;
                    }
                    let dot_v = dot_i64_f64(&ei.v, &ej.v);
                    let diff_nsq = ei.norm_sq + ej.norm_sq - 2.0 * dot_v;
                    if diff_nsq < 1.0 || diff_nsq > cfg.r2_max_sq {
                        continue;
                    }
                    let diff: Vec<i64> =
                        ei.v.iter().zip(ej.v.iter()).map(|(&x, &y)| x - y).collect();
                    if !q.is_nontrivial(&diff) {
                        continue;
                    }
                    let v_z2 = Zone2Vec::from_canonical(diff);
                    if !seen.insert(v_z2.clone()) {
                        continue;
                    }
                    let u_z1 = inst.zone1_residue(&v_z2, cfg.k1);
                    out.push(SplitSieveEntry {
                        v_z2,
                        u_z1,
                        norm2: diff_nsq.sqrt(),
                    });
                    if out.len() >= cfg.target_out {
                        break 'shifts;
                    }
                }
            }
        }
    }
    out.sort_by(|a, b| {
        l4_shape_score(a.v_z2.as_slice()).total_cmp(&l4_shape_score(b.v_z2.as_slice()))
    });
    out
}

/// Centered modular difference `(a - b) mod q` in `i32`, overflow-free for all `q <= i16::MAX`.
#[inline]
pub(crate) fn center_diff_mod_q(a: i16, b: i16, q_val: i32, half_q: i32) -> i32 {
    let mut d = i32::from(a) - i32::from(b);
    if d > half_q {
        d -= q_val;
    } else if d < -half_q {
        d += q_val;
    }
    d
}

struct FinalScanCfg {
    k1: usize,
    coord_off: usize,
    key_start: usize,
    n_key_coords: usize,
    n_shifts: usize,
}

/// Shifted-grid bucketed Zone-1 box scanner (`|u_i - u_j| <= s_r` on all `k1` coords) with
/// unreduced-coords-first rejection, inline exact `l_infty` Zone-2 inspection, and early exit.
fn bucketed_final_box_scan(
    inst: &SisInstance,
    input: &[SignedZ1Entry],
    cfg: &FinalScanCfg,
    best: &mut BestCandidate,
) -> usize {
    let q = inst.modulus();
    let q_val = q.value();
    let k1 = cfg.k1;
    if k1 == 0 || k1 > MAX_FAST_Z1_COORDS || q_val > i16::MAX as i64 {
        return 0;
    }
    let q_i32 = q_val as i32;
    let half_q = (q_val / 2) as i32;
    let s_r = inst.spec().bound.bound_r();
    let s_i32 = s_r.min(i64::from(i32::MAX)) as i32;
    let kc = cfg
        .n_key_coords
        .min(k1.saturating_sub(cfg.key_start))
        .max(1);
    let n_buckets = 1usize << kc;
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); n_buckets];
    let mut shifts = vec![0i64; kc];
    let mut check_order = Vec::with_capacity(k1);
    for r in (cfg.key_start + kc)..k1 {
        check_order.push((cfg.coord_off + r) % k1);
    }
    for r in cfg.key_start..(cfg.key_start + kc) {
        check_order.push((cfg.coord_off + r) % k1);
    }
    for r in 0..cfg.key_start {
        check_order.push((cfg.coord_off + r) % k1);
    }

    let mut z1_hits = 0usize;
    for s_idx in 0..cfg.n_shifts {
        if best.verified.is_some() {
            break;
        }
        for b in &mut buckets {
            b.clear();
        }
        for (c, slot) in shifts.iter_mut().enumerate() {
            *slot = (((s_idx as i64) * 89 + (c as i64) * 47 + (cfg.coord_off as i64) * 37 + 29)
                % q_val)
                .abs();
        }
        for (idx, e) in input.iter().enumerate() {
            let mut h = 0usize;
            for (c, &sh) in shifts.iter().enumerate() {
                let rc = (cfg.coord_off + cfg.key_start + c) % k1;
                let u_val = (i64::from(e.u[rc]) + sh).rem_euclid(q_val);
                let bin = ((u_val as usize) * 2 / (q_val as usize)).min(1);
                h = (h << 1) | bin;
            }
            buckets[h].push(idx);
        }

        for bucket in &buckets {
            let blen = bucket.len();
            if blen < 2 {
                continue;
            }
            for bi in 0..blen {
                let ei = &input[bucket[bi]];
                let ui = &ei.u;
                for bj in (bi + 1)..blen {
                    let ej = &input[bucket[bj]];
                    let uj = &ej.u;
                    let mut z1_ok = true;
                    for &rc in &check_order {
                        if center_diff_mod_q(ui[rc], uj[rc], q_i32, half_q).abs() > s_i32 {
                            z1_ok = false;
                            break;
                        }
                    }
                    if !z1_ok {
                        continue;
                    }
                    let mut max_z2 = 0i64;
                    let mut any_nz = false;
                    for (&x, &y) in ei.v.iter().zip(ej.v.iter()) {
                        let d = (x - y).abs();
                        if d != 0 {
                            any_nz = true;
                        }
                        if d > max_z2 {
                            max_z2 = d;
                        }
                    }
                    if !any_nz {
                        continue;
                    }
                    z1_hits += 1;
                    if max_z2 <= s_r || max_z2 < best.best_linf {
                        let diff: Vec<i64> =
                            ei.v.iter().zip(ej.v.iter()).map(|(&x, &y)| x - y).collect();
                        if !q.is_nontrivial(&diff) {
                            continue;
                        }
                        let v_z2 = Zone2Vec::from_canonical(diff);
                        let u_z1 = inst.zone1_residue(&v_z2, k1);
                        let x = inst.lift_zone2(&v_z2, &u_z1);
                        if q.is_nontrivial(x.as_slice()) && best.inspect(inst, x, true) {
                            return z1_hits;
                        }
                    }
                }
            }
        }
    }
    z1_hits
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
        // High-blocksize pruned-enumeration regime (e.g. msis-q257-03 at beta >= 36):
        // peel far enough that b0 < q (dissolving the q-plateau naturally) while staying within
        // direct L=2 / depth-2 shifted-grid capacity.
        if beta_bkz >= 36 && n >= 112 && q.value() <= i16::MAX as i64 {
            let bits_per_coord = (q.as_f64() / (2.0 * inst.spec().bound.bound_r() as f64))
                .log2()
                .max(0.5);
            let target_k1 = (28.8 / bits_per_coord).floor() as usize;
            return target_k1.clamp(16, (n / 4).min(28));
        }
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
    /// High-blocksize pruned-enumeration + platykurtic `L_4` shaping + shifted-grid `L = 2` /
    /// depth-2 merge path using dimensionless modulus- and basis-scaled thresholds.
    fn solve_pruned_enum_regime(
        &self,
        inst: &SisInstance,
        z2_gso: &GsoState,
        k1: usize,
        beta_bkz: usize,
        peeled_qplat: usize,
    ) -> SphericalTreeSummary {
        let q = inst.modulus();
        let m2 = z2_gso.dim;
        let enum_dim = (beta_bkz + 12).min(56).min(m2);
        let start = peeled_qplat.min(m2.saturating_sub(enum_dim));
        let b0 = z2_gso.b_norm_sq[start].sqrt();
        let s_r = inst.spec().bound.bound_r();
        let spike_cap = s_r + (s_r / 25).max(2);
        let l1_spike_cap = s_r + (s_r / 8).max(6);

        // Seed enumeration radius from the exact Gaussian Heuristic of the `enum_dim`-dimensional
        // subblock (invariant to noisy single-vector `b_0` fluctuations) and expand adaptively
        // until the minimum shell holding >= 40,000 spike-free vectors is reached.
        let mean_log_bstar: f64 = z2_gso.b_norm_sq[start..(start + enum_dim)]
            .iter()
            .map(|&bs| 0.5 * bs.max(1e-12).ln())
            .sum::<f64>()
            / (enum_dim as f64);
        let gh_sub = ((enum_dim as f64) / (2.0 * std::f64::consts::PI * std::f64::consts::E))
            .sqrt()
            * mean_log_bstar.exp();
        let mut r_enum = (1.06 * gh_sub).max(1.15 * b0);
        let mut l0 = Vec::new();
        for _ in 0..16 {
            let raw_pool = enumerate_short_pool(
                z2_gso,
                start,
                &EnumPoolParams {
                    dim: enum_dim,
                    r_max: r_enum,
                    max_out: 150_000,
                    max_nodes: 900_000_000,
                    q_modulus: q.value(),
                },
            );
            l0 = build_base_entries(inst, k1, raw_pool);
            l0.retain(|e| e.v_z2.as_slice().iter().all(|&x| x.abs() <= spike_cap));
            if l0.len() >= 40_000 {
                break;
            }
            let step = if l0.len() < 15_000 { 1.025 } else { 1.012 };
            r_enum *= step;
        }
        l0.sort_by(|a, b| {
            l4_shape_score(a.v_z2.as_slice()).total_cmp(&l4_shape_score(b.v_z2.as_slice()))
        });
        let mean_r0 = if l0.is_empty() {
            b0
        } else {
            l0.iter().map(|e| e.norm2).sum::<f64>() / l0.len() as f64
        };

        let mut best = BestCandidate::default();
        for entry in &l0 {
            let x = inst.lift_zone2(&entry.v_z2, &entry.u_z1);
            if q.is_nontrivial(x.as_slice()) {
                best.inspect(inst, x, true);
            }
        }
        let s0 = expand_signed_z1(&l0, k1, q.value());
        let mut l2_hits = 0usize;
        for l2_off in [0usize, k1 / 4, k1 / 2, (3 * k1) / 4] {
            if best.verified.is_some() {
                break;
            }
            l2_hits += bucketed_final_box_scan(
                inst,
                &s0,
                &FinalScanCfg {
                    k1,
                    coord_off: l2_off,
                    key_start: 0,
                    n_key_coords: 8,
                    n_shifts: 32,
                },
                &mut best,
            );
        }

        let mut d2_hits = 0usize;
        let mut last_l1 = 0usize;
        if best.verified.is_none() {
            let g1 = ((k1 * 42) / 100).clamp(8, 11).min(k1);
            let z1_rms = (0.145 * q.as_f64()).max(1.0);
            let r_z1_sq = ((g1 as f64) * z1_rms * z1_rms).round() as i64;
            let r1_cap = 1.17 * mean_r0;
            for part in 0..8usize {
                if best.verified.is_some() {
                    break;
                }
                let off = (part * 3) % k1;
                let mut l1 = bucketed_z1_spherical_merge(
                    inst,
                    &s0,
                    &BucketMergeCfg {
                        k1,
                        coord_off: off,
                        active_end: g1,
                        r_z1_sq,
                        r2_max_sq: r1_cap * r1_cap,
                        n_shifts: 18,
                        target_out: 65_000,
                    },
                );
                l1.retain(|e| e.v_z2.as_slice().iter().all(|&x| x.abs() <= l1_spike_cap));
                l1.truncate(28_000);
                last_l1 = l1.len();
                let s1 = expand_signed_z1(&l1, k1, q.value());
                d2_hits += bucketed_final_box_scan(
                    inst,
                    &s1,
                    &FinalScanCfg {
                        k1,
                        coord_off: off,
                        key_start: g1,
                        n_key_coords: 7,
                        n_shifts: 28,
                    },
                    &mut best,
                );
            }
        }
        let notes = format!(
            "enum_dim={enum_dim}, k1={k1}, r_enum={r_enum:.1}, |L0|={}, meanR0={mean_r0:.1}, L2_dir(z1={l2_hits}), d2(|L1|={last_l1}, z1={d2_hits})",
            l0.len()
        );
        SphericalTreeSummary {
            best,
            notes,
            iters: (l0.len() + l2_hits + d2_hits) as u64,
        }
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

        let mut z2_gso = GsoState::new(z2_basis, None);
        let bkz_res = bkz_reduce(
            &mut z2_gso,
            &BkzParams {
                max_blocksize: beta_bkz,
                max_tours_per_beta: if beta_bkz >= 36 { 6 } else { 5 },
                delta: 0.99,
                max_enum_nodes: if beta_bkz >= 36 { 3_000_000 } else { 2_000_000 },
                time_budget_ms: cfg.time_budget_ms,
                target_s: None,
                q_modulus: Some(q.value()),
            },
        );
        let peeled_qplat = z2_gso.q_plateau_len(q);

        if beta_bkz >= 36
            && m2 >= 180
            && k1 > 0
            && k1 <= MAX_FAST_Z1_COORDS
            && q.value() <= i16::MAX as i64
        {
            let res = self.solve_pruned_enum_regime(inst, &z2_gso, k1, beta_bkz, peeled_qplat);
            return SolveOutcome {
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
                    notes: res.notes,
                },
            };
        }

        let beta_sub = self
            .cfg
            .beta_sub_override
            .unwrap_or_else(|| ((m2 * 11) / 40).clamp(16, 44))
            .min(m2);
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn center_diff_mod_q_and_z1_sq_handle_large_i16_moduli_without_overflow() {
        for q_val in [257i32, 12_289, 20_011, 32_749] {
            let half = q_val / 2;
            let pos = half as i16;
            let neg = (-half) as i16;

            // Worst-case opposite-sign centered endpoints previously overflowed i16 subtraction.
            let d = center_diff_mod_q(pos, neg, q_val, half);
            assert!(
                d.abs() <= half,
                "centered diff {d} out of range [-{half}, {half}] for q={q_val}"
            );
            let exact = (i64::from(pos) - i64::from(neg)).rem_euclid(i64::from(q_val));
            let expected = if exact > i64::from(half) {
                exact - i64::from(q_val)
            } else {
                exact
            };
            assert_eq!(i64::from(d), expected);

            // Confirm 32-coordinate squared Euclidean sum stays overflow-free in i64 (> i32::MAX).
            let mut sq = 0i64;
            for _ in 0..MAX_FAST_Z1_COORDS {
                let c = i64::from(center_diff_mod_q(pos, 0, q_val, half));
                sq = sq.checked_add(c * c).expect("i64 z1 sum must not overflow");
            }
            assert_eq!(
                sq,
                (MAX_FAST_Z1_COORDS as i64) * i64::from(half) * i64::from(half)
            );
        }
    }
}
