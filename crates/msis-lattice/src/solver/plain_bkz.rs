use std::time::Instant;

use msis_model::SisInstance;
use rand::SeedableRng;
use rand_chacha::ChaCha20Rng;

use crate::bkz::{bkz_reduce, BkzParams};
use crate::gso::GsoState;
use crate::sieve::gauss_sieve_sublattice;

use super::{BestCandidate, SisSolver, SolveOutcome, SolveStats, SolverConfig};

/// Plain `l_2` BKZ-`beta` + optional GaussSieve single-vector baseline (`L = 1`).
#[derive(Debug, Clone, Copy, Default)]
pub struct PlainBkzSolver {
    pub with_sieve_pool: usize,
}

impl SisSolver for PlainBkzSolver {
    fn name(&self) -> &str {
        if self.with_sieve_pool > 0 {
            "bkz-sieve"
        } else {
            "bkz-l2"
        }
    }

    fn solve(&self, inst: &SisInstance, cfg: &SolverConfig) -> SolveOutcome {
        let t0 = Instant::now();
        let q = inst.modulus();
        let basis = inst.qary_lattice_basis(cfg.sub_m);
        let sub_m = basis.cols();
        let mut gso = GsoState::new(basis, None);

        let bkz_rep = bkz_reduce(
            &mut gso,
            &BkzParams {
                delta: 0.99,
                max_blocksize: cfg.max_blocksize,
                max_tours_per_beta: 12,
                max_enum_nodes: 2_000_000,
                time_budget_ms: cfg.time_budget_ms,
                target_s: Some(inst.spec().bound.bound_r()),
                q_modulus: Some(q.value()),
            },
        );
        let q_plat = gso.q_plateau_len(q);

        let mut best = BestCandidate::default();
        for row in gso.basis.row_iter() {
            best.inspect_sub_slice(inst, row, sub_m, false);
        }
        if let Some(ref bv) = bkz_rep.best_vec {
            best.inspect_sub_slice(inst, bv, sub_m, false);
        }

        if self.with_sieve_pool > 0 && best.verified.is_none() {
            let beta_sub = (sub_m / 4).clamp(16, 36).min(sub_m);
            let start = q_plat.min(sub_m.saturating_sub(beta_sub));
            let end = (start + beta_sub).min(sub_m);
            let mut rng = ChaCha20Rng::seed_from_u64(cfg.seed ^ 0xB425_1E7E);
            let pool = gauss_sieve_sublattice(
                &gso,
                start,
                end,
                self.with_sieve_pool,
                self.with_sieve_pool * 2,
                &mut rng,
            );
            for v in &pool {
                best.inspect_sub_slice(inst, v, sub_m, false);
            }
        }

        SolveOutcome {
            solver: self.name().into(),
            verified: best.verified,
            best_vector: best.best_vector,
            best_linf: best.best_linf,
            best_l2: best.best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: bkz_rep.svp_calls,
                max_blocksize_used: bkz_rep.max_beta_reached,
                iterations: bkz_rep.tours,
                q_plateau_len: Some(q_plat),
                notes: format!("sub_m={sub_m}, q_plateau={q_plat}"),
            },
        }
    }
}
