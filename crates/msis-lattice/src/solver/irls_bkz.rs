use std::time::Instant;

use msis_model::{FullVec, SisInstance};

use crate::bkz::{bkz_reduce, BkzParams};
use crate::gso::GsoState;

use super::{BestCandidate, SisSolver, SolveOutcome, SolveStats, SolverConfig};

/// Iteratively reweighted `l_2`-BKZ baseline (`IRLS-BKZ`) that penalizes spike coordinates
/// between BKZ passes by adjusting the diagonal metric `W = diag(w_j)`.
#[derive(Debug, Clone)]
pub struct IrlsBkzSolver {
    pub rounds: usize,
    pub p_exp: f64,
}

impl Default for IrlsBkzSolver {
    fn default() -> Self {
        Self {
            rounds: 4,
            p_exp: 4.0,
        }
    }
}

impl SisSolver for IrlsBkzSolver {
    fn name(&self) -> &str {
        "irls-bkz"
    }

    fn solve(&self, inst: &SisInstance, cfg: &SolverConfig) -> SolveOutcome {
        let t0 = Instant::now();
        let q = inst.modulus();
        let basis = inst.qary_lattice_basis(cfg.sub_m);
        let sub_m = basis.cols();
        let mut gso = GsoState::new(basis, None);

        let per_round_ms = (cfg.time_budget_ms / (self.rounds.max(1) as u64)).max(200);
        let mut total_svp = 0u64;
        let mut max_beta = 0usize;
        let mut best = BestCandidate::default();

        for round in 0..self.rounds.max(1) {
            let rep = bkz_reduce(
                &mut gso,
                &BkzParams {
                    delta: 0.99,
                    max_blocksize: cfg.max_blocksize,
                    max_tours_per_beta: 4,
                    max_enum_nodes: 1_500_000,
                    time_budget_ms: per_round_ms,
                    target_s: Some(inst.spec().bound.bound_r()),
                    q_modulus: Some(q.value()),
                },
            );
            total_svp += rep.svp_calls;
            max_beta = max_beta.max(rep.max_beta_reached);

            let mut spike_acc = vec![1.0f64; sub_m];
            let mut counted = 0usize;
            for row in gso.basis.row_iter() {
                let mut coords = vec![0i64; inst.spec().m()];
                coords[..sub_m].copy_from_slice(row);
                q.center_slice(&mut coords);
                if !q.is_nontrivial(&coords) {
                    continue;
                }
                let cand = FullVec::new(coords);
                let (vrep, sol) = inst.verify(&cand);
                if vrep.modular_ok {
                    if vrep.linf < best.best_linf
                        || (vrep.linf == best.best_linf && vrep.l2 < best.best_l2)
                    {
                        best.best_linf = vrep.linf;
                        best.best_l2 = vrep.l2;
                        best.best_vector = Some(cand.clone());
                    }
                    if best.verified.is_none() && sol.is_some() {
                        best.verified = sol;
                    }
                    if counted < 12 {
                        let s_scale = (inst.spec().bound.bound_r().max(1)) as f64;
                        for (j, &c) in cand.as_slice()[..sub_m].iter().enumerate() {
                            spike_acc[j] += ((c.abs() as f64) / s_scale).powf(self.p_exp - 2.0);
                        }
                        counted += 1;
                    }
                }
            }
            if best.verified.is_some() || round + 1 >= self.rounds {
                break;
            }
            let mean_w = spike_acc.iter().sum::<f64>() / (sub_m as f64);
            let weights: Vec<f64> = spike_acc
                .into_iter()
                .map(|w| (w / mean_w.max(1e-6)).clamp(0.25, 4.0))
                .collect();
            gso.set_weights(weights);
        }

        let q_plat = gso.q_plateau_len(q);
        SolveOutcome {
            solver: self.name().into(),
            verified: best.verified,
            best_vector: best.best_vector,
            best_linf: best.best_linf,
            best_l2: best.best_l2,
            stats: SolveStats {
                wall_ms: t0.elapsed().as_millis() as u64,
                svp_calls: total_svp,
                max_blocksize_used: max_beta,
                iterations: self.rounds as u64,
                q_plateau_len: Some(q_plat),
                notes: format!(
                    "rounds={}, p={:.1}, q_plateau={q_plat}",
                    self.rounds, self.p_exp
                ),
            },
        }
    }
}
