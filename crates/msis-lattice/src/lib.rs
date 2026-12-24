pub mod audit;
pub mod bkz;
pub mod gso;
pub mod sieve;
pub mod solver;

pub use audit::{
    audit_sieve_pool, audit_subspace_basis, audit_zshape, run_e2e_audit, E2eAuditReport,
    LeverageAuditMetrics, MergeLevelMetrics, PoolAuditReport, SubspaceAuditReport,
    ZShapeAuditReport,
};
pub use bkz::{bkz_reduce, lll_reduce, BasisSource, BkzParams, BkzReport};
pub use gso::GsoState;
pub use sieve::{gauss_sieve_sublattice, klein_sample_sublattice, sample_discrete_gaussian_1d};
pub use solver::{
    build_base_entries, passive_merge_level, spherical_merge_level, IrlsBkzSolver,
    MergeLevelParams, PassiveSplitSieveConfig, PassiveSplitSieveSolver, PlainBkzSolver, SisSolver,
    SolveOutcome, SolveStats, SolverConfig, SphericalMergeLevelParams, SphericalSplitSieveConfig,
    SphericalSplitSieveSolver, SplitSieveEntry,
};

#[cfg(test)]
mod tests {
    use msis_model::{
        dot_i64_f64, l2_norm, load_preset, read_fplll_matrix, write_fplll_matrix, SisInstance,
    };
    use rand::SeedableRng;
    use rand_chacha::ChaCha20Rng;

    use super::*;

    #[test]
    fn gauss_sieve_satisfies_pairwise_reduction_and_kernel_membership() {
        let specs = load_preset("qbarrier-hard").unwrap();
        let sp = specs
            .into_iter()
            .find(|s| s.id == "qbar-mod-d8-k6-l5-q61")
            .unwrap();
        let inst = SisInstance::generate(sp);
        let k1 = 6;
        let mut gso = GsoState::new(inst.zone2_lattice_basis(k1), None);
        let _ = bkz_reduce(
            &mut gso,
            &BkzParams {
                max_blocksize: 10,
                max_tours_per_beta: 2,
                time_budget_ms: 4_000,
                ..BkzParams::default()
            },
        );
        let mut rng = ChaCha20Rng::seed_from_u64(12345);
        let pool = gauss_sieve_sublattice(&gso, 0, 16, 80, 300, &mut rng);
        assert!(
            pool.len() >= 30,
            "GaussSieve pool too small: {}",
            pool.len()
        );

        // Check pairwise GaussSieve invariant: |<u, v>| <= 0.5 * max(||u||^2, ||v||^2)
        for i in 0..pool.len() {
            let ni2 = dot_i64_f64(&pool[i], &pool[i]);
            assert!(ni2 > 0.0);
            for j in (i + 1)..pool.len() {
                let nj2 = dot_i64_f64(&pool[j], &pool[j]);
                let dot = dot_i64_f64(&pool[i], &pool[j]).abs();
                assert!(
                    dot <= 0.5 * ni2.max(nj2) + 1e-6,
                    "pairwise reduction violated at ({i}, {j})"
                );
            }
        }
    }

    #[test]
    fn leverage_scores_sum_to_beta_and_external_fplll_audit_roundtrip() {
        let specs = load_preset("qbarrier-hard").unwrap();
        let sp = specs
            .into_iter()
            .find(|s| s.id == "qbar-mod-d8-k6-l5-q61")
            .unwrap();
        let inst = SisInstance::generate(sp);
        let mut gso = GsoState::new(inst.zone2_lattice_basis(6), None);
        let _ = bkz_reduce(
            &mut gso,
            &BkzParams {
                max_blocksize: 10,
                max_tours_per_beta: 2,
                time_budget_ms: 4_000,
                ..BkzParams::default()
            },
        );

        let fplll = write_fplll_matrix(&gso.basis);
        let imported = read_fplll_matrix(&fplll).unwrap();
        let gso2 = GsoState::new(imported, None);

        let beta_sub = 16;
        let lev = gso2.leverage_scores(beta_sub);
        let sum_lev: f64 = lev.iter().sum();
        assert!(
            (sum_lev - beta_sub as f64).abs() < 1e-6,
            "sum of leverage scores {sum_lev} != {beta_sub}"
        );

        let report = audit_subspace_basis(&gso2, beta_sub, 120, 0.25, 0.20, 2, 99);
        assert!(report.base_d_eff > 10.0 && report.base_d_eff < 25.0);
        assert_eq!(report.levels.len(), 2);
        assert!(report.levels[0].mean_norm_ratio < 1.35);
    }

    #[test]
    fn passive_split_sieve_lifts_valid_zone1_bounded_kernel_vectors() {
        let specs = load_preset("qbarrier-hard").unwrap();
        let sp = specs
            .into_iter()
            .find(|s| s.id == "qbar-mod-d8-k6-l5-q61")
            .unwrap();
        let inst = SisInstance::generate(sp);
        let solver = PassiveSplitSieveSolver::with_config(PassiveSplitSieveConfig {
            k1_override: Some(6),
            beta_sub_override: Some(16),
            pool_size: 200,
            max_collisions: 400,
            shifts: (10, 20),
            list_caps: (300, 100),
            ..PassiveSplitSieveConfig::default()
        });
        let out = solver.solve(
            &inst,
            &SolverConfig {
                time_budget_ms: 4_000,
                max_blocksize: 10,
                seed: 7,
                sub_m: None,
            },
        );
        let best = out
            .best_vector
            .expect("should produce a valid lifted kernel vector");
        let (rep, _) = inst.verify(&best);
        assert!(rep.modular_ok && rep.nonzero);
        assert!(l2_norm(best.as_slice()) > 0.0);
    }

    #[test]
    fn external_pool_audit_and_solve_roundtrip() {
        let specs = load_preset("qbarrier-hard").unwrap();
        let sp = specs
            .into_iter()
            .find(|s| s.id == "qbar-mod-d8-k6-l5-q61")
            .unwrap();
        let inst = SisInstance::generate(sp);
        let k1 = 6;
        let mut gso = GsoState::new(inst.zone2_lattice_basis(k1), None);
        let _ = bkz_reduce(
            &mut gso,
            &BkzParams {
                max_blocksize: 10,
                max_tours_per_beta: 2,
                time_budget_ms: 4_000,
                ..BkzParams::default()
            },
        );
        let mut rng = ChaCha20Rng::seed_from_u64(54321);
        let pool = gauss_sieve_sublattice(&gso, 0, 16, 120, 260, &mut rng);

        let audit = audit_sieve_pool(
            &pool,
            "test-pool",
            Some(16),
            Some(&gso),
            0.25,
            0.20,
            2,
            120,
            9,
        )
        .expect("audit_sieve_pool succeeds");
        assert!(audit.base_d_eff > 8.0 && audit.base_d_eff < 28.0);
        assert_eq!(audit.levels.len(), 2);
        assert!(audit.leverage.is_some());

        let solver = PassiveSplitSieveSolver::with_config(PassiveSplitSieveConfig {
            k1_override: Some(k1),
            shifts: (10, 20),
            list_caps: (200, 80),
            ..PassiveSplitSieveConfig::default()
        });
        let outcome = solver
            .solve_from_pool(&inst, k1, pool, 9, "test-pool")
            .expect("solve_from_pool succeeds");
        let best = outcome
            .best_vector
            .expect("solve_from_pool returns lifted kernel vector");
        let (rep, _) = inst.verify(&best);
        assert!(rep.modular_ok && rep.nonzero);
    }

    #[test]
    fn spherical_split_sieve_lifts_valid_zone1_bounded_kernel_vectors() {
        let specs = load_preset("qbarrier-hard").unwrap();
        let sp = specs
            .into_iter()
            .find(|s| s.id == "qbar-mod-d8-k6-l5-q61")
            .unwrap();
        let inst = SisInstance::generate(sp);
        let solver = SphericalSplitSieveSolver::with_config(SphericalSplitSieveConfig {
            k1_override: Some(6),
            beta_sub_override: Some(16),
            pool_size: 200,
            max_collisions: 400,
            tau_z2: 0.22,
            list_cap: 300,
        });
        let out = solver.solve(
            &inst,
            &SolverConfig {
                time_budget_ms: 4_000,
                max_blocksize: 10,
                seed: 7,
                sub_m: None,
            },
        );
        let best = out
            .best_vector
            .expect("spherical solver should produce a valid lifted kernel vector");
        let (rep, _) = inst.verify(&best);
        assert!(rep.modular_ok && rep.nonzero);
        assert!(l2_norm(best.as_slice()) > 0.0);
    }
}
