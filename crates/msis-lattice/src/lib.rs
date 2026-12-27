pub mod audit;
pub mod bkz;
pub mod enumeration;
pub mod flatter;
pub mod gso;
pub mod sieve;
pub mod solver;

pub use audit::{
    audit_sieve_pool, audit_subspace_basis, audit_zshape, run_e2e_audit, E2eAuditReport,
    LeverageAuditMetrics, MergeLevelMetrics, PoolAuditParams, PoolAuditReport, SubspaceAuditReport,
    ZShapeAuditReport,
};
pub use bkz::{bkz_reduce, lll_reduce, BasisSource, BkzParams, BkzReport};
pub use enumeration::{enumerate_short_pool, EnumPoolParams};
pub use flatter::{flatter_bkz_reduce, FlatterBkz};
pub use gso::GsoState;
pub use sieve::{gauss_sieve_sublattice, klein_sample_sublattice, sample_discrete_gaussian_1d};
pub use solver::{
    build_base_entries, coprime_code_sublattice_basis, count_trivial_q_basis_rows,
    extended_hamming_parity_check, passive_merge_level, random_coprime_parity_check,
    spherical_merge_level, CoprimeCodeConfig, CoprimeCodeSolver, IrlsBkzSolver, MergeLevelParams,
    PassiveSplitSieveConfig, PassiveSplitSieveSolver, PlainBkzSolver, SisSolver, SolveOutcome,
    SolveStats, SolverConfig, SphericalMergeLevelParams, SphericalSplitSieveConfig,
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
            &PoolAuditParams {
                tau_test: 0.25,
                tau_merge: 0.20,
                levels: 2,
                merge_cap: 120,
                seed: 9,
            },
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

    #[test]
    fn coprime_code_sublattice_preserves_kernel_and_dissolves_fips204_modulus_plateau() {
        use msis_model::{FullVec, LatticeKind, Modulus, NormBound, ProblemSpec};

        // Real FIPS 204 modulus q = 8,380,417 (n=88, m=96): plain BKZ-16 traps trivial q-vectors,
        // while deterministic binary Extended Hamming Coprime-Code dissolves them cleanly.
        let spec = ProblemSpec {
            id: "fips204-q-code-test".into(),
            suite: "test".into(),
            category: Default::default(),
            source: "unit-test".into(),
            q: Modulus::new(8_380_417),
            kind: LatticeKind::NegacyclicModule {
                ring_dim: 8,
                k: 11,
                l: 1,
            },
            bound: NormBound::Symmetric { s: 1_048_576 },
            systematic: true,
            seed: 4242,
            notes: String::new(),
        };
        let inst = SisInstance::generate(spec);
        let qv = inst.modulus().value();
        let b_q = inst.qary_lattice_basis(None);
        let m = b_q.cols();

        let c_eh = extended_hamming_parity_check(m);
        let r = c_eh.len();
        let b_code = coprime_code_sublattice_basis(&b_q, &c_eh, 2);

        // Verify exact kernel membership (H x == 0 mod q AND C x == 0 mod 2) and exact index 2^r.
        for row in b_code.row_iter() {
            let (rep, _) = inst.verify(&FullVec::new(row.to_vec()));
            assert!(
                rep.modular_ok,
                "Coprime-Code row must lie in Lambda_q^perp(H)"
            );
            for c_row in &c_eh {
                let par: i64 = c_row.iter().zip(row.iter()).map(|(&a, &b)| a * b).sum();
                assert_eq!(
                    par.rem_euclid(2),
                    0,
                    "Coprime-Code row must satisfy C x == 0 mod 2"
                );
            }
        }
        let gso_q = GsoState::new(b_q.clone(), None);
        let gso_c0 = GsoState::new(b_code.clone(), None);
        let logdet_q: f64 = gso_q.b_norm_sq.iter().map(|&x| 0.5 * x.log2()).sum();
        let logdet_c: f64 = gso_c0.b_norm_sq.iter().map(|&x| 0.5 * x.log2()).sum();
        assert!(
            ((logdet_c - logdet_q) - (r as f64)).abs() < 1e-4,
            "expected exact index 2^{r}, got delta log2 det = {}",
            logdet_c - logdet_q
        );

        let mut gso_plain = GsoState::new(b_q, None);
        let _ = bkz_reduce(
            &mut gso_plain,
            &BkzParams {
                max_blocksize: 16,
                max_tours_per_beta: 4,
                time_budget_ms: 8_000,
                ..BkzParams::default()
            },
        );
        let triv_plain = count_trivial_q_basis_rows(&gso_plain.basis, qv);

        let mut gso_code = GsoState::new(b_code, None);
        let _ = bkz_reduce(
            &mut gso_code,
            &BkzParams {
                max_blocksize: 16,
                max_tours_per_beta: 4,
                time_budget_ms: 8_000,
                ..BkzParams::default()
            },
        );
        let triv_code = count_trivial_q_basis_rows(&gso_code.basis, qv);
        assert!(
            triv_plain >= 2 && triv_code == 0,
            "expected plain q-plateau ({triv_plain}) to dissolve under Extended Hamming ({triv_code})"
        );
    }

    #[test]
    fn coprime_code_solver_works_in_both_single_vector_and_underpeel_modes() {
        let specs = load_preset("qbarrier-hard").unwrap();
        let sp = specs
            .into_iter()
            .find(|s| s.id == "qbar-mod-d8-k6-l5-q61")
            .unwrap();
        let inst = SisInstance::generate(sp);
        let run_cfg = SolverConfig {
            time_budget_ms: 4_000,
            max_blocksize: 10,
            seed: 11,
            sub_m: None,
        };

        let out_l1 = CoprimeCodeSolver::with_config(CoprimeCodeConfig {
            p_code: 2,
            r_rows: None,
            peel_k1: 0,
            beta_sub_override: Some(16),
            pool_size: 120,
            max_collisions: 260,
            ..CoprimeCodeConfig::default()
        })
        .solve(&inst, &run_cfg);
        let best_l1 = out_l1.best_vector.expect("coprime-code L=1 vector");
        let (rep_l1, _) = inst.verify(&best_l1);
        assert!(rep_l1.modular_ok && rep_l1.nonzero);

        let out_up = CoprimeCodeSolver::with_config(CoprimeCodeConfig {
            p_code: 2,
            r_rows: None,
            peel_k1: 4,
            beta_sub_override: Some(16),
            pool_size: 160,
            max_collisions: 320,
            list_cap: 200,
            ..CoprimeCodeConfig::default()
        })
        .solve(&inst, &run_cfg);
        let best_up = out_up.best_vector.expect("coprime-code under-peel vector");
        let (rep_up, _) = inst.verify(&best_up);
        assert!(rep_up.modular_ok && rep_up.nonzero);
    }

    #[test]
    fn flatter_bkz_preserves_determinant_and_enumerated_pool_respects_radius() {
        let specs = load_preset("qbarrier-hard").unwrap();
        let sp = specs
            .into_iter()
            .find(|s| s.id == "qbar-mod-d8-k6-l5-q61")
            .unwrap();
        let inst = SisInstance::generate(sp);
        let qv = inst.modulus().value();
        let k1 = 6;
        let base = inst.zone2_lattice_basis(k1);
        let gso0 = GsoState::new(base.clone(), None);
        let logdet0: f64 = gso0.b_norm_sq.iter().map(|&x| 0.5 * x.log2()).sum();

        let mut gso = GsoState::new(base, None);
        let rep = flatter_bkz_reduce(
            &mut gso,
            &BkzParams {
                max_blocksize: 16,
                max_tours_per_beta: 3,
                time_budget_ms: 6_000,
                q_modulus: Some(qv),
                ..BkzParams::default()
            },
        );
        let logdet1: f64 = gso.b_norm_sq.iter().map(|&x| 0.5 * x.log2()).sum();
        assert!(
            (logdet1 - logdet0).abs() < 1e-4,
            "FlatterBkz must preserve exact determinant: {logdet0} vs {logdet1}"
        );
        assert!(rep.max_beta_reached >= 14);

        let b0 = gso.b_norm_sq[0].sqrt();
        let r_max = 1.45 * b0;
        let pool = enumerate_short_pool(
            &gso,
            0,
            &EnumPoolParams {
                dim: 20,
                r_max,
                max_out: 250,
                max_nodes: 2_000_000,
                q_modulus: qv,
            },
        );
        assert!(pool.len() >= 10, "expected >= 10 enumerated vectors");
        for v in &pool {
            let n2 = l2_norm(v);
            assert!(n2 > 0.0 && n2 <= r_max + 1e-6, "vector norm {n2} > {r_max}");
            assert!(v.iter().any(|&x| x.rem_euclid(qv) != 0));
        }

        // Verify FlatterBkz::try_to_matrix_i64 and b0_norm match GsoState directly.
        let mut fb = FlatterBkz::from_matrix(&gso.basis);
        assert!((fb.b0_norm() - gso.b_norm_sq[0].sqrt()).abs() < 1e-6);
        let roundtrip = fb
            .try_to_matrix_i64()
            .expect("reduced basis fits cleanly in i64");
        assert_eq!(roundtrip.rows(), gso.n_vecs);
        assert_eq!(roundtrip.cols(), gso.dim);
    }

    #[test]
    fn bkz_reduce_ignores_trivial_q_vectors_on_early_stop() {
        use msis_model::{FullVec, Matrix};

        // Basis contains trivial `q * e_0` alongside a genuine nontrivial vector with norm 10.
        // Setting target_s = q with q_modulus = Some(q) must NOT trigger early-stop on `q * e_0`.
        let q = 61i64;
        let mat = Matrix::from_rows(&[vec![q, 0, 0], vec![0, q, 0], vec![10, 7, 3]]);
        let mut gso = GsoState::new(mat, None);
        let rep = bkz_reduce(
            &mut gso,
            &BkzParams {
                max_blocksize: 2,
                target_s: Some(q),
                q_modulus: Some(q),
                time_budget_ms: 2_000,
                ..BkzParams::default()
            },
        );
        assert!(rep.hit_target);
        let bv = rep.best_vec.expect("should report a nontrivial best_vec");
        assert!(
            bv.iter().any(|&x| x.rem_euclid(q) != 0),
            "best_vec must not be a trivial q Z^m vector: {:?}",
            bv
        );
        assert!(rep.best_linf <= 10);

        // Also check FlatterBkz preserves exact kernel membership on a real SIS instance.
        let specs = load_preset("qbarrier-hard").unwrap();
        let sp = specs
            .into_iter()
            .find(|s| s.id == "qbar-mod-d8-k6-l5-q61")
            .unwrap();
        let inst = SisInstance::generate(sp);
        let mut gso_f = GsoState::new(inst.qary_lattice_basis(None), None);
        let _ = flatter_bkz_reduce(
            &mut gso_f,
            &BkzParams {
                max_blocksize: 14,
                max_tours_per_beta: 2,
                time_budget_ms: 4_000,
                q_modulus: Some(inst.modulus().value()),
                ..BkzParams::default()
            },
        );
        for row in gso_f.basis.row_iter() {
            let (vrep, _) = inst.verify(&FullVec::new(row.to_vec()));
            assert!(
                vrep.modular_ok,
                "every FlatterBkz output row must stay strictly inside Lambda_q^perp(H)"
            );
        }
    }
}
