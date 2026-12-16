pub mod baselines;
pub mod geometry;
pub mod qbarrier;
pub mod registry;
pub mod split_sieve;

pub use baselines::{
    CostEstimator, CostMetric, DilithiumRandomizedModel, LatticeEstimatorModel, SecurityEstimate,
    C_SVP_QUANTUM_CL21,
};
pub use geometry::{
    delta_0, delta_bkz, f_ducas, f_zzq_conservative, iterated_trunc_tri_surv, l1_after_peel,
    p_cap_exact, p_cap_exact_log2, p_ok, p_z2_log2, theoretical_zshape_log2_profile, zshape_k1_l1,
    C_MEM_SIEVE, C_SVP_CLASSICAL, C_SVP_QUANTUM,
};
pub use qbarrier::{analyze_qbarrier, QBarrierReport};
pub use registry::{ComparisonRow, EstimatorRegistry};
pub use split_sieve::{SplitSieveEstimator, SplitSieveOperatingPoint};

#[cfg(test)]
mod tests {
    use msis_model::{load_preset, D4fModel, RamBudget, SieveSlack};

    use super::*;

    #[test]
    fn lemma_3_2_pok_and_lemma_4_1_pcap_exact() {
        // Lemma 3.2: p_ok(b, 1/8) for b = 2, 3, 4
        assert!((p_ok(2, 0.125) - 0.4375).abs() < 1e-12);
        assert!((p_ok(3, 0.125) - 0.609_375).abs() < 1e-12);
        assert!((p_ok(4, 0.125) - 0.75).abs() < 1e-12);
        assert_eq!(p_ok(8, 0.125), 1.0);

        // Lemma 4.1: exact spherical cap on S^{29} and S^{26} at tau = 0.25 (Table 10)
        assert!((p_cap_exact(0.25, 30) - 0.087_487).abs() < 1e-4);
        assert!((p_cap_exact(0.25, 27) - 0.099_737).abs() < 1e-4);
    }

    #[test]
    fn iterated_zone1_survival_matches_table_10() {
        let survs = iterated_trunc_tri_surv(1.0, 3, 400);
        assert!((survs[0] - 0.750).abs() < 0.002, "j=1: {}", survs[0]);
        assert!((survs[1] - 0.806).abs() < 0.003, "j=2: {}", survs[1]);
        assert!((survs[2] - 0.809).abs() < 0.003, "j=3: {}", survs[2]);
    }

    #[test]
    fn ducas_d4f_and_zshape_volume_invariants() {
        assert_eq!(f_ducas(619), 49);
        assert_eq!(f_ducas(892), 64);

        let (prof, q_plat, _) = theoretical_zshape_log2_profile(96, 176, 257, 16);
        assert_eq!(prof.len(), 176);
        let sum_log2: f64 = prof.iter().sum();
        let expected = 96.0 * (257.0_f64).log2();
        assert!((sum_log2 - expected).abs() < 1e-3);
        assert!(q_plat > 0);
    }

    #[test]
    fn qbarrier_diagnostics_match_table_3() {
        let fips = load_preset("fips204").unwrap();
        let suf44 = fips.iter().find(|s| s.id == "mldsa-44-suf").unwrap();
        let suf65 = fips.iter().find(|s| s.id == "mldsa-65-suf").unwrap();
        let suf87 = fips.iter().find(|s| s.id == "mldsa-87-suf").unwrap();

        let qb44 = analyze_qbarrier(&suf44.with_unified_bound());
        let qb65 = analyze_qbarrier(&suf65.with_unified_bound());
        let qb87 = analyze_qbarrier(&suf87.with_unified_bound());

        assert!(qb44.rho_4 < 0.30 && qb44.beta_q.unwrap() > 250);
        assert!(qb65.rho_2 > 3.8 && qb65.rho_4 < 0.65 && qb65.in_qbarrier_regime);
        assert!(qb65.beta_q.unwrap() > 600);
        assert!(qb87.rho_2 > 4.4 && qb87.rho_4 < 0.68 && qb87.in_qbarrier_regime);
        assert!(qb87.beta_q.unwrap() > 800);
    }

    #[test]
    fn regression_lock_mldsa87_suf_tables_5_and_7() {
        let fips = load_preset("fips204").unwrap();
        let suf87 = fips
            .into_iter()
            .find(|s| s.id == "mldsa-87-suf")
            .unwrap()
            .with_unified_bound();

        let le = LatticeEstimatorModel::new(SieveSlack::Nominal, false).evaluate(&suf87);
        let rand = DilithiumRandomizedModel::new(SieveSlack::Nominal, false).evaluate(&suf87);
        assert!(
            (le.core_svp_bits - 291.6).abs() < 0.5,
            "LE: {}",
            le.core_svp_bits
        );
        assert!(
            (rand.core_svp_bits - 253.9).abs() < 0.5,
            "Rand: {}",
            rand.core_svp_bits
        );

        let strict_pass = SplitSieveEstimator {
            slack: SieveSlack::Nominal,
            ram_budget: RamBudget::Strict,
            d4f: D4fModel::None,
            metric: CostMetric::ClassicalCoreSvp,
            passive_only: true,
            allow_rotations: false,
            use_rescaling: false,
            beta_range: Some((854, 862)),
        }
        .optimize(&suf87)
        .expect("Strict Passive feasible");
        assert!(
            (strict_pass.t_tot - 250.7).abs() < 0.5,
            "Strict Passive: {}",
            strict_pass.t_tot
        );

        let exp_d4f = SplitSieveEstimator {
            slack: SieveSlack::Nominal,
            ram_budget: RamBudget::DEFAULT_EXPANDED,
            d4f: D4fModel::StandardDucas18,
            metric: CostMetric::ClassicalCoreSvp,
            passive_only: false,
            allow_rotations: false,
            use_rescaling: false,
            beta_range: Some((860, 872)),
        }
        .optimize(&suf87)
        .expect("Expanded D4f feasible");
        assert!(
            (exp_d4f.t_tot - 235.2).abs() < 0.6,
            "Expanded D4f: {}",
            exp_d4f.t_tot
        );
    }

    #[test]
    fn registry_filtering_and_quantum_metric_work() {
        let fips = load_preset("fips204").unwrap();
        let suf87 = fips.into_iter().find(|s| s.id == "mldsa-87-suf").unwrap();

        let mut reg = EstimatorRegistry::standard(
            SieveSlack::Nominal,
            D4fModel::None,
            CostMetric::QuantumCoreSvp,
            false,
        );
        assert_eq!(reg.model_names().len(), 5);
        assert!(reg.retain_models(&["le-zgsa", "dilithium-rand"]).is_ok());
        assert_eq!(reg.model_names(), vec!["le-zgsa", "dilithium-rand"]);

        let row = reg.evaluate_target(&suf87);
        let q_le = row.estimates[0].as_ref().unwrap().core_svp_bits;
        let q_rand = row.estimates[1].as_ref().unwrap().core_svp_bits;
        // Quantum Core-SVP (0.265/0.292 ~= 0.9075x) must be strictly below classical (~291.6 / ~253.9)
        assert!(q_le < 270.0 && q_le > 250.0, "quantum LE: {q_le}");
        assert!(q_rand < 235.0 && q_rand > 220.0, "quantum rand: {q_rand}");
    }
}
