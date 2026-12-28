pub mod baselines;
pub mod coprime_code;
pub mod geometry;
pub mod qbarrier;
pub mod registry;
pub mod spherical_split_sieve;
pub mod split_sieve;

pub use baselines::{
    log2_sum, log2_sum3, quantum_bbht_lsh_level_log2, quantum_final_grover_log2, CostEstimator,
    CostMetric, DilithiumRandomizedModel, LatticeEstimatorModel, SecurityEstimate,
    C_SVP_QUANTUM_CL21, MATZOV22_C_PROG, MATZOV22_SIEVE_GATE_OFFSET,
};
pub use coprime_code::{
    coprime_code_overhead, smooth_l1_with_code, CoprimeCodeParams,
    CoprimeCodeSingleVectorEstimator, CoprimeCodeSingleVectorOperatingPoint,
    CoprimeCodeSplitSieveEstimator, CoprimeCodeSplitSieveOperatingPoint,
};
pub use geometry::{
    d4f_dimensions, d4f_gh_ratio, delta_0, delta_bkz, exact_sphere_box_rate, f_ducas,
    f_zzq_conservative, iterated_trunc_tri_surv, l1_after_peel, p_cap_exact, p_cap_exact_log2,
    p_cap_fast_log2, p_ok, p_z2_log2, quenched_torus_kkt_curve, theoretical_zshape_log2_profile,
    torus_s2g_fubini_lq_per_coord, zshape_k1_l1, TorusBallRate, TorusBallTable, C_MEM_SIEVE,
    C_SVP_CLASSICAL, C_SVP_QUANTUM, KKT_LAMBDAS,
};
pub use qbarrier::{analyze_qbarrier, QBarrierReport};
pub use registry::{ComparisonRow, EstimatorRegistry};
pub use spherical_split_sieve::{SphericalSplitSieveEstimator, SphericalSplitSieveOperatingPoint};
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
        assert_eq!(reg.model_names().len(), 10);
        assert!(reg.model_names().contains(&"split-spherical-strict"));
        assert!(reg.model_names().contains(&"split-spherical-expanded"));
        assert!(reg.model_names().contains(&"code-l1"));
        assert!(reg.model_names().contains(&"code-split-strict"));
        assert!(reg.model_names().contains(&"code-split-expanded"));
        assert!(reg.retain_models(&["le-zgsa", "dilithium-rand"]).is_ok());
        assert_eq!(reg.model_names(), vec!["le-zgsa", "dilithium-rand"]);

        let row = reg.evaluate_target(&suf87);
        let q_le = row.estimates[0].as_ref().unwrap().core_svp_bits;
        let q_rand = row.estimates[1].as_ref().unwrap().core_svp_bits;
        // Quantum Core-SVP (0.265/0.292 ~= 0.9075x) must be strictly below classical (~291.6 / ~253.9)
        assert!(q_le < 270.0 && q_le > 250.0, "quantum LE: {q_le}");
        assert!(q_rand < 235.0 && q_rand > 220.0, "quantum rand: {q_rand}");
    }

    #[test]
    fn exact_sphere_box_and_torus_embedding_invariants() {
        // Saddlepoint sphere-box rate must be strictly volume-conserving and match MC at alpha = 2.8, 3.0.
        let (r28, c28) = exact_sphere_box_rate(2.8);
        let p200_28 = 200.0 * r28 + c28;
        assert!(
            (p200_28 - (-1.546)).abs() < 0.03,
            "sphere-box(200, 2.8): {p200_28}"
        );
        let (r20, _) = exact_sphere_box_rate(2.0);
        // Volume conservation: Vol(B_2^d(sqrt(d)) cap [-alpha, alpha]^d) <= (2*alpha)^d
        // => r(alpha) <= log2(2*alpha) - 0.5*log2(2*pi*e)
        let vol_cap_20 =
            (4.0_f64).log2() - 0.5 * (2.0 * std::f64::consts::PI * std::f64::consts::E).log2();
        assert!(
            r20 <= vol_cap_20 + 1e-6,
            "volume conservation violated: {r20} > {vol_cap_20}"
        );

        // Torus-to-Sphere phase embedding cosine must be strictly decreasing with sigma/q.
        let tab = TorusBallTable::global();
        let tr_tight = tab.lookup(0.08);
        let tr_wide = tab.lookup(0.16);
        assert!(tr_tight.rate < tr_wide.rate && tr_wide.rate < 0.0);
        assert!(tr_tight.tau_torus > tr_wide.tau_torus && tr_wide.tau_torus > 0.5);

        // p_cap_fast_log2 agrees closely with exact Simpson p_cap_exact_log2.
        let fast = p_cap_fast_log2(0.24, 600);
        let exact = p_cap_exact_log2(0.24, 600);
        assert!((fast - exact).abs() < 0.15, "fast={fast} vs exact={exact}");
    }

    #[test]
    fn spherical_split_sieve_beats_box_on_mldsa87_suf_and_threshold_q4() {
        let fips = load_preset("fips204").unwrap();
        let suf87 = fips
            .into_iter()
            .find(|s| s.id == "mldsa-87-suf")
            .unwrap()
            .with_unified_bound();

        let sph_exp = SphericalSplitSieveEstimator {
            slack: SieveSlack::Nominal,
            ram_budget: SphericalSplitSieveEstimator::DEFAULT_EXPANDED_BUDGET,
            d4f: D4fModel::None,
            metric: CostMetric::ClassicalCoreSvp,
            use_rescaling: false,
            beta_range: Some((822, 836)),
        }
        .optimize(&suf87)
        .expect("Spherical Exp feasible on ML-DSA-87 SUF");
        assert!(
            sph_exp.t_tot < 244.5 && sph_exp.t_tot > 241.5,
            "ML-DSA-87 SUF Spherical Exp (Quenched Torus-Ball): {}",
            sph_exp.t_tot
        );

        let sph_d4f = SphericalSplitSieveEstimator {
            slack: SieveSlack::Nominal,
            ram_budget: SphericalSplitSieveEstimator::DEFAULT_EXPANDED_BUDGET,
            d4f: D4fModel::StandardDucas18,
            metric: CostMetric::ClassicalCoreSvp,
            use_rescaling: false,
            beta_range: Some((848, 862)),
        }
        .optimize(&suf87)
        .expect("Spherical StdD4f feasible on ML-DSA-87 SUF");
        assert!(
            sph_d4f.t_tot < 233.8 && sph_d4f.t_tot > 231.0,
            "ML-DSA-87 SUF Spherical StdD4f (Quenched Torus-Ball): {}",
            sph_d4f.t_tot
        );

        let thresh = load_preset("threshold-mldsa").unwrap();
        let t87_q4 = thresh
            .into_iter()
            .find(|s| s.id == "thresh-mldsa-87-q4")
            .unwrap()
            .with_unified_bound();
        let sph_q4 = SphericalSplitSieveEstimator {
            slack: SieveSlack::Nominal,
            ram_budget: RamBudget::Strict,
            d4f: D4fModel::None,
            metric: CostMetric::ClassicalCoreSvp,
            use_rescaling: false,
            beta_range: Some((694, 712)),
        }
        .optimize(&t87_q4)
        .expect("Spherical Strict feasible on Thresh-87 q/4");
        assert!(
            sph_q4.t_tot < 208.5 && sph_q4.t_tot > 204.5,
            "Thresh-87 q/4 Spherical Strict (Quenched Torus-Ball): {}",
            sph_q4.t_tot
        );
    }

    #[test]
    fn quenched_torus_ball_carving_dominates_fubini_and_box_empirically() {
        let tab = TorusBallTable::global();

        // 1. Strict KKT dominance of Quenched Torus-Ball Carving over Fubini S^{2g-1} BDGL
        //    across every economically optimal KKT slope lambda < 1.0 (minimal objective -lp + lam * lq).
        for &sig in &[0.06_f64, 0.08, 0.12] {
            let q_curve = tab.quenched_ball_kkt(sig);
            let f_curve = tab.fubini_s2g_kkt(sig);
            for (li, &lam) in KKT_LAMBDAS.iter().enumerate() {
                if !(0.04..=0.95).contains(&lam) {
                    continue;
                }
                let obj_q = -q_curve[li].1 + lam * q_curve[li].0;
                let obj_f = -f_curve[li].1 + lam * f_curve[li].0;
                assert!(
                    obj_q <= obj_f + 1e-3,
                    "Quenched failed to beat Fubini at sig={sig}, lam={lam}: {obj_q:.4} > {obj_f:.4}"
                );
            }
        }

        // 2. Final-level exact box (q/4 and q/8): Quenched Torus-Ball Carving strictly beats
        //    1D shifted B-bin box hashing at lam = 0.34, 0.50, 0.72!
        for &(rho_r, b_box) in &[(0.25_f64, 2.0_f64), (0.125_f64, 4.0_f64)] {
            let q_box = quenched_torus_kkt_curve(true, rho_r);
            let lq_1d = -b_box.log2();
            let lp_1d = (1.0 - 0.5 * b_box * rho_r).log2();
            for (li, &lam) in KKT_LAMBDAS.iter().enumerate() {
                if !(0.30..=0.80).contains(&lam) {
                    continue;
                }
                let obj_q = -q_box[li].1 + lam * q_box[li].0;
                let obj_1d = -lp_1d + lam * lq_1d;
                assert!(
                    obj_q < obj_1d - 0.05,
                    "Quenched box failed to beat 1D box at rho={rho_r}, lam={lam}: {obj_q:.4} vs {obj_1d:.4}"
                );
            }
        }

        // 3. Direct deterministic Monte Carlo verification on real FIPS 204 modulus q = 8,380,417:
        //    Verify Torus-Ball Carving (g=20, R=0.185) strictly beats optimal 1D shifted B-bin box
        //    (B=4, rho = log2(4/3)/log2(4) = 0.2075) on the exact ML-DSA SUF box |x - y|_q <= q/8!
        let q_mod = 8_380_417_i64;
        let s_r = q_mod / 8;
        let g = 20usize;
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next_u64 = || -> u64 {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_f491_4f6c_dd1d)
        };
        // Fixed typical close pair difference Z_i in [-s_r, s_r] / q
        let z_close: Vec<f64> = (0..g)
            .map(|_| {
                let span = (2 * s_r + 1) as u64;
                let v = (next_u64() % span) as i64 - s_r;
                (v as f64) / (q_mod as f64)
            })
            .collect();

        let n_trials = 80_000usize;
        let r2_thresh = 0.205_f64 * 0.205;
        let mut cnt_rand = 0usize;
        let mut cnt_joint = 0usize;
        for _ in 0..n_trials {
            let mut d0 = 0.0_f64;
            let mut d1 = 0.0_f64;
            for &z in &z_close {
                let w_int = (next_u64() % (q_mod as u64)) as i64 - q_mod / 2;
                let w = (w_int as f64) / (q_mod as f64);
                d0 += w * w;
                let mut dz = (w - z).rem_euclid(1.0);
                if dz > 0.5 {
                    dz -= 1.0;
                }
                d1 += dz * dz;
            }
            d0 /= g as f64;
            d1 /= g as f64;
            if d0 <= r2_thresh {
                cnt_rand += 1;
                if d1 <= r2_thresh {
                    cnt_joint += 1;
                }
            }
        }
        let p_rand = (cnt_rand as f64) / (n_trials as f64);
        let p_cond = (cnt_joint as f64) / (cnt_rand.max(1) as f64);
        let rho_emp = (-p_cond.log2()) / (-p_rand.log2());
        assert!(
            cnt_rand > 150 && rho_emp < 0.17,
            "Empirical Torus-Ball Carving failed to beat 1D box (0.2075): p_rand={p_rand:.5}, p_cond={p_cond:.4}, rho={rho_emp:.3}"
        );
    }

    #[test]
    fn torus_s2g_fubini_collision_invariants() {
        // Small-u regime: Fubini collision exponent agrees with naive log2(1 - u) to < 1e-3.
        let u_small = 0.09_f64; // alpha = 0.30
        let lq_small = torus_s2g_fubini_lq_per_coord(u_small);
        assert!(
            (lq_small - (1.0 - u_small).log2()).abs() < 1e-3,
            "small-u mismatch: {lq_small} vs {}",
            (1.0 - u_small).log2()
        );

        // Deep-u regime: Fubini collision exponent is strictly above (less negative than)
        // naive log2(1 - u) because Phi_1(T^g) is a g-dimensional submanifold of S^{2g - 1}.
        let u_85 = 0.85_f64 * 0.85;
        let gap_85 = torus_s2g_fubini_lq_per_coord(u_85) - (1.0 - u_85).log2();
        assert!(
            (gap_85 - 0.194).abs() < 0.01,
            "alpha=0.85 Fubini gap={gap_85:.4}"
        );

        let u_91 = 0.91_f64 * 0.91;
        let gap_91 = torus_s2g_fubini_lq_per_coord(u_91) - (1.0 - u_91).log2();
        assert!(
            (gap_91 - 0.429).abs() < 0.01,
            "alpha=0.91 Fubini gap={gap_91:.4}"
        );

        // Monotonicity: lq_fubini(u) >= log2(1 - u) and decreasing in u.
        let mut prev = 0.0_f64;
        for i in 1..20 {
            let u = 0.045 * (i as f64);
            let lq = torus_s2g_fubini_lq_per_coord(u);
            assert!(lq >= (1.0 - u).log2() - 1e-9 && lq <= prev + 1e-9);
            prev = lq;
        }
    }

    #[test]
    fn coprime_code_rankin_invariants_and_standings_checks() {
        // Two-condition Rankin threshold: p' > target_ratio and r log2 p' >= max(gv, Delta_area + 4).
        let c0 = coprime_code_overhead(2816, 1.0, 600);
        assert_eq!(c0.r_rows, 0);
        assert_eq!(c0.overhead_bits, 0.0);

        let c_mid = coprime_code_overhead(2816, 2.5, 600);
        assert!(c_mid.p_code >= 3);
        assert!(c_mid.overhead_bits >= c_mid.gv_bits - 1e-9);
        assert!(c_mid.overhead_bits >= c_mid.rankin_delta_area + 4.0 - 1e-9);

        // Large-ratio (> 5.0) Jacobi-theta Markov branch must be finite and monotonic.
        let c_hi = coprime_code_overhead(3840, 6.2, 850);
        assert!(c_hi.p_code >= 7);
        assert!(c_hi.overhead_bits.is_finite() && c_hi.overhead_bits > c_mid.overhead_bits);

        // Constructive L=1 realization of dilithium-rand on ML-DSA-65 SUF (Zero-D4f):
        let fips = load_preset("fips204").unwrap();
        let suf65 = fips
            .iter()
            .find(|s| s.id == "mldsa-65-suf")
            .unwrap()
            .with_unified_bound();
        let rand65 = DilithiumRandomizedModel::new(SieveSlack::Nominal, false).evaluate(&suf65);
        let code_l1 = CoprimeCodeSingleVectorEstimator::default()
            .optimize(&suf65)
            .expect("Coprime-Code L=1 feasible on ML-DSA-65 SUF");
        assert!(
            code_l1.t_tot < rand65.core_svp_bits + 2.0 && code_l1.t_tot >= rand65.core_svp_bits,
            "ML-DSA-65 SUF code-l1={} vs rand={}",
            code_l1.t_tot,
            rand65.core_svp_bits
        );

        // Coprime-Code Under-Peeling Strict-RAM beats Expanded-RAM Spherical on Thresh-65 q/4!
        let thresh = load_preset("threshold-mldsa").unwrap();
        let t65_q4 = thresh
            .into_iter()
            .find(|s| s.id == "thresh-mldsa-65-q4")
            .unwrap()
            .with_unified_bound();
        let code_q4 = CoprimeCodeSplitSieveEstimator {
            ram_budget: RamBudget::Strict,
            d4f: D4fModel::None,
            beta_range: Some((484, 502)),
            ..Default::default()
        }
        .optimize(&t65_q4)
        .expect("Code Split Strict feasible on Thresh-65 q/4");
        assert!(
            code_q4.t_tot < 144.8 && code_q4.t_tot > 142.0,
            "Thresh-65 q/4 Code Split Strict: {}",
            code_q4.t_tot
        );
        assert!(
            code_q4.k1 < code_q4.k1_nat && code_q4.code.r_rows > 0,
            "Expected genuine under-peeling: k1={} vs nat={}",
            code_q4.k1,
            code_q4.k1_nat
        );
    }

    #[test]
    fn matzov22_concrete_gates_calibration_and_invariants() {
        // 1. CLI metric aliases parse cleanly.
        for alias in ["matzov22", "matzov", "gates", "concrete-gates"] {
            assert_eq!(
                alias.parse::<CostMetric>().unwrap(),
                CostMetric::Matzov22Gates
            );
        }
        assert!(CostMetric::Matzov22Gates.is_concrete_gates());
        assert!(!CostMetric::ClassicalCoreSvp.is_concrete_gates());

        // 2. Kyber / ML-KEM primal uSVP gate calibration against RC.MATZOV (143.8 / 205.4 / 276.0).
        let k512 = CostMetric::Matzov22Gates.bkz_cost_log2(413, f_ducas(413), 1015);
        let k768 = CostMetric::Matzov22Gates.bkz_cost_log2(635, f_ducas(635), 1480);
        let k1024 = CostMetric::Matzov22Gates.bkz_cost_log2(889, f_ducas(889), 2000);
        assert!((k512 - 143.8).abs() < 1.5, "Kyber-512 gates={k512:.2}");
        assert!((k768 - 205.4).abs() < 1.5, "Kyber-768 gates={k768:.2}");
        assert!((k1024 - 276.0).abs() < 1.5, "Kyber-1024 gates={k1024:.2}");

        // 3. End-to-end ML-DSA-87 SUF concrete gates (Physical Slack √(4/3)):
        //    - Gate cost strictly exceeds Classical Core-SVP (by BKZ tours + 22.4 offset - D4f).
        //    - Coprime-Code Split-Sieve strictly dominates or equals Coprime-Code L=1 and LE (ZGSA).
        //    - Stage-2 oversized head sieve (f_sieve < f_bkz) is actively exploited.
        let fips = load_preset("fips204").unwrap();
        let suf87 = fips
            .into_iter()
            .find(|s| s.id == "mldsa-87-suf")
            .unwrap()
            .with_unified_bound();

        let le_gates = LatticeEstimatorModel::new(SieveSlack::Physical, false)
            .with_metric(CostMetric::Matzov22Gates)
            .evaluate(&suf87);
        let le_core = LatticeEstimatorModel::new(SieveSlack::Physical, false).evaluate(&suf87);
        assert!(
            le_gates.core_svp_bits > le_core.core_svp_bits + 8.0,
            "LE gates ({:.1}) should exceed LE Core-SVP ({:.1})",
            le_gates.core_svp_bits,
            le_core.core_svp_bits
        );

        let code_l1 = CoprimeCodeSingleVectorEstimator {
            slack: SieveSlack::Physical,
            d4f: D4fModel::StandardDucas18,
            metric: CostMetric::Matzov22Gates,
            use_rescaling: false,
            beta_range: None,
        }
        .optimize(&suf87)
        .expect("code-l1 gates feasible");
        assert!(
            code_l1.beta_sieve > code_l1.beta - code_l1.f_bkz,
            "Expected oversized single-shot Stage-2 sieve (beta_s={} > beta-f_bkz={})",
            code_l1.beta_sieve,
            code_l1.beta - code_l1.f_bkz
        );

        let sph_exp = SphericalSplitSieveEstimator {
            slack: SieveSlack::Physical,
            ram_budget: SphericalSplitSieveEstimator::DEFAULT_EXPANDED_BUDGET,
            d4f: D4fModel::StandardDucas18,
            metric: CostMetric::Matzov22Gates,
            use_rescaling: false,
            beta_range: Some((860, 895)),
        }
        .optimize(&suf87)
        .expect("Spherical Exp gates feasible");
        assert!(
            sph_exp.t_tot < code_l1.t_tot && sph_exp.t_tot < le_gates.core_svp_bits - 30.0,
            "Spherical Exp gates ({:.1}) vs code-l1 ({:.1}) vs LE ({:.1})",
            sph_exp.t_tot,
            code_l1.t_tot,
            le_gates.core_svp_bits
        );
    }

    #[test]
    fn quantum_bbht_lsh_and_final_grover_invariants() {
        // 1. Exact recovery of Laarhoven (2015) 0.265307*beta on standard BDGL16 sieving (tau = 0.5).
        let m = C_MEM_SIEVE;
        let c = 4.0 / 3.0;
        let mut best_q = f64::INFINITY;
        for i in 1..7499 {
            let u = (i as f64) / 10_000.0;
            if 1.0 - c * u <= 0.0 {
                break;
            }
            let lq = 0.5 * (1.0 - u).log2();
            let lp = 0.5 * ((1.0 - c * u) / (1.0 - u)).log2();
            let t = quantum_bbht_lsh_level_log2(m, m, m, 2.0 * m + lq, lp);
            if t < best_q {
                best_q = t;
            }
        }
        assert!(
            (best_q - 0.265_307).abs() < 2e-4,
            "Laarhoven quantum BDGL16 recovery failed: {best_q:.6}"
        );

        // 2. Final-level direct Grover: bounded by log_m_in, infeasible when log_avail < log_m_out.
        assert!(quantum_final_grover_log2(170.0, 0.0, 180.0, 185.0) >= 1e8);
        let fg_tight = quantum_final_grover_log2(170.0, 0.0, 185.0, 185.0);
        let fg_surplus = quantum_final_grover_log2(170.0, 0.0, 205.0, 185.0);
        assert!((fg_tight - 170.0).abs() < 1e-12);
        assert!((fg_surplus - 160.0).abs() < 1e-12);

        // 3. End-to-end Quantum Split-Sieve on ML-DSA-87 SUF:
        //    - Strict-RAM uses zero extra qRAM beyond Stage-1 Laarhoven sieving (<= 0.2075 * beta).
        //    - Strictly beats the prior classical-tree quantum bounds (224.96 sph-strict / 222.87 code-exp).
        let fips = load_preset("fips204").unwrap();
        let suf87 = fips
            .into_iter()
            .find(|s| s.id == "mldsa-87-suf")
            .unwrap()
            .with_unified_bound();

        let q_strict = SphericalSplitSieveEstimator {
            slack: SieveSlack::Nominal,
            ram_budget: RamBudget::Strict,
            d4f: D4fModel::None,
            metric: CostMetric::QuantumCoreSvp,
            use_rescaling: false,
            beta_range: Some((838, 852)),
        }
        .optimize(&suf87)
        .expect("Quantum Spherical Strict feasible");
        assert!(
            q_strict.ram <= C_MEM_SIEVE * (q_strict.beta as f64) + 1e-6,
            "Strict quantum RAM ({:.2}) exceeded 0.2075*beta ({:.2})",
            q_strict.ram,
            C_MEM_SIEVE * (q_strict.beta as f64)
        );
        assert!(
            q_strict.t_tot < 224.8,
            "Quantum Spherical Strict ({:.2}) should improve on classical-tree 224.96",
            q_strict.t_tot
        );

        let q_code_exp = CoprimeCodeSplitSieveEstimator {
            slack: SieveSlack::Nominal,
            ram_budget: CoprimeCodeSplitSieveEstimator::DEFAULT_EXPANDED_BUDGET,
            d4f: D4fModel::None,
            metric: CostMetric::QuantumCoreSvp,
            use_rescaling: false,
            beta_range: Some((830, 845)),
        }
        .optimize(&suf87)
        .expect("Quantum Code Split Exp feasible");
        assert!(
            q_code_exp.t_tot < 222.0 && q_code_exp.t_tot < q_strict.t_tot,
            "Quantum Code Split Exp ({:.2}) vs strict ({:.2})",
            q_code_exp.t_tot,
            q_strict.t_tot
        );
    }
}
