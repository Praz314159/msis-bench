pub mod instance;
pub mod io;
pub mod matrix;
pub mod modulus;
pub mod spec;
pub mod vectors;

pub use instance::SisInstance;
pub use io::{
    export_fplll_basis, export_fplll_zone2_basis, export_json, read_challenge_submission_file,
    read_challenge_submissions_dir, read_fplll_file, read_fplll_matrix, read_sieve_pool_file,
    read_sieve_pool_str, write_fplll_matrix, write_sieve_pool_json, Certificate,
    ChallengeSubmission, ExportedChallenge, ExternalSievePool,
};
pub use matrix::{
    canonicalize_sign, dot_f64, dot_i64_f64, l1_norm, l2_norm, l4_norm, linf_norm,
    smooth_linf_score, Matrix,
};
pub use modulus::Modulus;
pub use spec::{
    all_presets, load_preset, D4fModel, LatticeKind, NormBound, ProblemSpec, RamBudget,
    SchemeCategory, SieveSlack, SpecBundle,
};
pub use vectors::{FullVec, VerificationReport, VerifiedSolution, Zone1Residue, Zone2Vec};

/// High-accuracy Abramowitz & Stegun 7.1.26 error function `erf(x)` (max error `<= 1.5e-7`).
#[inline]
pub fn erf_approx(x: f64) -> f64 {
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let ax = x.abs();
    let t = 1.0 / (1.0 + 0.327_591_1 * ax);
    let y = 1.0
        - (((((1.061_405_429 * t - 1.453_152_027) * t) + 1.421_413_741) * t - 0.284_496_736) * t
            + 0.254_829_592)
            * t
            * (-ax * ax).exp();
    sign * y
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_embedded_toml_presets_parse_and_validate() {
        for name in all_presets() {
            let specs = load_preset(name).expect("preset should parse");
            assert!(!specs.is_empty(), "preset {name} should not be empty");
            for sp in &specs {
                sp.validate().expect("preset spec valid");
            }
        }
        let fips = load_preset("fips204").unwrap();
        assert_eq!(fips.len(), 8);
    }

    #[test]
    fn modulus_arithmetic_invariants() {
        let q = Modulus::new(257);
        assert_eq!(q.pos(-1), 256);
        assert_eq!(q.center(256), -1);
        assert_eq!(q.center(128), 128);
        assert_eq!(q.center(129), -128);
        assert_eq!(q.neg_pos(0), 0);
        assert_eq!(q.neg_pos(5), 252);
        let inv = q.inv(17).unwrap();
        assert_eq!(q.pos(17 * inv as i128), 1);
    }

    #[test]
    fn zone2_basis_lift_and_fplll_roundtrip() {
        let specs = load_preset("qbarrier-hard").unwrap();
        let spec = specs
            .into_iter()
            .find(|s| s.id == "qbar-mod-d16-k5-l4-q257")
            .unwrap();
        let inst = SisInstance::generate(spec);
        let k1 = 10;
        let z2 = inst.zone2_lattice_basis(k1);
        assert_eq!(z2.rows(), inst.spec().m() - k1);
        assert_eq!(z2.cols(), inst.spec().m() - k1);

        for row in z2.row_iter() {
            let v = Zone2Vec::new(row.to_vec());
            let u = inst.zone1_residue(&v, k1);
            let x = inst.lift_zone2(&v, &u);
            let (rep, _) = inst.verify(&x);
            assert!(rep.modular_ok);
        }

        let txt = write_fplll_matrix(&z2);
        let parsed = read_fplll_matrix(&txt).unwrap();
        assert_eq!(parsed, z2);
    }

    #[test]
    fn negacyclic_rotations_preserve_kernel_and_norms() {
        let specs = load_preset("mldsa-scaled").unwrap();
        let inst = SisInstance::generate(specs[0].clone());
        let basis = inst.qary_lattice_basis(None);
        let x = FullVec::new(basis.row(inst.spec().n()).to_vec());
        let (r0, _) = inst.verify(&x);
        assert!(r0.modular_ok && r0.nonzero);

        let rot = inst.negacyclic_rotate(&x, 3).unwrap();
        let (r1, _) = inst.verify(&rot);
        assert!(r1.modular_ok);
        assert_eq!(r1.linf, r0.linf);
        assert!((r1.l2 - r0.l2).abs() < 1e-6);
    }

    #[test]
    fn asymmetric_verification_checks_z_and_r_independently() {
        let spec = ProblemSpec {
            id: "asym-test".into(),
            suite: "test".into(),
            category: SchemeCategory::default(),
            kind: LatticeKind::Unstructured { n: 16, m: 32 },
            q: Modulus::new(257),
            bound: NormBound::Asymmetric { s_z: 10, s_r: 20 },
            systematic: true,
            seed: 7,
            source: String::new(),
            notes: String::new(),
        };
        let inst = SisInstance::generate(spec);
        let basis = inst.qary_lattice_basis(None);
        // Scale row n (which has z_0 = 1) by 12 so |z_0| = 12 > s_z = 10
        let mut coords = vec![0i64; 32];
        coords[0] = 12;
        for i in 0..16 {
            coords[16 + i] = inst.modulus().center(12 * (*basis.get(16, 16 + i) as i128));
        }
        let (rep, sol) = inst.verify(&FullVec::new(coords));
        assert!(rep.modular_ok);
        assert_eq!(rep.linf_z, 12);
        assert!(!rep.norm_ok);
        assert!(sol.is_none());
    }

    #[test]
    fn spec_bundle_from_path_loads_preset_directory() {
        let presets_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("presets");
        let bundle = SpecBundle::from_path(&presets_dir).expect("load presets dir");
        assert!(bundle.targets.len() >= 10);
        assert!(bundle.targets.iter().any(|t| t.id == "mldsa-87-suf"));
    }

    #[test]
    fn external_sieve_pool_parses_json_and_fplll() {
        let fplll = "[[1 -2 3]\n[4 0 -1]\n]\n";
        let p_fplll = read_sieve_pool_str(fplll).expect("parse fplll pool");
        assert_eq!(p_fplll.vectors.len(), 2);
        assert_eq!(p_fplll.backend, "fplll");

        let json = serde_json::to_string(&ExternalSievePool {
            spec: None,
            k1: 6,
            beta_sub: Some(32),
            backend: "g6k-b60".into(),
            reduced_basis: None,
            vectors: vec![vec![1, -2, 3], vec![4, 0, -1]],
        })
        .unwrap();
        let p_json = read_sieve_pool_str(&json).expect("parse json pool");
        assert_eq!(p_json.k1, 6);
        assert_eq!(p_json.beta_sub, Some(32));
        assert_eq!(p_json.backend, "g6k-b60");
        assert_eq!(p_json.vectors.len(), 2);
    }

    #[test]
    fn challenge_submission_requires_reproducibility_metadata() {
        let mut sub = ChallengeSubmission {
            challenge_id: "msis-q257-01".into(),
            author: "tester".into(),
            date: "2026-12-15".into(),
            solver: "passive-split-sieve".into(),
            uses_ring_structure: false,
            code_url: String::new(),
            repro_command: String::new(),
            blocksize_used: Some(10),
            wall_seconds: Some(1.2),
            hardware: "CPU".into(),
            notes: String::new(),
            vector: vec![1, -1, 0],
        };
        assert!(sub.validate_metadata().is_err());
        sub.repro_command = "msis-bench sweep ...".into();
        assert!(sub.validate_metadata().is_ok());
    }

    #[test]
    fn scheme_category_toml_roundtrip_and_default() {
        let with_cat = r#"
id = "demo-proof"
suite = "demo"
category = "proof-system"
q = 257
[kind]
type = "unstructured"
n = 16
m = 32
[bound]
type = "symmetric"
s = 12
"#;
        let parsed = ProblemSpec::from_toml_str(with_cat).expect("parse category");
        assert_eq!(parsed.category, SchemeCategory::ProofSystem);
        assert_eq!(parsed.category.as_str(), "proof-system");

        let default_cat = r#"
id = "demo-default"
suite = "demo"
q = 257
[kind]
type = "unstructured"
n = 16
m = 32
[bound]
type = "symmetric"
s = 12
"#;
        let parsed_default = ProblemSpec::from_toml_str(default_cat).expect("parse default");
        assert_eq!(parsed_default.category, SchemeCategory::Signature);
    }
}
