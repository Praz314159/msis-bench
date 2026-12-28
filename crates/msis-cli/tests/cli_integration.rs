use std::path::{Path, PathBuf};
use std::process::Command;

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("crates dir")
        .parent()
        .expect("workspace root")
        .to_path_buf()
}

fn cli_cmd() -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_msis-bench"));
    cmd.current_dir(workspace_root());
    cmd
}

#[test]
fn list_and_qbarrier_succeed_on_schemes_catalog() {
    let list_out = cli_cmd()
        .args(["list", "--spec", "schemes/"])
        .output()
        .expect("run list");
    assert!(
        list_out.status.success(),
        "list failed: {}",
        String::from_utf8_lossy(&list_out.stderr)
    );
    let list_stdout = String::from_utf8_lossy(&list_out.stdout);
    assert!(list_stdout.contains("mldsa-87-suf"));
    assert!(list_stdout.contains("thresh-mldsa-87-q4"));

    let qb_out = cli_cmd()
        .args([
            "qbarrier",
            "--spec",
            "schemes/fips204.toml",
            "--filter",
            "mldsa-87-suf",
        ])
        .output()
        .expect("run qbarrier");
    assert!(
        qb_out.status.success(),
        "qbarrier failed: {}",
        String::from_utf8_lossy(&qb_out.stderr)
    );
    let qb_stdout = String::from_utf8_lossy(&qb_out.stdout);
    assert!(qb_stdout.contains("mldsa-87-suf"));
}

#[test]
fn compare_json_emits_valid_schema_and_published_anchors() {
    let out = cli_cmd()
        .args([
            "compare",
            "--spec",
            "schemes/fips204.toml",
            "--filter",
            "mldsa-87-suf",
            "--models",
            "le-zgsa,dilithium-rand",
            "--d4f",
            "none",
            "--slack",
            "1.0",
            "--format",
            "json",
        ])
        .output()
        .expect("run compare");
    assert!(
        out.status.success(),
        "compare failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let rows: serde_json::Value =
        serde_json::from_slice(&out.stdout).expect("compare --format json must emit valid JSON");
    let arr = rows.as_array().expect("JSON array");
    assert_eq!(arr.len(), 1);
    assert_eq!(arr[0]["target_id"], "mldsa-87-suf");
    let ests = arr[0]["estimates"].as_array().expect("estimates array");
    assert_eq!(ests.len(), 2);
    let le_bits = ests[0]["core_svp_bits"].as_f64().expect("le bits");
    let rand_bits = ests[1]["core_svp_bits"].as_f64().expect("rand bits");
    assert!(
        (le_bits - 291.6).abs() < 0.15,
        "unexpected le_bits={le_bits}"
    );
    assert!(
        (rand_bits - 253.9).abs() < 0.15,
        "unexpected rand_bits={rand_bits}"
    );
}

#[test]
fn compare_matzov22_gates_cli_emits_expected_anchors() {
    let out = cli_cmd()
        .args([
            "compare",
            "--spec",
            "schemes/fips204.toml",
            "--filter",
            "mldsa-87-suf",
            "--models",
            "le-zgsa,dilithium-rand,code-l1",
            "--metric",
            "matzov22",
            "--slack",
            "physical",
            "--format",
            "json",
        ])
        .output()
        .expect("run compare matzov22");
    assert!(
        out.status.success(),
        "compare matzov22 failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let rows: serde_json::Value =
        serde_json::from_slice(&out.stdout).expect("valid JSON for matzov22");
    let arr = rows.as_array().expect("JSON array");
    assert_eq!(arr.len(), 1);
    assert_eq!(arr[0]["metric"], "matzov22-gates");
    let ests = arr[0]["estimates"].as_array().expect("estimates array");
    assert_eq!(ests.len(), 3);
    let le_g = ests[0]["core_svp_bits"].as_f64().expect("le gates");
    let rand_g = ests[1]["core_svp_bits"].as_f64().expect("rand gates");
    let l1_g = ests[2]["core_svp_bits"].as_f64().expect("code-l1 gates");
    assert!((le_g - 308.2).abs() < 0.25, "unexpected le_g={le_g}");
    assert!((rand_g - 279.1).abs() < 0.25, "unexpected rand_g={rand_g}");
    assert!((l1_g - 280.4).abs() < 0.25, "unexpected l1_g={l1_g}");
}

#[test]
fn compare_quantum_grover_cli_emits_expected_anchors() {
    let out = cli_cmd()
        .args([
            "compare",
            "--spec",
            "schemes/fips204.toml",
            "--filter",
            "mldsa-87-suf",
            "--models",
            "le-zgsa,dilithium-rand,split-strict-passive",
            "--metric",
            "quantum",
            "--d4f",
            "none",
            "--slack",
            "1.0",
            "--format",
            "json",
        ])
        .output()
        .expect("run compare quantum");
    assert!(
        out.status.success(),
        "compare quantum failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let rows: serde_json::Value =
        serde_json::from_slice(&out.stdout).expect("valid JSON for quantum");
    let arr = rows.as_array().expect("JSON array");
    assert_eq!(arr.len(), 1);
    assert_eq!(arr[0]["metric"], "quantum-core-svp");
    let ests = arr[0]["estimates"].as_array().expect("estimates array");
    assert_eq!(ests.len(), 3);
    let le_q = ests[0]["core_svp_bits"].as_f64().expect("le quantum");
    let rand_q = ests[1]["core_svp_bits"].as_f64().expect("rand quantum");
    let pass_q = ests[2]["core_svp_bits"].as_f64().expect("passive quantum");
    assert!((le_q - 264.2).abs() < 0.2, "unexpected le_q={le_q}");
    assert!((rand_q - 230.0).abs() < 0.2, "unexpected rand_q={rand_q}");
    assert!(
        pass_q < 227.5 && pass_q > 226.0,
        "unexpected pass_q={pass_q}"
    );
}

#[test]
fn export_supports_peeled_fplll_and_json_formats() {
    let json_out = cli_cmd()
        .args([
            "export",
            "--id",
            "qbar-mod-d8-k6-l5-q61",
            "--format",
            "json",
            "--peel-k1",
            "4",
            "--with-basis",
        ])
        .output()
        .expect("run export json");
    assert!(
        json_out.status.success(),
        "export json failed: {}",
        String::from_utf8_lossy(&json_out.stderr)
    );
    let payload: serde_json::Value =
        serde_json::from_slice(&json_out.stdout).expect("export json must parse");
    assert_eq!(payload["spec"]["id"], "qbar-mod-d8-k6-l5-q61");
    assert_eq!(payload["peel_k1"], 4);

    let fplll_out = cli_cmd()
        .args([
            "export",
            "--id",
            "qbar-mod-d8-k6-l5-q61",
            "--format",
            "fplll",
            "--peel-k1",
            "4",
        ])
        .output()
        .expect("run export fplll");
    assert!(fplll_out.status.success());
    let fplll_txt = String::from_utf8_lossy(&fplll_out.stdout);
    assert!(fplll_txt.trim_start().starts_with("[["));
}

#[test]
fn challenge_verify_matches_leaderboard() {
    let out = cli_cmd()
        .args([
            "challenge",
            "verify",
            "--ladder",
            "challenges/ladder.toml",
            "--submissions",
            "challenges/submissions",
            "--check-leaderboard",
            "challenges/LEADERBOARD.md",
        ])
        .output()
        .expect("run challenge verify");
    assert!(
        out.status.success(),
        "challenge verify failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("Verified 4 challenge submission(s) across 4/9 solved rungs."));
}

#[test]
fn invalid_flags_exit_nonzero_with_clean_error_message() {
    let bad_d4f = cli_cmd()
        .args([
            "compare",
            "--spec",
            "schemes/fips204.toml",
            "--filter",
            "mldsa-87-suf",
            "--d4f",
            "bogus",
        ])
        .output()
        .expect("run bad d4f");
    assert!(!bad_d4f.status.success());
    assert!(String::from_utf8_lossy(&bad_d4f.stderr).contains("error:"));

    let bad_filter = cli_cmd()
        .args(["list", "--spec", "schemes/", "--filter", "nonexistent-xyz"])
        .output()
        .expect("run bad filter");
    assert!(!bad_filter.status.success());
    assert!(String::from_utf8_lossy(&bad_filter.stderr).contains("no targets matched"));

    let bad_format = cli_cmd()
        .args([
            "compare",
            "--spec",
            "schemes/fips204.toml",
            "--filter",
            "mldsa-87-suf",
            "--models",
            "le-zgsa",
            "--format",
            "yaml",
        ])
        .output()
        .expect("run bad format");
    assert!(!bad_format.status.success());
    assert!(String::from_utf8_lossy(&bad_format.stderr).contains("unknown format"));
}
