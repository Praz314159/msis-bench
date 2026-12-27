pub mod audit;
pub mod challenge;
pub mod estimate;
pub mod solve;

use std::fs;
use std::path::Path;

use msis_lattice::{
    CoprimeCodeConfig, CoprimeCodeSolver, IrlsBkzSolver, PassiveSplitSieveSolver, PlainBkzSolver,
    SisSolver, SphericalSplitSieveSolver,
};
use msis_model::{load_preset, ProblemSpec, SpecBundle};
use serde::Serialize;

pub fn load_specs(
    preset: &str,
    spec_file: Option<&Path>,
    filter: Option<&str>,
) -> Vec<ProblemSpec> {
    let raw = match spec_file {
        Some(p) => SpecBundle::from_path(p)
            .map(|b| b.targets)
            .unwrap_or_else(|e| die(&e)),
        None => load_preset(preset).unwrap_or_else(|e| die(&e)),
    };
    let filtered: Vec<ProblemSpec> = raw
        .into_iter()
        .filter(|s| filter.map(|f| s.id.contains(f)).unwrap_or(true))
        .collect();
    if filtered.is_empty() {
        die("no targets matched selection");
    }
    filtered
}

pub fn resolve_single_spec(id: Option<&str>, spec_file: Option<&Path>) -> ProblemSpec {
    if let Some(p) = spec_file {
        let bundle = SpecBundle::from_path(p).unwrap_or_else(|e| die(&e));
        if let Some(target_id) = id {
            return bundle
                .targets
                .into_iter()
                .find(|s| s.id == target_id)
                .unwrap_or_else(|| {
                    die(&format!(
                        "target '{target_id}' not found in {}",
                        p.display()
                    ))
                });
        }
        return bundle
            .targets
            .into_iter()
            .next()
            .unwrap_or_else(|| die("empty TOML spec file"));
    }
    let target_id = id.unwrap_or_else(|| die("provide either --id or --spec"));
    load_preset("all")
        .unwrap_or_else(|e| die(&e))
        .into_iter()
        .find(|s| s.id == target_id)
        .unwrap_or_else(|| {
            die(&format!(
                "unknown target ID '{target_id}' (run `msis-bench list`)"
            ))
        })
}

pub fn build_solver(name: &str) -> Option<Box<dyn SisSolver>> {
    match name.trim() {
        "bkz-l2" | "bkz" => Some(Box::new(PlainBkzSolver::default())),
        "bkz-sieve" => Some(Box::new(PlainBkzSolver {
            with_sieve_pool: 1000,
        })),
        "irls-bkz" | "irls" => Some(Box::new(IrlsBkzSolver::default())),
        "passive-split-sieve" | "passive" => Some(Box::new(PassiveSplitSieveSolver::default())),
        "spherical-split-sieve" | "spherical" => {
            Some(Box::new(SphericalSplitSieveSolver::default()))
        }
        "coprime-code" | "code-l1" => Some(Box::new(CoprimeCodeSolver::default())),
        "coprime-code-split" | "code-split" => Some(Box::new(CoprimeCodeSolver::with_config(
            CoprimeCodeConfig {
                peel_k1: 6,
                ..CoprimeCodeConfig::default()
            },
        ))),
        _ => None,
    }
}

pub fn write_json_if_requested<T: Serialize>(out: Option<&Path>, value: &T) {
    if let Some(path) = out {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                let _ = fs::create_dir_all(parent);
            }
        }
        let json = serde_json::to_string_pretty(value).expect("serialize JSON");
        fs::write(path, json)
            .unwrap_or_else(|e| die(&format!("failed to write {}: {e}", path.display())));
        println!("Wrote JSON report to {}", path.display());
    }
}

pub fn die(msg: &str) -> ! {
    eprintln!("error: {msg}");
    std::process::exit(1);
}
