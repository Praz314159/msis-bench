use std::path::{Path, PathBuf};

use msis_estimate::{
    analyze_qbarrier, CostMetric, DilithiumRandomizedModel, EstimatorRegistry,
    LatticeEstimatorModel, SplitSieveEstimator, SplitSieveOperatingPoint,
};
use msis_model::{all_presets, D4fModel, RamBudget, SieveSlack};
use serde::Serialize;

use super::{die, load_specs, write_json_if_requested};

#[derive(Serialize)]
struct EstimateRowJson {
    target_id: String,
    d4f: D4fModel,
    slack: SieveSlack,
    metric: CostMetric,
    asymmetric: bool,
    lattice_estimator_bits: f64,
    lattice_estimator_ram: f64,
    dilithium_rand_bits: f64,
    dilithium_rand_ram: f64,
    passive_strict: Option<SplitSieveOperatingPoint>,
    bdgl_strict: Option<SplitSieveOperatingPoint>,
    expanded_ram: Option<SplitSieveOperatingPoint>,
}

pub struct EstimateArgs {
    pub preset: String,
    pub spec: Option<PathBuf>,
    pub filter: Option<String>,
    pub d4f: String,
    pub slack: String,
    pub metric: String,
    pub asymmetric: bool,
    pub out: Option<PathBuf>,
}

pub struct CompareArgs {
    pub preset: String,
    pub spec: Option<PathBuf>,
    pub filter: Option<String>,
    pub models: Option<String>,
    pub d4f: String,
    pub slack: String,
    pub metric: String,
    pub asymmetric: bool,
    pub format: String,
    pub out: Option<PathBuf>,
}

pub fn run_list(preset: &str, spec: Option<&Path>, filter: Option<&str>) {
    if spec.is_none() {
        println!("Built-in presets: {}\n", all_presets().join(", "));
    }
    let specs = load_specs(preset, spec, filter);
    println!(
        "{:<30} {:<16} {:>5} {:>5} {:>9} {:>10} {:>10}  NOTES",
        "ID", "SUITE", "n", "m", "q", "s_z", "s_r"
    );
    println!("{}", "-".repeat(118));
    for sp in &specs {
        let info = if sp.source.is_empty() {
            sp.notes.clone()
        } else if sp.notes.is_empty() {
            sp.source.clone()
        } else {
            format!("{} [{}]", sp.notes, sp.source)
        };
        println!(
            "{:<30} {:<16} {:>5} {:>5} {:>9} {:>10} {:>10}  {}",
            sp.id,
            sp.suite,
            sp.n(),
            sp.m(),
            sp.q.value(),
            sp.bound.bound_z(),
            sp.bound.bound_r(),
            info
        );
    }
}

pub fn run_qbarrier(preset: &str, spec: Option<&Path>, filter: Option<&str>, out: Option<&Path>) {
    let specs = load_specs(preset, spec, filter);
    let mut reports = Vec::with_capacity(specs.len());
    println!(
        "{:<28} {:>5} {:>5} {:>9} {:>7} {:>7} {:>8} {:>8} {:>10}",
        "TARGET", "n", "m", "s_unif", "rho_2", "rho_4", "beta_q", "beta_sph", "log2(#sol)"
    );
    println!("{}", "-".repeat(98));
    for sp in &specs {
        let qb = analyze_qbarrier(sp);
        println!(
            "{:<28} {:>5} {:>5} {:>9} {:>7.2} {:>7.2} {:>8} {:>8} {:>10.1}",
            qb.id,
            qb.n,
            qb.m,
            qb.s_unified,
            qb.rho_2,
            qb.rho_4,
            qb.beta_q
                .map(|b| b.to_string())
                .unwrap_or_else(|| "—".into()),
            qb.beta_sph
                .map(|b| b.to_string())
                .unwrap_or_else(|| "—".into()),
            qb.log2_expected_solutions
        );
        reports.push(qb);
    }
    write_json_if_requested(out, &reports);
}

pub fn run_estimate(args: EstimateArgs) {
    let d4f_model: D4fModel = args.d4f.parse().unwrap_or_else(|e: String| die(&e));
    let slack_val: SieveSlack = args.slack.parse().unwrap_or_else(|e: String| die(&e));
    let metric_val: CostMetric = args.metric.parse().unwrap_or_else(|e: String| die(&e));
    let specs = load_specs(&args.preset, args.spec.as_deref(), args.filter.as_deref());

    let heading = if metric_val.is_concrete_gates() {
        "MSIS_infty Concrete-Gates Estimator"
    } else {
        "MSIS_infty Core-SVP Estimator"
    };
    println!(
        "{heading} (metric={}, d4f={d4f_model:?}, slack={}, mode={})\n",
        metric_val.label(),
        slack_val.label(),
        if args.asymmetric {
            "asymmetric"
        } else {
            "unified"
        }
    );
    println!(
        "{:<22} {:>14} {:>14} {:>14} {:>14} {:>14} {:>8}",
        "TARGET",
        "Lattice Est.",
        "Dilithium rand",
        "Pass (strict)",
        "BDGL (strict)",
        "Expanded-RAM",
        "d_rand"
    );
    println!("{}", "-".repeat(108));

    let mut json_rows = Vec::new();
    for raw_sp in specs {
        let sp = if args.asymmetric {
            raw_sp
        } else {
            raw_sp.with_unified_bound()
        };
        let use_resc = args.asymmetric && sp.bound.is_asymmetric();
        let le = LatticeEstimatorModel::new(slack_val, use_resc)
            .with_metric(metric_val)
            .evaluate(&sp);
        let rand = DilithiumRandomizedModel::new(slack_val, use_resc)
            .with_metric(metric_val)
            .evaluate(&sp);

        let pass_strict = SplitSieveEstimator {
            slack: slack_val,
            ram_budget: RamBudget::Strict,
            d4f: d4f_model,
            metric: metric_val,
            passive_only: true,
            allow_rotations: false,
            use_rescaling: use_resc,
            beta_range: None,
        }
        .optimize(&sp);

        let bdgl_strict = SplitSieveEstimator {
            slack: slack_val,
            ram_budget: RamBudget::Strict,
            d4f: d4f_model,
            metric: metric_val,
            passive_only: false,
            allow_rotations: false,
            use_rescaling: use_resc,
            beta_range: None,
        }
        .optimize(&sp);

        let exp_ram = SplitSieveEstimator {
            slack: slack_val,
            ram_budget: RamBudget::DEFAULT_EXPANDED,
            d4f: d4f_model,
            metric: metric_val,
            passive_only: false,
            allow_rotations: false,
            use_rescaling: use_resc,
            beta_range: None,
        }
        .optimize(&sp);

        let fmt_op = |op: &Option<SplitSieveOperatingPoint>| match op {
            Some(r) => format!("{:>5.1} ({:>5.1})", r.t_tot, r.ram),
            None => format!("{:>14}", "unchanged"),
        };
        let delta_rand = exp_ram
            .as_ref()
            .map(|r| format!("{:>+8.1}", r.t_tot - rand.core_svp_bits))
            .unwrap_or_else(|| format!("{:>8}", "0.0"));

        println!(
            "{:<22} {:>5.1} ({:>5.1}) {:>5.1} ({:>5.1}) {:>14} {:>14} {:>14} {}",
            sp.id,
            le.core_svp_bits,
            le.ram_bits,
            rand.core_svp_bits,
            rand.ram_bits,
            fmt_op(&pass_strict),
            fmt_op(&bdgl_strict),
            fmt_op(&exp_ram),
            delta_rand
        );

        json_rows.push(EstimateRowJson {
            target_id: sp.id,
            d4f: d4f_model,
            slack: slack_val,
            metric: metric_val,
            asymmetric: args.asymmetric,
            lattice_estimator_bits: le.core_svp_bits,
            lattice_estimator_ram: le.ram_bits,
            dilithium_rand_bits: rand.core_svp_bits,
            dilithium_rand_ram: rand.ram_bits,
            passive_strict: pass_strict,
            bdgl_strict,
            expanded_ram: exp_ram,
        });
    }
    write_json_if_requested(args.out.as_deref(), &json_rows);
}

pub fn run_compare(args: CompareArgs) {
    let d4f_model: D4fModel = args.d4f.parse().unwrap_or_else(|e: String| die(&e));
    let slack_val: SieveSlack = args.slack.parse().unwrap_or_else(|e: String| die(&e));
    let metric_val: CostMetric = args.metric.parse().unwrap_or_else(|e: String| die(&e));
    let specs = load_specs(&args.preset, args.spec.as_deref(), args.filter.as_deref());

    let mut registry =
        EstimatorRegistry::standard(slack_val, d4f_model, metric_val, args.asymmetric);
    if let Some(ref model_list) = args.models {
        let selected: Vec<&str> = model_list
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .collect();
        registry
            .retain_models(&selected)
            .unwrap_or_else(|e| die(&e));
    }
    let headers = registry.display_names();
    let rows = registry.evaluate_all(&specs);

    match args.format.trim().to_ascii_lowercase().as_str() {
        "json" => {
            let json = serde_json::to_string_pretty(&rows).expect("serialize JSON");
            println!("{json}");
        }
        "markdown" | "md" => {
            print!("| Target | Metric |");
            for h in &headers {
                print!(" {h} |");
            }
            println!(" Best Δ vs Rand |");

            print!("| :--- | :--- |");
            for _ in &headers {
                print!(" ---: |");
            }
            println!(" ---: |");

            for row in &rows {
                print!("| `{}` | {} |", row.target_id, row.metric.label());
                for est in &row.estimates {
                    match est {
                        Some(e) => print!(" {:.1} |", e.core_svp_bits),
                        None => print!(" — |"),
                    }
                }
                match row.best_delta_vs_rand {
                    Some(d) => println!(" {d:+.1} |"),
                    None => println!(" — |"),
                }
            }
        }
        "table" => {
            println!(
                "MSIS_infty Model Comparison (metric={}, d4f={d4f_model:?}, slack={}, mode={})\n",
                metric_val.label(),
                slack_val.label(),
                if args.asymmetric {
                    "asymmetric"
                } else {
                    "unified"
                }
            );
            print!("{:<24}", "TARGET");
            for h in &headers {
                print!(" {:>19}", h);
            }
            println!(" {:>10}", "Δ vs Rand");
            println!("{}", "-".repeat(24 + headers.len() * 20 + 11));

            for row in &rows {
                print!("{:<24}", row.target_id);
                for est in &row.estimates {
                    match est {
                        Some(e) => {
                            print!(
                                " {:>19}",
                                format!("{:.1} ({:.1})", e.core_svp_bits, e.ram_bits)
                            );
                        }
                        None => print!(" {:>19}", "—"),
                    }
                }
                match row.best_delta_vs_rand {
                    Some(d) => println!(" {:>+10.1}", d),
                    None => println!(" {:>10}", "—"),
                }
            }
        }
        other => die(&format!(
            "unknown format '{other}'; expected table, markdown, or json"
        )),
    }

    write_json_if_requested(args.out.as_deref(), &rows);
}
