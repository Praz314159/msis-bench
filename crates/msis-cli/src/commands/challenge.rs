use std::path::PathBuf;

use crate::standings;
use crate::ChallengeCommand;

use super::{die, load_specs, write_json_if_requested};

pub struct StandingsArgs {
    pub spec: PathBuf,
    pub filter: Option<String>,
    pub merge_from: Option<PathBuf>,
    pub recompute_models: Option<String>,
    pub write_md: Option<PathBuf>,
    pub check_md: Option<PathBuf>,
    pub write_json: Option<PathBuf>,
}

pub fn run_standings(args: StandingsArgs) {
    let specs = load_specs("fips204", Some(&args.spec), args.filter.as_deref());
    let recomp: Vec<&str> = args
        .recompute_models
        .as_deref()
        .map(|s| {
            s.split(',')
                .map(str::trim)
                .filter(|m| !m.is_empty())
                .collect()
        })
        .unwrap_or_default();
    let export =
        standings::compute_standings_incremental(&specs, args.merge_from.as_deref(), &recomp)
            .unwrap_or_else(|e| die(&e));
    let md = standings::render_standings_markdown(&export);

    if let Some(ref path) = args.write_md {
        standings::write_text_file(path, &md).unwrap_or_else(|e| die(&e));
        println!("Wrote standings Markdown to {}", path.display());
    }
    if let Some(ref path) = args.check_md {
        standings::check_text_file_matches(path, &md).unwrap_or_else(|e| die(&e));
        println!("Verified {} is up to date.", path.display());
    }
    write_json_if_requested(args.write_json.as_deref(), &export);
    if args.write_md.is_none() && args.check_md.is_none() && args.write_json.is_none() {
        print!("{md}");
    }
}

pub fn run_challenge(kind: ChallengeCommand) {
    match kind {
        ChallengeCommand::Verify {
            ladder,
            submissions,
            write_leaderboard,
            check_leaderboard,
            write_json,
        } => {
            let export =
                standings::verify_challenges(&ladder, &submissions).unwrap_or_else(|e| die(&e));
            let md = standings::render_leaderboard_markdown(&export);

            println!(
                "Verified {} challenge submission(s) across {}/{} solved rungs.",
                export.total_verified_submissions, export.solved_rungs, export.total_rungs
            );

            if let Some(ref path) = write_leaderboard {
                standings::write_text_file(path, &md).unwrap_or_else(|e| die(&e));
                println!("Wrote leaderboard Markdown to {}", path.display());
            }
            if let Some(ref path) = check_leaderboard {
                standings::check_text_file_matches(path, &md).unwrap_or_else(|e| die(&e));
                println!("Verified {} matches verified submissions.", path.display());
            }
            write_json_if_requested(write_json.as_deref(), &export);
        }
    }
}
