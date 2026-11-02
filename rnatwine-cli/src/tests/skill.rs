//! The agent skill (`skills/rnatwine/SKILL.md`) checked against the code: every command, option
//! and flag it names must exist, the shape-stop numbers it quotes must be the solver's, and every
//! repository path it names must be there. The skill then cannot fall behind the CLI unnoticed.

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;

use clap::CommandFactory;

use super::Cli;

fn repo() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..")
}

fn skill() -> String {
    std::fs::read_to_string(repo().join("skills/rnatwine/SKILL.md"))
        .expect("skills/rnatwine/SKILL.md is readable")
}

/// Long options per subcommand, the global ones and `--help` included in each; the key `""`
/// holds the options of `rnatwine` itself (`rnatwine --version`).
fn options() -> BTreeMap<String, BTreeSet<String>> {
    let cmd = Cli::command();
    let mut global: BTreeSet<String> =
        cmd.get_arguments().filter_map(|a| a.get_long()).map(str::to_string).collect();
    global.extend(["help", "version"].map(String::from));
    let mut out: BTreeMap<String, BTreeSet<String>> = cmd
        .get_subcommands()
        .map(|s| {
            let mut o = global.clone();
            o.extend(s.get_arguments().filter_map(|a| a.get_long()).map(str::to_string));
            (s.get_name().to_string(), o)
        })
        .collect();
    out.insert(String::new(), global);
    out
}

/// Each `rnatwine <command> ...` the skill writes: its line number, the command, and the long
/// options after it on that line, up to a `#` comment or a closing backtick.
fn invocations(text: &str) -> Vec<(usize, String, Vec<String>)> {
    let mut out = Vec::new();
    for (n, line) in text.lines().enumerate() {
        let mut rest = line;
        while let Some(i) = rest.find("rnatwine ") {
            // The binary's own name, not part of a path or of another name.
            let before = rest[..i].chars().last();
            let after = &rest[i + "rnatwine ".len()..];
            rest = after;
            if before.is_some_and(|c| c.is_alphanumeric() || matches!(c, '/' | '_' | '-' | '.')) {
                continue;
            }
            // `rnatwine --version`: no command, the options are the binary's own.
            let word: String = if after.starts_with("--") {
                String::new()
            } else {
                after.chars().take_while(|c| c.is_ascii_lowercase() || *c == '-').collect()
            };
            if word.is_empty() && !after.starts_with("--") {
                continue;
            }
            let span = after.split(['#', '`']).next().unwrap_or("");
            let opts = span
                .split_whitespace()
                .filter_map(|t| t.strip_prefix("--"))
                .map(|t| t.split('=').next().unwrap_or("").to_string())
                .filter(|t| !t.is_empty())
                .collect();
            out.push((n + 1, word, opts));
        }
    }
    out
}

/// The text of every inline code span (between single backticks) in the skill.
fn code_spans(text: &str) -> Vec<String> {
    text.lines()
        .filter(|l| !l.trim_start().starts_with("```"))
        .flat_map(|l| l.split('`').skip(1).step_by(2).map(str::to_string).collect::<Vec<_>>())
        .collect()
}

#[test]
fn every_command_and_option_the_skill_writes_exists() {
    let opts = options();
    let mut bad = Vec::new();
    let found = invocations(&skill());
    for (line, cmd, given) in &found {
        let Some(known) = opts.get(cmd) else {
            bad.push(format!("line {line}: `rnatwine {cmd}` is not a command"));
            continue;
        };
        for o in given {
            if !known.contains(o) {
                bad.push(format!("line {line}: `rnatwine {cmd}` has no option --{o}"));
            }
        }
    }
    assert!(found.len() > 20, "the skill's command lines were not found ({} read)", found.len());
    assert!(
        bad.is_empty(),
        "skills/rnatwine/SKILL.md is out of step with the CLI:\n{}",
        bad.join("\n")
    );
}

#[test]
fn every_flag_the_skill_sets_exists_and_none_it_names_was_removed() {
    let text = skill();
    let current: BTreeSet<&str> = rnatwine_core::config::flag_names().into_iter().collect();
    let removed: BTreeSet<&str> =
        rnatwine_core::config::REMOVED_FLAGS.iter().map(|(name, _)| *name).collect();
    let mut bad = Vec::new();
    for piece in text.split("--set ").skip(1) {
        let key: String =
            piece.chars().take_while(|c| c.is_ascii_alphanumeric() || *c == '_').collect();
        if !current.contains(key.as_str()) {
            bad.push(format!("--set {key}: not a flag"));
        }
    }
    for span in code_spans(&text) {
        let name = span.split(['=', ' ']).next().unwrap_or("").trim();
        if removed.contains(name) {
            bad.push(format!("`{span}` names a removed flag"));
        }
    }
    assert!(
        bad.is_empty(),
        "skills/rnatwine/SKILL.md names flags the code does not have:\n{}",
        bad.join("\n")
    );
}

#[test]
fn the_shape_stop_the_skill_describes_is_the_solvers() {
    use rnatwine_core::solve::lbfgs::{SETTLE_FROM_ITER, SETTLE_RMSD_NM, SETTLE_WINDOW};
    let text = skill();
    let at = text.find("moved < ").expect("the skill describes the shape stop (`moved < X nm`)");
    let words: Vec<&str> = text[at..].split_whitespace().take(12).collect();
    // "moved < 0.025 nm over the last 20000 iterations, from 100k on"
    let nm: f64 = words[2].parse().expect("a threshold in nm");
    let window: usize = words[7].parse().expect("a window in iterations");
    let from = words[10].trim_end_matches(|c: char| !c.is_ascii_digit());
    let from: usize = from.parse::<usize>().expect("a start in thousands of iterations") * 1000;
    assert!(
        (nm - SETTLE_RMSD_NM).abs() < 1e-12,
        "the skill says {nm} nm, the solver {SETTLE_RMSD_NM}"
    );
    assert_eq!(window, SETTLE_WINDOW, "the skill's window");
    assert_eq!(from, SETTLE_FROM_ITER, "the skill's start");
}

#[test]
fn every_repository_path_the_skill_names_exists() {
    const ROOTS: [&str; 8] = [
        "docs/",
        "configs/",
        "scripts/",
        "skills/",
        "library/",
        "rnatwine-",
        "CHANGELOG",
        "README",
    ];
    let root = repo();
    let mut bad = Vec::new();
    for span in code_spans(&skill()) {
        for token in span.split_whitespace() {
            let t = token.trim_end_matches([',', '.', ';', ':', ')']);
            if !ROOTS.iter().any(|r| t.starts_with(r)) || t.contains(['<', '*', '{']) {
                continue;
            }
            if !root.join(t).exists() {
                bad.push(t.to_string());
            }
        }
    }
    assert!(bad.is_empty(), "skills/rnatwine/SKILL.md names paths that do not exist: {bad:?}");
}
