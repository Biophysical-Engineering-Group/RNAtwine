//! A run file of an assembly exports the assembly it records, not one copy of the design.

use std::path::Path;
use std::process::{Command, Output};

fn rnatwine(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_rnatwine")).args(args).output().expect("the CLI runs")
}

fn text(o: &Output) -> String {
    format!("{}{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr))
}

fn path(p: &Path) -> &str {
    p.to_str().expect("a UTF-8 scratch path")
}

/// Residues in a PDB the writer produced: one per change of chain and residue columns.
fn residues(pdb: &Path) -> usize {
    let t = std::fs::read_to_string(pdb).expect("the export exists");
    let mut last = String::new();
    let mut n = 0;
    for l in t.lines().filter(|l| l.starts_with("ATOM  ") && l.len() >= 27) {
        if l[21..27] != last {
            n += 1;
            last = l[21..27].to_string();
        }
    }
    n
}

#[test]
fn export_pdb_from_an_assembly_s_run_file_exports_every_copy_as_the_run_built_it() {
    let fx = rnatwine_fixture::labelled("cli-run-assembly", "closed");
    let (k, other) = (fx.keys[0].clone(), fx.keys[1].clone());
    let cfg = fx.dir.join("dimer.toml");
    std::fs::write(
        &cfg,
        format!(
            "[flags]\nplain_maxiter = 40\n\n[loops]\n\"{other}\" = \"close\"\n\n[assembly]\ncopies = 2\n\n\
             [[assembly.join]]\na = {{ copy = 0, site = \"{k}\" }}\nb = {{ copy = 1, site = \"{k}\" }}\n\n\
             [[assembly.join]]\na = {{ copy = 1, site = \"{k}\" }}\nb = {{ copy = 0, site = \"{k}\" }}\n"
        ),
    )
    .expect("writes the config");
    let run = fx.dir.join("dimer.rtrun");
    let o = rnatwine(&["relax", path(&fx.dat), "--config", path(&cfg), "--save", path(&run)]);
    assert!(o.status.success(), "the dimer relaxes: {}", text(&o));

    for (geometry, tag) in [(None, "relaxed"), (Some("--built"), "built")] {
        let pdb = fx.dir.join(format!("{tag}.pdb"));
        let mut args = vec!["export-pdb", path(&run), path(&pdb)];
        args.extend(geometry);
        let o = rnatwine(&args);
        let t = text(&o);
        assert!(o.status.success(), "{tag}: {t}");
        assert!(!t.contains("design files changed"), "{tag}: {t}");
        assert!(t.contains("2 copies of a"), "{tag}: {t}");
        assert_eq!(residues(&pdb), 2 * fx.n_nt, "{tag}: both copies exported");
    }
    let o = rnatwine(&["report", path(&run)]);
    assert!(o.status.success() && text(&o).contains("2 copies, 2 join(s)"), "{}", text(&o));
}

#[test]
fn a_config_names_a_copy_s_own_design_relative_to_itself_and_export_pdb_rebuilds_it_from_the_run() {
    let fx = rnatwine_fixture::labelled("cli-two-designs", "closed");
    let other = rnatwine_fixture::write(
        "cli-two-designs-longer",
        &rnatwine_fixture::Plan { stem_bp: rnatwine_fixture::STEM_BP + 1, ..Default::default() },
    );
    let k = fx.keys[0].clone();
    // The copy's design is named relative to the config's own folder.
    let rel = format!("../{}/fixture.dat", other.dir.file_name().unwrap().to_string_lossy());
    let cfg = fx.dir.join("two.toml");
    std::fs::write(
        &cfg,
        format!(
            "[flags]\nplain_maxiter = 40\n\n[assembly]\ncopies = 2\n\n\
             [[assembly.join]]\na = {{ copy = 0, site = \"{k}\" }}\nb = {{ copy = 1, site = \"{k}\" }}\n\n\
             [[assembly.join]]\na = {{ copy = 1, site = \"{k}\" }}\nb = {{ copy = 0, site = \"{k}\" }}\n\n\
             [[assembly.copy]]\ncopy = 1\ndesign = \"{rel}\"\n"
        ),
    )
    .expect("writes the config");
    let run = fx.dir.join("two.rtrun");
    let o = rnatwine(&["relax", path(&fx.dat), "--config", path(&cfg), "--save", path(&run)]);
    let t = text(&o);
    assert!(o.status.success(), "relaxes: {t}");
    assert!(t.contains(&format!("copy 1 of fixture ({} nt)", other.n_nt)), "{t}");
    let pdb = fx.dir.join("two.pdb");
    let o = rnatwine(&["export-pdb", path(&run), path(&pdb)]);
    assert!(o.status.success(), "{}", text(&o));
    assert_eq!(residues(&pdb), fx.n_nt + other.n_nt);
}

#[test]
fn relax_from_a_supplied_start_reports_that_starts_overlap() {
    let fx = rnatwine_fixture::labelled("cli-start-overlap", "closed");
    let (k, other) = (fx.keys[0].clone(), fx.keys[1].clone());
    let cfg = fx.dir.join("dimer.toml");
    std::fs::write(
        &cfg,
        format!(
            "[flags]\nplain_maxiter = 40\n\n[loops]\n\"{other}\" = \"close\"\n\n[assembly]\ncopies = 2\n\n\
             [[assembly.join]]\na = {{ copy = 0, site = \"{k}\" }}\nb = {{ copy = 1, site = \"{k}\" }}\n"
        ),
    )
    .expect("writes the config");
    let dat = fx.dir.join("dimer.dat");
    let o = rnatwine(&["relax", path(&fx.dat), "--config", path(&cfg), "--write-dat", path(&dat)]);
    let t = text(&o);
    assert!(o.status.success(), "the dimer relaxes: {t}");
    assert!(t.contains("start overlap: none"), "the placement starts clear: {t}");
    // The same coordinates with copy 1 laid on copy 0.
    let body = std::fs::read_to_string(&dat).expect("the .dat exists");
    let lines: Vec<&str> = body.lines().collect();
    let (head, rows) = lines.split_at(3);
    assert_eq!(rows.len(), 2 * fx.n_nt);
    let mut out: Vec<&str> = head.to_vec();
    out.extend(&rows[..fx.n_nt]);
    out.extend(&rows[..fx.n_nt]);
    let through = fx.dir.join("through.dat");
    std::fs::write(&through, out.join("\n") + "\n").expect("writes the start");
    let o = rnatwine(&["relax", path(&fx.dat), "--config", path(&cfg), "--start", path(&through)]);
    let t = text(&o);
    assert!(o.status.success(), "relaxes from the start: {t}");
    let line = t
        .lines()
        .find(|l| {
            l.split_whitespace()
                .skip_while(|w| *w == "assembly")
                .collect::<Vec<_>>()
                .join(" ")
                .starts_with("start overlap")
        })
        .unwrap_or_else(|| panic!("{t}"));
    assert!(line.contains("start overlap (the supplied start): "), "{line}");
    assert!(!line.contains(": none"), "{line}");
}

#[test]
fn score_bits_appends_exact_energies_and_changes_nothing_else() {
    let fx = rnatwine_fixture::labelled("cli-score-bits", "closed");
    let roles: Vec<String> = fx.keys.iter().map(|k| format!("{k}=close")).collect();
    let mut common = vec!["--set", "plain_maxiter=40"];
    for r in &roles {
        common.extend(["--role", r.as_str()]);
    }
    let run = fx.dir.join("one.rtrun");
    let mut args = vec!["relax", path(&fx.dat), "--save", path(&run)];
    args.extend(&common);
    let o = rnatwine(&args);
    assert!(o.status.success(), "the design relaxes: {}", text(&o));

    let mut args = vec!["score", path(&fx.dat), "--coords", path(&run)];
    args.extend(&common);
    let plain = rnatwine(&args);
    args.push("--bits");
    let bits = rnatwine(&args);
    assert!(plain.status.success() && bits.status.success(), "{}{}", text(&plain), text(&bits));
    // Every line but the build's wall time, which no two runs share.
    let lines = |o: &Output| -> Vec<String> {
        String::from_utf8_lossy(&o.stdout)
            .lines()
            .filter(|l| !l.starts_with("built in"))
            .map(str::to_string)
            .collect()
    };
    let (p, b) = (lines(&plain), lines(&bits));
    assert_eq!(b[..p.len()], p[..], "--bits only appends");
    assert!(b[p.len()..].iter().all(|l| l.starts_with("bits ")), "{:?}", &b[p.len()..]);

    let field = |l: &str, k: usize| l.split_whitespace().nth(k).expect("a field").to_string();
    let e6 = field(p.iter().find(|l| l.starts_with("energy ")).expect("an energy line"), 1);
    let eb = b.iter().find(|l| l.starts_with("bits") && field(l, 1) == "energy").expect("bits");
    let x = f64::from_bits(u64::from_str_radix(&field(eb, 2), 16).expect("hex bits"));
    assert_eq!(format!("{x:.6}"), e6, "the exact energy is the printed one");
    assert_eq!(field(eb, 3).parse::<f64>().expect("a decimal").to_bits(), x.to_bits());
}
