//! The `"ask"` loop-role rule at the command line: a solving command refuses while a loop has
//! no role and says how to give one; listing and exporting the drawing go on.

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

#[test]
fn a_relax_or_score_refuses_an_undecided_loop_and_says_how_to_decide() {
    let fx = rnatwine_fixture::labelled("cli-ask", "open");
    let dat = path(&fx.dat);
    let key = fx.keys[0].clone();
    for args in [vec!["relax", dat], vec!["score", dat, "--coords", dat]] {
        let o = rnatwine(&args);
        let t = text(&o);
        assert!(!o.status.success(), "{args:?} must refuse: {t}");
        for want in [
            "have no role, so the solve was not started".to_string(),
            format!("loop {key:?}"),
            "drawn ".to_string(),
            format!("--role {key}=close"),
            "[loops] table in the --config".to_string(),
            "--save".to_string(),
        ] {
            assert!(t.contains(&want), "{args:?}: {want:?} missing from: {t}");
        }
    }
}

#[test]
fn listing_and_exporting_the_drawing_keep_working_and_a_given_role_relaxes() {
    let fx = rnatwine_fixture::labelled("cli-ask-read", "open");
    let dat = path(&fx.dat);
    let key = fx.keys[0].clone();
    let o = rnatwine(&["loops", dat]);
    let t = text(&o);
    assert!(o.status.success(), "{t}");
    assert!(t.contains("undecided") && t.contains(&key), "{t}");
    let o = rnatwine(&["loops", dat, "--tsv"]);
    assert!(o.status.success(), "{}", text(&o));
    assert!(String::from_utf8_lossy(&o.stdout).contains("\task\tundecided\tundecided\t"));
    let pdb = fx.dir.join("built.pdb");
    let o = rnatwine(&["export-pdb", dat, path(&pdb), "--built"]);
    let t = text(&o);
    assert!(o.status.success(), "export of the drawing: {t}");
    assert!(pdb.exists());
    assert!(t.contains("have no role and were built with the \"drawn\" rule's"), "{t}");
    let o = rnatwine(&["validate", dat]);
    assert!(o.status.success(), "validate reads the drawing: {}", text(&o));
    // a role given on the command decides it
    let role = format!("{key}=open");
    let o = rnatwine(&["relax", dat, "--role", &role]);
    let t = text(&o);
    assert!(o.status.success(), "{t}");
    assert!(t.contains(&format!("{key} open")) && t.contains("given"), "{t}");
    // saved beside the design, it decides every later run
    let role = format!("{key}=join");
    let o = rnatwine(&["loops", dat, "--role", &role, "--save"]);
    assert!(o.status.success(), "{}", text(&o));
    assert!(fx.dir.join("fixture.loops.toml").exists());
    let o = rnatwine(&["loops", dat, "--tsv"]);
    assert!(String::from_utf8_lossy(&o.stdout).contains("\tjoin\tsaved\t"), "{}", text(&o));
}
