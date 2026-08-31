//! The two SciPy substitutions, measured against SciPy rather than asserted.
//!
//! `io/pdb.py::refit_kl_bodies` calls
//! `scipy.spatial.transform.Rotation.from_rotvec` and
//! `scipy.optimize.minimize(method="Powell")`. Both are reimplemented in this
//! crate ([`rnatwine_pdb::la::rotvec_to_matrix`] and
//! [`rnatwine_pdb::powell::minimize_powell`]), and a reimplementation that is
//! merely *plausible* is worth nothing here: the exporter's headline number is a
//! count of in-tolerance backbone bonds, which a slightly different optimum can
//! change.
//!
//! The references in `tests/refs/` are SciPy's own output, dumped by
//! `RNAtwine/porting/dump_optimiser.py`. This test reads them, asserts on the
//! iterate counts and the final parameters, and prints the worst disagreement
//! it measured — run it with `--nocapture` to see those numbers.

use rnatwine_pdb::la::rotvec_to_matrix;
use rnatwine_pdb::powell::minimize_powell;
use serde::Deserialize;

fn refs_dir() -> std::path::PathBuf {
    std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("refs")
}
/// Whether the reference dumps are present at all.
///
/// They are NOT in the repository: Phase 10 removed every generated reference
/// dump on the user's instruction ("we can even dump those dumps"), these two
/// included — they are SciPy output produced by `porting/dump_optimiser.py`, not
/// design inputs. Same contract as every other parity test here: absent
/// directory skips, a present-but-incomplete directory still fails loudly.
/// Regenerate with `./scripts/fetch_references.sh <path-to-RNAtwine>`.
fn refs_present() -> bool {
    refs_dir().exists()
}

/// Print the skip notice once per test that bails.
fn skip_notice() {
    eprintln!(
        "SKIP: {} does not exist; regenerate with\n  \
         ./scripts/fetch_references.sh <path-to-RNAtwine>",
        refs_dir().display()
    );
}

#[derive(Deserialize)]
struct RotCase {
    v: [f64; 3],
    m: Vec<f64>,
}

#[derive(Deserialize)]
struct PowellCase {
    name: String,
    x0: Vec<f64>,
    x: Vec<f64>,
    fun: f64,
    nit: usize,
    nfev: usize,
    status: u8,
}

/// The objectives the reference dump used, by name.
///
/// Kept here rather than serialised because a closure cannot be dumped: the
/// dump script and this table are the same five formulas written twice, and the
/// `fun` value in the reference is what catches a transcription error — if the
/// formula differed, the objective at SciPy's own minimiser would not match.
fn objective(name: &str) -> Box<dyn FnMut(&[f64]) -> f64> {
    match name {
        "quad2" => Box::new(|x: &[f64]| (x[0] - 1.5).powi(2) + 3.0 * (x[1] + 0.25).powi(2)),
        "rosen6" => Box::new(|x: &[f64]| {
            (0..x.len() - 1)
                .map(|i| 100.0 * (x[i + 1] - x[i] * x[i]).powi(2) + (1.0 - x[i]).powi(2))
                .sum()
        }),
        "flat" => Box::new(|_x: &[f64]| 7.0),
        "sumsq6" => Box::new(|x: &[f64]| {
            x.iter().map(|v| v * v).sum::<f64>()
                + 0.3 * x.iter().map(|v| v.abs().powi(3)).sum::<f64>()
        }),
        "coupled" => Box::new(|x: &[f64]| {
            let c = [0.1, -0.2, 0.3, 0.4, -0.5, 0.6];
            x.iter().zip(c).map(|(a, b)| (a - b).powi(2)).sum::<f64>()
                + 0.5 * x[0] * x[3]
                + 0.2 * (3.0 * x[1]).cos()
        }),
        _ => panic!("no objective named {name}"),
    }
}

#[test]
fn rotvec_to_matrix_reproduces_scipys_from_rotvec() {
    if !refs_present() {
        skip_notice();
        return;
    }
    let text = std::fs::read_to_string(refs_dir().join("rotvec.json")).expect("rotvec.json");
    let cases: Vec<RotCase> = serde_json::from_str(&text).expect("parse");
    assert!(!cases.is_empty());
    let mut worst = 0.0f64;
    for c in &cases {
        let m = rotvec_to_matrix(c.v);
        for i in 0..3 {
            for j in 0..3 {
                worst = worst.max((m[i][j] - c.m[i * 3 + j]).abs());
            }
        }
    }
    println!(
        "rotvec_to_matrix vs SciPy: worst element {worst:.3e} over {} vectors",
        cases.len()
    );
    assert!(
        worst < 1e-15,
        "Rodrigues must agree with SciPy to round-off; worst {worst:.3e}"
    );
}

#[test]
fn minimize_powell_reproduces_scipys_powell() {
    if !refs_present() {
        skip_notice();
        return;
    }
    let text = std::fs::read_to_string(refs_dir().join("powell.json")).expect("powell.json");
    let cases: Vec<PowellCase> = serde_json::from_str(&text).expect("parse");
    assert!(!cases.is_empty());

    let mut rows: Vec<String> = Vec::new();
    let mut worst_x = 0.0f64;
    for c in &cases {
        let mut f = objective(&c.name);
        // The exact call `refit_kl_bodies` makes.
        let r = minimize_powell(&mut f, &c.x0, 1e-3, 1e-4, Some(4000), None);
        let dx =
            r.x.iter()
                .zip(&c.x)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0f64, f64::max);
        worst_x = worst_x.max(dx);
        rows.push(format!(
            "  {:8}  dx {:.3e}  f rust {:.6e} scipy {:.6e}  nit {}/{}  nfev {}/{}  status {}/{}",
            c.name, dx, r.fun, c.fun, r.nit, c.nit, r.nfev, c.nfev, r.status, c.status
        ));
        assert_eq!(r.status, c.status, "{}: termination status", c.name);
        assert_eq!(r.nit, c.nit, "{}: iteration count", c.name);
        assert_eq!(r.nfev, c.nfev, "{}: objective evaluation count", c.name);
    }
    println!("minimize_powell vs SciPy:\n{}", rows.join("\n"));
    println!("worst parameter difference: {worst_x:.3e}");
    assert!(
        worst_x < 1e-9,
        "the ported Powell must follow SciPy's iterate path, not merely reach a \
         similar objective; worst parameter difference {worst_x:.3e}"
    );
}
