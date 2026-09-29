use super::*;
use crate::io::infer::LoopSource;

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rnatwine-write-design-{tag}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("scratch dir");
    d
}

/// Two strands: a 4-bp hairpin carrying a loop half on strand 0, and strand 1 holding its
/// partner half and a connector site.
struct Fixture {
    seq: Vec<char>,
    site: Vec<Vec3>,
    a1: Vec<Vec3>,
    a3: Vec<Vec3>,
    stems: Vec<(usize, usize)>,
    loops: Vec<InferredLoop>,
    halves: Vec<HalfLoop>,
}

fn fixture() -> Fixture {
    let seq: Vec<char> = "GCGCAGAGGUAAGCGCUACCUCAAAGGG".chars().collect();
    let n = seq.len();
    Fixture {
        site: (0..n).map(|i| [0.5 * i as f64, (i as f64).sin(), 0.1 * i as f64]).collect(),
        a1: (0..n).map(|i| [(i as f64).cos(), (i as f64).sin(), 0.0]).collect(),
        a3: vec![[0.0, 0.0, 1.0]; n],
        stems: (0..4).map(|k| (k, 15 - k)).collect(),
        loops: vec![InferredLoop { fwd: (5, 10), rev: (16, 21), source: LoopSource::Sequence }],
        halves: vec![HalfLoop { key: "site_a".into(), range: (22, 27) }],
        seq,
    }
}

fn out(f: &Fixture) -> DesignOut<'_> {
    DesignOut {
        name: "tile",
        seq: &f.seq,
        strand_lengths: &[16, 12],
        site_nm: &f.site,
        a1: &f.a1,
        a3: &f.a3,
        stems: &f.stems,
        loops: &f.loops,
        halves: &f.halves,
    }
}

#[test]
fn a_written_design_reads_back_through_the_design_readers() {
    let f = fixture();
    let dir = scratch("roundtrip");
    let p = write_design(&dir, &out(&f)).expect("writes");
    let conf = crate::io::elastic_build::read_configuration(&p.dat).expect("dat reads");
    assert_eq!(conf.n(), 28);
    for i in 0..28 {
        let x = conf.com.row(i);
        for (xk, sk) in x.iter().zip(f.site[i]) {
            assert!((xk * crate::units::OXU_TO_NM - sk).abs() < 1e-8, "site {i}");
        }
    }
    let traps = crate::io::elastic_build::mutual_traps(&p.forces).expect("forces read");
    let mut want: Vec<(usize, usize)> = f.stems.clone();
    want.extend(f.loops[0].pairs());
    want.sort_unstable();
    assert_eq!(traps, want, "every stem and loop pair, once");
    let pk = crate::io::pyfurnace_pk::read_pseudoknots(&p.txt).expect("txt reads");
    assert_eq!(pk.kissing_loops.len(), 1);
    assert_eq!(
        (
            pk.kissing_loops[0].key.as_str(),
            pk.kissing_loops[0].fwd_range,
            pk.kissing_loops[0].rev_range
        ),
        ("1", (5, 10), (16, 21))
    );
    assert_eq!(pk.incomplete.len(), 1, "the connector half");
    assert_eq!(pk.incomplete[0].0, "site_a");
    assert_eq!(pk.sequence.as_deref(), Some("GCGCAGAGGUAAGCGC&UACCUCAAAGGG"));
    assert_eq!(pk.structure.as_deref(), Some("((((.[[[[[[.))))&]]]]]]......"));
    let (strands, _) = crate::model::strands::Strands::resolve(Some(&p.top), Some(&p.txt), 28)
        .expect("strands agree");
    assert_eq!(strands.lengths(), [16, 12]);
    let strands_seq = crate::io::top::read_strand_sequences_iupac(&p.top);
    assert_eq!(
        strands_seq,
        ["GCGCAGAGGUAAGCGC", "UACCUCAAAGGG"],
        "the .top reads without its type tags"
    );
}

#[test]
fn inconsistent_inputs_are_refused() {
    let f = fixture();
    let dir = scratch("refuse");
    let mut d = out(&f);
    d.strand_lengths = &[16, 11];
    assert!(write_design(&dir, &d).is_err(), "strands must cover the sequence");
    let short = &f.site[..27];
    let mut d = out(&f);
    d.site_nm = short;
    assert!(write_design(&dir, &d).is_err(), "one frame per nucleotide");
}
