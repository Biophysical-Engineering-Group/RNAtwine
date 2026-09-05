use super::*;

fn sample() -> RunFile {
    // Coordinates chosen to be hostile to a decimal round trip: values whose
    // shortest decimal representation is long, and a subnormal-adjacent one.
    let pos = Positions::from_rows(&[
        [0.1 + 0.2, 1.0 / 3.0, std::f64::consts::PI],
        [-1.234_567_890_123_456_7e-3, 9.876_543_210_987_654e2, 1e-300],
    ]);
    let built = Positions::from_rows(&[[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]]);
    RunFile {
        design: "sample".into(),
        dat: PathBuf::from("/d/sample.dat"),
        forces: PathBuf::from("/d/sample_forces.txt"),
        txt: PathBuf::from("/d/sample.txt"),
        reference: Some((PathBuf::from("/d/ref.dat"), PathBuf::from("/d/ref.txt"))),
        flags: Flags::adopted(),
        pos,
        pos_built: built,
        summary: Summary {
            n_nt: 2,
            energy: 4571.573_056,
            termination: "abnormal".into(),
            n_iter: 6609,
            kl_formed: (0, 5),
            kl_detail: vec![
                KlRow {
                    key: "0_1".into(),
                    gap_ang: 10.031,
                    twist_error_deg: 17.283,
                    formed: false,
                    was_closed: true,
                },
                KlRow {
                    key: "0_5".into(),
                    gap_ang: 9.780,
                    twist_error_deg: 80.612,
                    formed: false,
                    was_closed: false,
                },
            ],
            n_clashes_045: 1,
            n_contacts_soft: 7,
            rmsd_nm: 0.916_181,
            stacks: (1, 32),
            solve_s: 1.3,
        },
    }
}

fn tmp(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("rnatwine_runfile_{name}.rtrun"))
}

#[test]
fn coordinates_round_trip_bit_for_bit() {
    // Binary storage avoids a decimal round trip perturbing reloaded metrics from the original solve.
    let r = sample();
    let p = tmp("bits");
    r.save(&p).expect("save");
    let back = RunFile::load(&p).expect("load");
    for (a, b) in r.pos.as_slice().iter().zip(back.pos.as_slice()) {
        assert_eq!(a.to_bits(), b.to_bits(), "{a} != {b}");
    }
    for (a, b) in r.pos_built.as_slice().iter().zip(back.pos_built.as_slice()) {
        assert_eq!(a.to_bits(), b.to_bits());
    }
    std::fs::remove_file(&p).ok();
}

#[test]
fn the_config_and_every_metric_survive_the_round_trip() {
    let r = sample();
    let p = tmp("meta");
    r.save(&p).expect("save");
    let back = RunFile::load(&p).expect("load");
    assert_eq!(back.design, r.design);
    assert_eq!(back.dat, r.dat);
    assert_eq!(back.reference, r.reference);
    // The flags come back through the real validated reader.
    assert_eq!(back.flags, r.flags);
    assert_eq!(back.summary, r.summary);
    // Termination is preserved as a caveat, not collapsed to a boolean.
    assert_eq!(back.summary.termination, "abnormal");
    // The two KL populations stay separate: 17.283 and 80.612, never a mean.
    assert_eq!(back.summary.kl_detail.len(), 2);
    assert!((back.summary.kl_detail[1].twist_error_deg - 80.612).abs() < 1e-12);
    std::fs::remove_file(&p).ok();
}

#[test]
fn a_truncated_coordinate_block_is_refused_rather_than_read_short() {
    let r = sample();
    let p = tmp("trunc");
    r.save(&p).expect("save");
    let mut raw = std::fs::read(&p).expect("read");
    raw.truncate(raw.len() - 8);
    std::fs::write(&p, &raw).expect("write");
    let e = RunFile::load(&p).expect_err("must refuse");
    assert!(format!("{e}").contains("coordinate block"), "{e}");
    std::fs::remove_file(&p).ok();
}

#[test]
fn a_foreign_file_is_refused_by_magic() {
    let p = tmp("foreign");
    std::fs::write(&p, b"NOT-A-RUN 9\n3\nabc").expect("write");
    let e = RunFile::load(&p).expect_err("must refuse");
    assert!(format!("{e}").contains("run file"), "{e}");
    std::fs::remove_file(&p).ok();
}

#[test]
fn a_half_present_reference_pair_is_refused() {
    // A header naming only one half of a KL-template reference pair must be refused, not half-honoured; edited via toml::Table since the file mixes text and raw f64 bytes.
    let r = sample();
    let mut header = r.header_toml();
    header
        .get_mut("design")
        .and_then(toml::Value::as_table_mut)
        .expect("[design]")
        .remove("reference_txt");
    let e = RunFile::from_header(&header).expect_err("must refuse a half-present reference");
    let m = format!("{e}");
    assert!(m.contains("reference_dat"), "{m}");

    // The other half, symmetrically.
    let mut header = r.header_toml();
    header
        .get_mut("design")
        .and_then(toml::Value::as_table_mut)
        .expect("[design]")
        .remove("reference_dat");
    assert!(RunFile::from_header(&header).is_err());

    // Both absent is the normal case for a design with its own template.
    let mut header = r.header_toml();
    let d = header.get_mut("design").and_then(toml::Value::as_table_mut).expect("[design]");
    d.remove("reference_dat");
    d.remove("reference_txt");
    let ok = RunFile::from_header(&header).expect("no reference at all is fine");
    assert_eq!(ok.reference, None);
}

#[test]
fn a_header_whose_flags_are_not_a_valid_config_is_refused() {
    // Reload goes through the real config reader, so an out-of-scope header flag must fail like a config file would.
    let r = sample();
    let mut header = r.header_toml();
    header
        .get_mut("flags")
        .and_then(toml::Value::as_table_mut)
        .expect("[flags]")
        .insert("dovetail_braces".into(), toml::Value::Boolean(false));
    let e = RunFile::from_header(&header).expect_err("must refuse");
    assert!(format!("{e}").contains("dovetail_braces"), "{e}");
}
