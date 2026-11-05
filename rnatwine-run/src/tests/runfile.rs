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
        assembly: None,
        roles: None,
        phase_held: None,
        start_at_minimum: None,
        pos,
        pos_built: built,
        summary: Summary {
            n_nt: 2,
            energy: 4_571.573_056,
            termination: "abnormal".into(),
            stalled: false,
            grad_ratio: 2.3e-4,
            grad_inf_pn: 4.6e-2,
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
            barriers: Some(vec![
                BarrierRow {
                    term: "twist".into(),
                    n: 3,
                    quantity: "rung_perp_nm".into(),
                    reading: 0.199_481_234_567_8,
                    top: 0.2,
                },
                BarrierRow {
                    term: "curl".into(),
                    n: 1,
                    quantity: "facing_perp_nm".into(),
                    reading: 1.0 / 3.0 * 0.6,
                    top: 0.2,
                },
            ]),
            rmsd_nm: 0.916_181,
            stacks: (1, 32),
            winding_defects: Some(2),
            solve_s: 1.3,
            ramp: vec![
                RampRow {
                    scale: 1e-3,
                    n_iter: 3000,
                    energy: 1.464,
                    termination: "iteration_cap".into(),
                },
                RampRow {
                    scale: 1e-2,
                    n_iter: 2517,
                    energy: 3.132,
                    termination: "converged".into(),
                },
            ],
        },
    }
}

#[test]
fn conditioning_barriers_round_trip_and_an_old_header_without_them_reads_as_unmeasured() {
    let r = sample();
    let p = tmp("barrier");
    r.save(&p).expect("save");
    let back = RunFile::load(&p).expect("load");
    assert_eq!(back.summary.barriers, r.summary.barriers, "every row, readings bit for bit");
    assert_eq!(
        BarrierRow::line(back.summary.barriers.as_deref().expect("measured")),
        "4 record(s) with W < 1 (twist: 3, rung_perp_nm 0.1995 vs 0.2000; curl: 1, \
         facing_perp_nm 0.2000 vs 0.2000)"
    );
    // None at a barrier is a measured zero, not an absent count.
    let mut z = sample();
    z.summary.barriers = Some(Vec::new());
    let pz = tmp("barrier_zero");
    z.save(&pz).expect("save");
    assert_eq!(RunFile::load(&pz).expect("load").summary.barriers, Some(Vec::new()));
    // A header written before the count existed carries neither key.
    let mut header = r.header_toml();
    let sum = header.get_mut("summary").and_then(toml::Value::as_table_mut).expect("summary");
    sum.remove("n_barrier");
    sum.remove("barrier");
    let old = RunFile::from_header(&header).expect("an old header");
    assert_eq!(old.summary.barriers, None);
    let _ = std::fs::remove_file(&p);
    let _ = std::fs::remove_file(&pz);
}

#[test]
fn ramp_stages_round_trip_and_an_old_header_without_them_reads_as_none_taken() {
    let r = sample();
    let p = tmp("ramp");
    r.save(&p).expect("save");
    let back = RunFile::load(&p).expect("load");
    assert_eq!(back.summary.ramp, r.summary.ramp);
    // A header written before the ramp existed carries no `ramp` array.
    let mut header = r.header_toml();
    let sum = header.get_mut("summary").and_then(toml::Value::as_table_mut).expect("summary");
    assert!(sum.remove("ramp").is_some());
    assert!(sum.remove("stalled").is_some() && sum.remove("grad_ratio").is_some());
    assert!(sum.remove("winding_defects").is_some());
    let old = RunFile::from_header(&header).expect("an old header still loads");
    assert!(old.summary.ramp.is_empty());
    assert!(!old.summary.stalled && old.summary.grad_ratio.is_nan());
    assert_eq!(old.summary.winding_defects, None, "an old file does not claim zero defects");
    assert_eq!(old.summary.termination_label(), "abnormal");
    let mut stalled = r.summary.clone();
    stalled.termination = "converged".into();
    stalled.stalled = true;
    assert_eq!(stalled.termination_label(), "converged (stalled: grad ratio 2.3e-4)");
    let _ = std::fs::remove_file(&p);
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

#[test]
fn a_run_saved_with_a_since_retired_flag_still_opens() {
    // A saved run records every flag it ran with. One retired later is dropped on reload
    // (a record, not a request), where a config naming it is refused.
    let r = sample();
    let mut header = r.header_toml();
    let flags = header.get_mut("flags").and_then(toml::Value::as_table_mut).expect("[flags]");
    for (name, _) in rnatwine_core::config::RETIRED_FLAGS {
        // Each at the value a run saved before its retirement recorded.
        let v = match name {
            "min_kl_bp" => toml::Value::Integer(6),
            "rigid_seed_maxiter" => toml::Value::Integer(400_000),
            "akl_pairing_repair" => toml::Value::Boolean(true),
            _ => toml::Value::Boolean(false),
        };
        flags.insert(name.into(), v);
    }
    let back = RunFile::from_header(&header).expect("an old run still opens");
    assert_eq!(back.flags, r.flags);
}

#[test]
fn an_assembly_and_its_given_roles_survive_the_round_trip_and_an_old_header_reads_as_one_copy() {
    use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};
    use rnatwine_core::model::junction_state::JunctionPivot;
    use rnatwine_core::model::loop_roles::Role;
    let site = |copy| JoinSite { copy, site: "K".into() };
    let spec = AssemblySpec {
        copies: 2,
        joins: vec![Join { a: site(0), b: site(1) }, Join { a: site(1), b: site(0) }],
        lattice: None,
        pivots: vec![JunctionPivot { steps: [3, 4, 9, 10], turn: -1 }],
        per_copy: Vec::new(),
    };
    let mut r = sample();
    r.assembly = Some(spec.clone());
    r.roles = Some([("L".to_string(), Role::Open)].into_iter().collect());
    let p = tmp("assembly");
    r.save(&p).expect("save");
    let back = RunFile::load(&p).expect("load");
    assert_eq!(back.assembly.as_ref(), Some(&spec), "the joins and the kept junction state");
    assert_eq!(back.roles, r.roles);
    // A file written before either was recorded: one copy, no roles given.
    let old = sample();
    old.save(&p).expect("save");
    let back = RunFile::load(&p).expect("load");
    assert_eq!((back.assembly, back.roles), (None, None));
    std::fs::remove_file(&p).ok();
}

#[test]
fn a_start_at_a_minimum_survives_the_round_trip_with_the_schedule_it_skipped() {
    use crate::runfile::StartAtMinimum;
    let mut r = sample();
    r.phase_held = Some(Vec::new());
    r.start_at_minimum = Some(StartAtMinimum {
        grad_inf_pn: 4.25e-4,
        stop_pn: 1.0e-3,
        skipped: vec!["phase gate".into(), "cage ramp".into()],
    });
    let p = tmp("start_at_minimum");
    r.save(&p).expect("save");
    let back = RunFile::load(&p).expect("load");
    assert_eq!(back.start_at_minimum, r.start_at_minimum);
    assert_eq!(back.phase_held, Some(Vec::new()));
    // A file written before it was recorded reads as a run that took its schedule.
    sample().save(&p).expect("save");
    assert_eq!(RunFile::load(&p).expect("load").start_at_minimum, None);
    std::fs::remove_file(&p).ok();
}

#[test]
fn a_score_takes_the_junction_state_the_run_kept_unless_the_config_names_one() {
    use rnatwine_core::model::assembly::{AssemblySpec, Join, JoinSite};
    use rnatwine_core::model::junction_state::JunctionPivot;
    let site = |copy| JoinSite { copy, site: "5".to_string() };
    let dimer = AssemblySpec {
        copies: 2,
        joins: vec![Join { a: site(0), b: site(1) }, Join { a: site(1), b: site(0) }],
        ..AssemblySpec::default()
    };
    let kept = JunctionPivot { steps: [474, 505, 542, 566], turn: 1 };
    let other = JunctionPivot { steps: [474, 505, 542, 566], turn: -1 };
    let run = AssemblySpec { pivots: vec![kept], ..dimer.clone() };
    // The config's [assembly] without a pivot: the run's state.
    let (a, line) = assembly_for_score(Some(dimer.clone()), Some(&run));
    assert_eq!(a.expect("an assembly").pivots, vec![kept]);
    assert!(line.expect("a line").contains("the state the run kept"));
    // The same joins in another order are the same assembly.
    let reversed =
        AssemblySpec { joins: dimer.joins.iter().rev().cloned().collect(), ..dimer.clone() };
    assert_eq!(assembly_for_score(Some(reversed), Some(&run)).0.expect("one").pivots, vec![kept]);
    // A pivot the config names wins.
    let named = AssemblySpec { pivots: vec![other], ..dimer.clone() };
    assert_eq!(assembly_for_score(Some(named), Some(&run)).0.expect("one").pivots, vec![other]);
    // No config: the run's whole [assembly].
    assert_eq!(assembly_for_score(None, Some(&run)).0, Some(run.clone()));
    // Another assembly than the run's: the config's, drawn, and said so.
    let three = AssemblySpec { copies: 3, ..dimer.clone() };
    let (a, line) = assembly_for_score(Some(three.clone()), Some(&run));
    assert_eq!(a, Some(three));
    assert!(line.expect("a line").contains("not the run's"));
    // Coordinates that are not a run file: the config's as it is.
    assert_eq!(assembly_for_score(Some(dimer.clone()), None), (Some(dimer), None));
}
