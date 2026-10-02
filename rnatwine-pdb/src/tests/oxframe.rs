use super::*;

fn frame(site: Vec3, turn: f64) -> Frame {
    // A frame turned by `turn` about an oblique axis, so no axis coincides with x, y or z.
    let (s, c) = turn.sin_cos();
    let a1 = [c, s * 0.6, s * 0.8];
    let a3 = [-s, c * 0.6, c * 0.8];
    Frame { site, a1, a3, fit_rms: 0.0, n_fit: 0 }
}

fn close(a: Vec3, b: Vec3, tol: f64) -> bool {
    (0..3).all(|k| (a[k] - b[k]).abs() < tol)
}

#[test]
fn a_placed_template_fits_back_to_its_own_frame_for_every_base() {
    for (b, turn) in [('A', 0.3), ('C', 1.1), ('G', 2.0), ('U', -0.7)] {
        let f = frame([12.5, -4.0, 33.0], turn);
        let atoms = place(b, &f);
        assert_eq!(atoms.len(), template(b).unwrap().len(), "{b}: every heavy atom placed");
        let g = fit(b, &atoms).unwrap_or_else(|| panic!("{b}: fits"));
        assert!(close(g.site, f.site, 1e-9), "{b}: site {:?} vs {:?}", g.site, f.site);
        assert!(close(g.a1, f.a1, 1e-9) && close(g.a3, f.a3, 1e-9), "{b}: orientation");
        assert!(g.fit_rms < 1e-9 && g.n_fit == fit_atoms(b).len(), "{b}: exact fit on all atoms");
    }
}

#[test]
fn the_frame_follows_the_base_whatever_the_backbone_does() {
    let f = frame([0.0, 0.0, 0.0], 0.9);
    let mut atoms = place('G', &f);
    for (n, x) in &mut atoms {
        if matches!(n.as_str(), "P" | "OP1" | "OP2" | "O5'" | "C5'" | "O3'") {
            x[0] += 1.5;
            x[2] -= 0.8;
        }
    }
    let g = fit('G', &atoms).expect("fits");
    assert!(close(g.site, f.site, 1e-9), "the backbone is not a fit atom");
}

#[test]
fn too_few_base_atoms_give_no_frame_and_an_unknown_base_has_no_template() {
    let atoms: Residue = place('U', &frame([1.0, 2.0, 3.0], 0.2))
        .into_iter()
        .filter(|(n, _)| matches!(n.as_str(), "N1" | "C2" | "P"))
        .collect();
    assert!(fit('U', &atoms).is_none(), "two fit atoms are not a frame");
    assert!(template('T').is_none() && fit('N', &atoms).is_none());
}

#[test]
fn placement_takes_a3_perpendicular_to_a1() {
    // A configuration's a3 is not always exactly perpendicular to a1.
    let f =
        Frame { site: [0.0; 3], a1: [1.0, 0.0, 0.0], a3: [0.05, 0.0, 1.0], fit_rms: 0.0, n_fit: 0 };
    let g = fit('A', &place('A', &f)).expect("fits");
    assert!(close(g.a1, [1.0, 0.0, 0.0], 1e-9) && close(g.a3, [0.0, 0.0, 1.0], 1e-9));
}

#[test]
fn a_moved_backbone_shows_in_the_placement_rms_but_not_the_frame() {
    let f = frame([3.0, 1.0, -2.0], 0.4);
    let exact = place('C', &f);
    assert!(placement_rms('C', &f, &exact).expect("placed") < 1e-9);
    let mut moved = exact.clone();
    for (n, x) in &mut moved {
        if n == "P" || n == "OP1" {
            x[1] += 1.0;
        }
    }
    let g = fit('C', &moved).expect("fits");
    assert!(g.fit_rms < 1e-9, "the base did not move");
    assert!(placement_rms('C', &g, &moved).expect("placed") > 0.2, "the backbone did");
}

#[test]
fn a_pseudouridine_reads_with_the_frame_of_the_uridine_it_stands_in_for() {
    let frame = Frame {
        site: [1.0, -2.0, 0.5],
        a1: [0.0, 1.0, 0.0],
        a3: [0.6, 0.0, 0.8],
        fit_rms: 0.0,
        n_fit: 0,
    };
    let u = place('U', &frame);
    // the same atoms labelled as a pseudouridine labels them (N1<->C5, C2<->C4, O2<->O4)
    let relabel = |n: &str| match n {
        "N1" => "C5".to_string(),
        "C5" => "N1".to_string(),
        "C2" => "C4".to_string(),
        "C4" => "C2".to_string(),
        "O2" => "O4".to_string(),
        "O4" => "O2".to_string(),
        o => o.to_string(),
    };
    let psi: crate::residues::Residue = u.iter().map(|(n, x)| (relabel(n), *x)).collect();
    let read = |name: &str, atoms: &crate::residues::Residue| crate::pdbread::ReadResidue {
        id: crate::pdbread::SourceId {
            chain: "A".into(),
            number: 1,
            icode: ' ',
            name: name.into(),
        },
        base: 'U',
        atoms: atoms.clone(),
    };
    for name in ["PSU", "B8H"] {
        let f = fit_read(&read(name, &psi)).unwrap();
        assert!(f.fit_rms < 1e-9, "{name}: {}", f.fit_rms);
        assert!(
            (0..3)
                .all(|k| (f.a3[k] - frame.a3[k]).abs() < 1e-9
                    && (f.a1[k] - frame.a1[k]).abs() < 1e-9),
            "{name}"
        );
    }
    // fitted by its own names, the turned-over ring reads with its stacking direction reversed
    let wrong = fit('U', &psi).unwrap();
    assert!(
        wrong.a3[0] * frame.a3[0] + wrong.a3[1] * frame.a3[1] + wrong.a3[2] * frame.a3[2] < 0.0
    );
    // a uridine is fitted as before
    assert_eq!(fit_read(&read("U", &u)).unwrap().a3, fit('U', &u).unwrap().a3);
    assert_eq!(crate::pdbread::parent_base("B8H"), Some(('U', true)));
}
