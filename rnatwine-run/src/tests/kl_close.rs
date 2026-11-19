use super::*;
use rnatwine_core::model::loop_roles::Source;

fn lp(key: &str, drawn_nm: f64, role: Role) -> LoopInfo {
    LoopInfo {
        key: key.into(),
        bp: 6,
        drawn_nm,
        default: Some(role),
        role,
        source: Source::Given,
        halves: [(0, 5), (10, 15)],
        declared: [(0, 5), (10, 15)],
    }
}

#[test]
fn the_clasps_are_the_closing_loops_drawn_open_nearest_first_ties_in_design_order() {
    let loops = [
        lp("pre", 0.6, Role::Close),
        lp("1", 150.2, Role::Close),
        lp("2", 150.1, Role::Close),
        lp("open", 80.0, Role::Open),
        lp("3", 150.1, Role::Close),
        lp("join", 40.0, Role::Join),
    ];
    let drawn = |l: &LoopInfo| l.drawn_nm;
    let (order, how) = clasp_order(&loops, &drawn, "").unwrap();
    let keys: Vec<&str> = order.iter().map(|o| o.0.as_str()).collect();
    assert_eq!(keys, ["2", "3", "1"]);
    assert_eq!(how, "nearest first");
    // Named keys first, in their order; the rest after, nearest first.
    let (order, how) = clasp_order(&loops, &drawn, " 1 ,3").unwrap();
    let keys: Vec<&str> = order.iter().map(|o| o.0.as_str()).collect();
    assert_eq!((keys, how), (vec!["1", "3", "2"], "kl_close_keys"));
    // A key that is not a clasp is refused, naming the clasps.
    let e = clasp_order(&loops, &drawn, "1,pre").unwrap_err().to_string();
    assert!(e.contains("\"pre\"") && e.contains("1, 2, 3"), "{e}");
    // A clasp the run's start has already closed is not ordered.
    let start = |l: &LoopInfo| if l.key == "2" { 0.7 } else { l.drawn_nm };
    let (order, _) = clasp_order(&loops, &start, "").unwrap();
    assert_eq!(order.iter().map(|o| o.0.as_str()).collect::<Vec<_>>(), ["3", "1"]);
}

#[test]
fn the_halves_separation_is_between_their_centres() {
    let pos =
        Positions::from_rows(&[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 4.0, 0.0], [2.0, 4.0, 0.0]]);
    assert_eq!(halves_apart_nm(&pos, [(0, 1), (2, 3)]), Some(4.0));
    assert_eq!(halves_apart_nm(&pos, [(0, 1), (2, 9)]), None);
}

#[test]
fn the_report_names_the_order_each_stage_and_any_fallback() {
    let r = KlClose {
        order: vec![("1".into(), 150.2), ("2".into(), 150.1)],
        chosen_by: "kl_close_keys",
        stages: vec![Stage {
            active: vec!["1".into()],
            energy: 12.5,
            termination: "converged".into(),
            iterations: 900,
            solve_s: 3.0,
            gap_ang: 10.1,
            gap_target_ang: 10.0,
            twist_error_deg: 0.4,
            formed: true,
            seated: true,
        }],
        note: None,
    };
    let l = r.lines();
    assert!(
        l[0].contains("1 (150.2 nm apart), 2 (150.1 nm apart)") && l[0].contains("kl_close_keys")
    );
    assert!(
        l[1].starts_with("stage 1 [1]")
            && l[1].contains("not comparable")
            && l[1].ends_with("formed")
    );
}
