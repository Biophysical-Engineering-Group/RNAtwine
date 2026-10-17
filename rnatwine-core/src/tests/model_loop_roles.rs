use super::*;

/// A loop under the `"drawn"` rule: at its default unless `role` differs (given).
fn info(key: &str, drawn_nm: f64, role: Role) -> LoopInfo {
    let default = default_role(LoopRoleDefault::Drawn, drawn_nm, false);
    LoopInfo {
        key: key.into(),
        bp: 6,
        drawn_nm,
        default,
        role,
        source: if Some(role) == default { Source::Default } else { Source::Given },
        halves: [(0, 5), (20, 25)],
        declared: [(0, 5), (20, 25)],
    }
}

/// A loop the `"ask"` rule leaves undecided: no default, the provisional role in force.
fn undecided_info(key: &str, drawn_nm: f64) -> LoopInfo {
    LoopInfo {
        key: key.into(),
        bp: 6,
        drawn_nm,
        default: None,
        role: provisional_role(drawn_nm),
        source: Source::Undecided,
        halves: [(219, 224), (483, 488)],
        declared: [(219, 224), (483, 488)],
    }
}

#[test]
fn the_drawn_rule_opens_only_loops_drawn_wide_apart() {
    for joined in [false, true] {
        assert_eq!(default_role(LoopRoleDefault::Drawn, 0.6, joined), Some(Role::Close));
        assert_eq!(
            default_role(LoopRoleDefault::Drawn, 9.7, joined),
            Some(Role::Close),
            "a loop drawn under the cutoff closes, joined or not"
        );
        assert_eq!(
            default_role(LoopRoleDefault::Drawn, 12.2, joined),
            Some(Role::Open),
            "a loop drawn past the cutoff opens"
        );
        assert_eq!(
            default_role(LoopRoleDefault::Close, 150.0, joined),
            Some(Role::Close),
            "legacy closes every loop"
        );
    }
}

#[test]
fn the_ask_rule_closes_up_to_the_clasp_joins_what_the_run_joins_and_asks_for_the_rest() {
    let ask = LoopRoleDefault::Ask;
    assert_eq!(CLOSE_LOOP_NM, 4.15);
    // drawn closed, and the deposited barrel tile's clasp at 4.148 nm: close, joined or not
    for d in [0.6, 4.148, 4.15] {
        assert_eq!(default_role(ask, d, false), Some(Role::Close), "{d} nm");
        assert_eq!(default_role(ask, d, true), Some(Role::Close), "{d} nm joined");
    }
    // wider: a join when the run joins it across copies, otherwise no role
    for d in [4.151, 9.644, 9.912, 12.2, 150.0] {
        assert_eq!(default_role(ask, d, true), Some(Role::Join), "{d} nm joined");
        assert_eq!(default_role(ask, d, false), None, "{d} nm alone");
    }
    // a loop whose halves could not be measured is asked about, never closed silently
    assert_eq!(default_role(ask, f64::NAN, false), None);
}

#[test]
fn an_undecided_loop_is_built_with_the_drawn_rule_role_where_nothing_is_solved() {
    assert_eq!(provisional_role(9.644), Role::Close);
    assert_eq!(provisional_role(10.0), Role::Close);
    assert_eq!(provisional_role(12.2), Role::Open);
    let l = undecided_info("4", 9.644);
    assert!(l.undecided() && !l.changed(), "no default to differ from");
    let u = undecided_lines(&[info("0_1", 0.6, Role::Close), l]);
    assert_eq!(u, ["loop \"4\": 6 bp, halves nt 219-224 / 483-488, drawn 9.644 nm apart"]);
}

#[test]
fn a_loops_table_round_trips_and_refuses_an_unknown_role() {
    let mut r = Roles::new();
    r.insert("1".into(), Role::Close);
    r.insert("0_2".into(), Role::Join);
    r.insert("2".into(), Role::Open);
    assert_eq!(roles_from_toml(&roles_to_toml(&r)).expect("round trip"), r);
    let mut bad = toml::Table::new();
    bad.insert("1".into(), toml::Value::String("closed".into()));
    let e = roles_from_toml(&bad).expect_err("not a role").to_string();
    assert!(e.contains("\"1\"") && e.contains("close"), "{e}");
    let mut num = toml::Table::new();
    num.insert("1".into(), toml::Value::Integer(1));
    assert!(roles_from_toml(&num).is_err());
}

#[test]
fn skip_keys_name_every_unclosed_loop_under_both_spellings() {
    let l = vec![
        info("1", 12.0, Role::Open),
        info("2", 13.0, Role::Join),
        info("0_1", 0.6, Role::Close),
    ];
    assert_eq!(skip_keys(&l, 1), vec!["1".to_string(), "2".to_string()]);
    let s = skip_keys(&l, 3);
    for k in ["1", "1#0", "1#1", "1#2", "2", "2#0", "2#2"] {
        assert!(s.iter().any(|x| x == k), "{k} missing from {s:?}");
    }
    assert!(!s.iter().any(|x| x.starts_with("0_1")), "a closing loop is never skipped");
}

#[test]
fn decisions_come_first_widest_first_and_the_rest_keep_their_order() {
    let l = vec![
        info("0_1", 0.6, Role::Close),
        info("1", 12.0, Role::Open),
        info("0_2", 0.6, Role::Open), // drawn closed but changed: a decision
        info("3", 150.0, Role::Close), // drawn open, set to close: still a decision
        info("0_3", 0.6, Role::Close),
    ];
    let (top, rest) = decision_order(&l);
    assert_eq!(top, vec![3, 1, 2]);
    assert_eq!(rest, vec![0, 4]);
    // undecided loops lead, whatever their width
    let mut l2 = l.clone();
    l2.push(undecided_info("4", 9.644));
    let (top, rest) = decision_order(&l2);
    assert_eq!(top, vec![5, 3, 1, 2]);
    assert_eq!(rest, vec![0, 4]);
}

#[test]
fn only_drawn_open_or_unclosed_loops_are_saved() {
    let l = vec![
        info("0_1", 0.6, Role::Close),
        info("1", 12.0, Role::Open),
        info("3", 150.0, Role::Close),
        info("0_2", 0.6, Role::Join),
    ];
    let s = roles_to_save(&l);
    assert_eq!(s.len(), 3);
    assert_eq!(
        s["3"],
        Role::Close,
        "a drawn-open loop set to close is written, or it would reopen"
    );
    assert!(!s.contains_key("0_1"));
    // an undecided loop has no role to write, and a run's join is the run's, not the design's
    let mut joined = info("8", 9.912, Role::Join);
    joined.source = Source::Joined;
    let s = roles_to_save(&[undecided_info("4", 9.644), joined, info("1", 12.0, Role::Open)]);
    assert_eq!(s.keys().collect::<Vec<_>>(), ["1"]);
}

#[test]
fn the_tsv_lists_every_loop_in_declaration_order_with_its_halves() {
    let mut l = vec![info("0_1", 0.6, Role::Close), info("1", 12.25, Role::Close)];
    // Loop 0_1 declares its later range as ind_fwd, as Pentagon_tile's loops do: `a`/`b` keep
    // index order and `fwd`/`rev` the declaration's.
    l[0].halves = [(10, 15), (40, 45)];
    l[0].declared = [(40, 45), (10, 15)];
    l[1].halves = [(3, 8), (90, 95)];
    l[1].declared = [(3, 8), (90, 95)];
    let t = loops_tsv(&l);
    let rows: Vec<Vec<&str>> = t.lines().map(|r| r.split('\t').collect()).collect();
    assert_eq!(rows.len(), 3, "a header and one row per loop, drawn-closed loops included");
    assert_eq!(
        rows[0],
        [
            "key",
            "bp",
            "drawn_nm",
            "default",
            "role",
            "source",
            "a_start",
            "a_end",
            "b_start",
            "b_end",
            "fwd_start",
            "fwd_end",
            "rev_start",
            "rev_end"
        ]
    );
    assert_eq!(
        rows[1],
        [
            "0_1", "6", "0.600", "close", "close", "default", "10", "15", "40", "45", "40", "45",
            "10", "15"
        ]
    );
    assert_eq!(
        rows[2],
        ["1", "6", "12.250", "open", "close", "given", "3", "8", "90", "95", "3", "8", "90", "95"]
    );
    // under "ask": no default, no role
    let t = loops_tsv(&[undecided_info("4", 9.644)]);
    let row: Vec<&str> = t.lines().nth(1).expect("a row").split('\t').collect();
    assert_eq!(&row[..6], ["4", "6", "9.644", "ask", "undecided", "undecided"]);
}
