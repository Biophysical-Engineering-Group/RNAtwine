use super::*;

fn info(key: &str, drawn_nm: f64, role: Role) -> LoopInfo {
    let default = default_role(LoopRoleDefault::Drawn, drawn_nm);
    LoopInfo {
        key: key.into(),
        bp: 6,
        drawn_nm,
        default,
        role,
        source: if role == default { Source::Default } else { Source::Given },
        halves: [(0, 5), (20, 25)],
    }
}

#[test]
fn the_default_rule_opens_only_loops_drawn_wide_apart() {
    assert_eq!(default_role(LoopRoleDefault::Drawn, 0.6), Role::Close);
    assert_eq!(
        default_role(LoopRoleDefault::Drawn, 9.7),
        Role::Close,
        "a loop drawn under the cutoff closes"
    );
    assert_eq!(
        default_role(LoopRoleDefault::Drawn, 12.2),
        Role::Open,
        "a loop drawn past the cutoff opens"
    );
    assert_eq!(
        default_role(LoopRoleDefault::Close, 150.0),
        Role::Close,
        "legacy closes every loop"
    );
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
}

#[test]
fn the_tsv_lists_every_loop_in_declaration_order_with_its_halves() {
    let mut l = vec![info("0_1", 0.6, Role::Close), info("1", 12.25, Role::Close)];
    l[0].halves = [(10, 15), (40, 45)];
    l[1].halves = [(3, 8), (90, 95)];
    let t = loops_tsv(&l);
    let rows: Vec<Vec<&str>> = t.lines().map(|r| r.split('\t').collect()).collect();
    assert_eq!(rows.len(), 3, "a header and one row per loop, drawn-closed loops included");
    assert_eq!(
        rows[0],
        [
            "key", "bp", "drawn_nm", "default", "role", "source", "a_start", "a_end", "b_start",
            "b_end"
        ]
    );
    assert_eq!(rows[1], ["0_1", "6", "0.600", "close", "close", "default", "10", "15", "40", "45"]);
    assert_eq!(rows[2], ["1", "6", "12.250", "open", "close", "given", "3", "8", "90", "95"]);
}
