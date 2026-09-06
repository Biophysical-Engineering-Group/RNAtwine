use super::*;

/// A scratch directory this test owns, removed on the way in so a previous
/// run cannot make a stale file look like a result.
fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rnatwine-registry-{tag}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("scratch dir");
    d
}

/// The three files a design is, with a dot-bracket that decides whether it
/// can source its own template.
fn write_design(dir: &Path, name: &str, n: usize, closed: bool) {
    std::fs::create_dir_all(dir).expect("design dir");
    let mut dat = String::from("t = 0\nb = 100 100 100\nE = 0 0 0\n");
    for _ in 0..n {
        dat.push_str("0 0 0 1 0 0 0 0 1 0 0 0 0 0 0\n");
    }
    std::fs::write(dir.join(format!("{name}.dat")), dat).expect("dat");
    std::fs::write(dir.join(format!("{name}_forces.txt")), "").expect("forces");
    let structure =
        if closed { "((((((......))))))[[[[[[......]]]]]]" } else { "((((((......))))))" };
    std::fs::write(
        dir.join(format!("{name}.txt")),
        format!(">{name}\nSequence:\nN\nStructure:\n{structure}\nPseudoknots info:\n{{}}\n"),
    )
    .expect("txt");
}

#[test]
fn unset_and_empty_resolve_to_no_designs_rather_than_an_error() {
    assert!(Registry::resolve("").is_none());
    assert!(Registry::resolve("   ").is_none());
}

#[test]
fn a_path_that_does_not_exist_is_ignored_not_fatal() {
    let d = scratch("missing");
    write_design(&d.join("alpha"), "alpha", 20, true);
    let spec = format!("/no/such/path{SEP}{}", d.display());
    let r = Registry::resolve(&spec).expect("the real root still resolves");
    assert_eq!(r.names(), vec!["alpha"]);
}

#[test]
fn both_layouts_resolve_from_one_root() {
    let d = scratch("layouts");
    write_design(&d.join("nested"), "nested", 20, true);
    write_design(&d, "flat", 20, true);
    let r = Registry::resolve(&d.display().to_string()).expect("designs");
    assert_eq!(r.names(), vec!["flat", "nested"]);
}

#[test]
fn an_incomplete_triple_is_not_a_design() {
    let d = scratch("incomplete");
    std::fs::write(d.join("half.dat"), "t = 0\nb = 1 1 1\nE = 0 0 0\n").expect("dat");
    assert!(Registry::resolve(&d.display().to_string()).is_none());
}

#[test]
fn a_registry_file_supplies_roots_and_the_reference_mapping() {
    let d = scratch("regfile");
    write_design(&d.join("data").join("base"), "base", 20, true);
    write_design(&d.join("data").join("variant"), "variant", 40, false);
    let f = d.join("designs.toml");
    std::fs::write(&f, "roots = [\"data\"]\n[references]\nvariant = \"base\"\n")
        .expect("registry file");
    let r = Registry::resolve(&f.display().to_string()).expect("designs");
    assert_eq!(r.names(), vec!["base", "variant"]);
    let (rd, _) = r.reference_for("variant").expect("variant takes a reference");
    assert!(rd.ends_with("base.dat"), "{}", rd.display());
}

#[test]
fn an_unparseable_registry_file_falls_back_to_its_own_directory() {
    // Not TOML; must resolve to the file's own directory, not an error.
    let d = scratch("pyfile");
    write_design(&d.join("alpha"), "alpha", 20, true);
    let f = d.join("designs.py");
    std::fs::write(&f, "DESIGNS = [ ( 'alpha', ) ]\n").expect("py file");
    let r = Registry::resolve(&f.display().to_string()).expect("designs");
    assert_eq!(r.names(), vec!["alpha"]);
}

#[test]
fn a_folder_with_no_registry_file_declares_no_references() {
    // Guessing a reference would change the physics silently, so none is
    // computed; `build_case` runs its own chain and reports the template.
    let d = scratch("nofile");
    write_design(&d.join("small"), "small", 20, true);
    write_design(&d.join("needy"), "needy", 50, false);
    let r = Registry::resolve(&d.display().to_string()).expect("designs");
    assert_eq!(r.len(), 2);
    assert!(r.reference_for("needy").is_none());
    assert!(r.reference_for("small").is_none());
    assert!(r.declared_references().is_empty());
}

#[test]
fn a_design_may_be_declared_its_own_reference() {
    // A design may declare itself as its own reference; that is not a
    // mistake and must resolve.
    let d = scratch("selfref");
    write_design(&d.join("base"), "base", 20, true);
    let f = d.join("designs.toml");
    // A TOML literal string: a Windows scratch path carries backslashes, which a
    // basic string would read as escapes and the file would not parse.
    std::fs::write(&f, format!("roots = ['{}']\n[references]\nbase = \"base\"\n", d.display()))
        .expect("registry file");
    let r = Registry::resolve(&f.display().to_string()).expect("designs");
    let (rd, rt) = r.reference_for("base").expect("self reference");
    assert!(rd.ends_with("base.dat"), "{}", rd.display());
    assert!(rt.ends_with("base.txt"), "{}", rt.display());
    assert_eq!(r.declared_references(), vec![("base", "base")]);
}

#[test]
fn an_earlier_root_shadows_a_later_one() {
    let a = scratch("shadow-a");
    let b = scratch("shadow-b");
    write_design(&a.join("dup"), "dup", 20, true);
    write_design(&b.join("dup"), "dup", 99, true);
    let r = Registry::resolve(&format!("{}{SEP}{}", a.display(), b.display())).expect("designs");
    assert_eq!(r.len(), 1);
    assert!(r.get("dup").expect("dup").dat.starts_with(a.canonicalize().unwrap_or(a.clone())));
}

#[test]
fn a_registry_file_may_record_per_design_goldens() {
    let d = scratch("goldens");
    write_design(&d.join("alpha"), "alpha", 20, true);
    let f = d.join("designs.toml");
    std::fs::write(
        &f,
        format!(
            "roots = ['{}']\n[goldens.alpha]\nenergy = 48.015943\n\
                 termination = \"converged\"\nkl_formed = 1\n",
            d.display()
        ),
    )
    .expect("registry file");
    let r = Registry::resolve(&f.display().to_string()).expect("designs");
    assert_eq!(r.n_goldens(), 1);
    assert!((r.golden_f64("alpha", "energy").expect("energy") - 48.015_943).abs() < 1e-12);
    assert_eq!(r.golden_str("alpha", "termination"), Some("converged"));
    assert_eq!(r.golden_usize("alpha", "kl_formed"), Some(1));
    assert!(r.golden("beta").is_none());
}

#[test]
fn the_skip_notice_names_the_variable_so_a_reader_can_act_on_it() {
    let s = skip_notice("this test");
    assert!(s.starts_with("SKIP:"), "{s}");
    assert!(s.contains(ENV_DESIGNS), "{s}");
}
