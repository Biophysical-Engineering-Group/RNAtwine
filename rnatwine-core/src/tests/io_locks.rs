use super::*;

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rnatwine-locks-{tag}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("scratch dir");
    d
}

fn conf_file(dir: &Path, n: usize) -> PathBuf {
    let mut s = String::from("t = 0\nb = 100 100 100\nE = 0 0 0\n");
    for i in 0..n {
        s.push_str(&format!("{} 0 0 1 0 0 0 0 1 0 0 0 0 0 0\n", i as f64));
    }
    let p = dir.join("d.dat");
    std::fs::write(&p, s).expect("write");
    p
}

#[test]
fn a_lock_file_reads_as_caged_cells_with_their_contacts_and_geometry() {
    let dir = scratch("read");
    let dat = conf_file(&dir, 10);
    std::fs::write(
        dir.join("d.locks.toml"),
        "[[lock]]\nreason = \"aptamer\"\nsites = [7, 3, 4, 5]\ncontacts = [[3, 7], [5, 4]]\n",
    )
    .expect("write");
    let conf = crate::io::elastic_build::read_configuration(&dat).expect("dat");
    let (e, notes) = read_beside(&dat, &conf, Some("GGGGA&AAAAU")).expect("a lock file");
    let e = e.expect("reads");
    assert_eq!(e.version, LOCKS_VERSION);
    let c = &e.cells[0];
    assert_eq!(c.sites, [3, 4, 5, 7]);
    assert_eq!(c.pairs, [(0, 3), (1, 2)], "contacts as index pairs into the sites");
    assert!(!c.autopairing && c.n_missing_coords == 0);
    assert_eq!(c.sequence, "GAAA");
    assert!((c.coords_nm[3][0] - 7.0 * crate::units::OXU_TO_NM).abs() < 1e-12);
    assert!(notes.iter().any(|n| n.contains("1 imported motif lock")));
}

#[test]
fn no_file_is_none_and_a_bad_file_locks_nothing() {
    let dir = scratch("bad");
    let dat = conf_file(&dir, 5);
    let conf = crate::io::elastic_build::read_configuration(&dat).expect("dat");
    assert!(read_beside(&dat, &conf, None).is_none());
    std::fs::write(dir.join("d.locks.toml"), "[[lock]]\nsites = [1, 9]\n").expect("write");
    let (e, notes) = read_beside(&dat, &conf, None).expect("a lock file");
    assert!(
        e.is_none() && notes.iter().any(|n| n.contains("nothing locked")),
        "a site past the end"
    );
}
