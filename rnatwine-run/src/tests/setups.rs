use super::*;
use rnatwine_core::model::assembly::{Join, JoinSite};
use rnatwine_core::model::lattice::{Face, Lattice, Template, DEFAULT_INFLATE};
use rnatwine_core::model::loop_roles::Role;

/// A throwaway design: only the `.dat` path matters here (the folder sits beside it).
fn files(tag: &str) -> DesignFiles {
    let dir = std::env::temp_dir().join(format!("rnatwine_setups_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("scratch");
    DesignFiles {
        name: "tile".into(),
        dat: dir.join("tile.dat"),
        forces: dir.join("tile_forces.txt"),
        txt: dir.join("tile.txt"),
        top: None,
        roles: None,
    }
}

#[test]
fn a_name_becomes_a_safe_file_stem_or_is_refused() {
    assert_eq!(file_stem("ring of 6").as_deref(), Some("ring_of_6"));
    assert_eq!(file_stem("  tube/12x6 (face back)  ").as_deref(), Some("tube_12x6_face_back"));
    assert_eq!(file_stem("a-b_c").as_deref(), Some("a-b_c"));
    assert_eq!(file_stem(" /// "), None);
}

#[test]
fn a_ring_setup_round_trips_with_its_roles_and_only_its_changed_flags() {
    let f = files("ring");
    let spec = AssemblySpec {
        copies: 3,
        joins: (0..3)
            .map(|k| Join {
                a: JoinSite { copy: k, site: "1".into() },
                b: JoinSite { copy: (k + 1) % 3, site: "2".into() },
            })
            .collect(),
        lattice: None,
        pivots: Vec::new(),
        per_copy: Vec::new(),
    };
    let mut roles = Roles::new();
    roles.insert("1".into(), Role::Join);
    roles.insert("0_1".into(), Role::Open);
    let flags = Flags { axis_bend: !Flags::adopted().axis_bend, ..Flags::adopted() };
    let p = save_setup(&f, "ring of 3", &flags, Some(&spec), Some(&roles)).expect("save");
    let text = std::fs::read_to_string(&p).expect("read");
    let t: toml::Table = text.parse().expect("toml");
    assert_eq!(
        t["flags"].as_table().expect("flags").len(),
        1,
        "only the changed flag is written:\n{text}"
    );
    let c = read_setup(&p).expect("reload");
    assert_eq!(c.flags, flags);
    assert_eq!(c.assembly.as_ref(), Some(&spec));
    assert_eq!(c.loops.as_ref(), Some(&roles));
    assert_eq!(
        describe(&c),
        ("ring of 3, 3 joins".to_string(), 1),
        "what it builds, and its one moved flag"
    );
    assert_eq!(list_setups(&f).iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>(), ["ring_of_3"]);
}

#[test]
fn a_lattice_setup_is_written_as_the_lattice_and_reloads_the_same() {
    let f = files("lattice");
    let l = Lattice {
        rows: 4,
        length: 3,
        closed: true,
        seam: 0,
        up_site: "2".into(),
        down_site: "1".into(),
        face: Face::Back,
        inflate: DEFAULT_INFLATE,
        template: Template::Staged,
    };
    let spec = AssemblySpec::from_lattice(l).expect("a lattice");
    let p = save_setup(&f, "tube", &Flags::adopted(), Some(&spec), None).expect("save");
    let text = std::fs::read_to_string(&p).expect("read");
    assert!(!text.contains("[flags]"), "adopted flags write no [flags] block:\n{text}");
    assert!(!text.contains("[[assembly.join]]"), "the lattice, not its generated joins:\n{text}");
    let c = read_setup(&p).expect("reload");
    assert_eq!(c.flags, Flags::adopted());
    assert_eq!(c.assembly.as_ref(), Some(&spec));
    assert!(c.loops.is_none());
    assert_eq!(describe(&c), ("tube of 4 x 3 tiles".to_string(), 0));
    // saving under the same name replaces it
    save_setup(&f, "tube", &Flags::adopted(), None, None).expect("replace");
    assert_eq!(list_setups(&f).len(), 1);
    let alone = read_setup(&p).expect("reload");
    assert!(alone.assembly.is_none());
    assert_eq!(describe(&alone), ("single tile".to_string(), 0));
}

#[test]
fn a_config_of_blocks_is_described_by_its_blocks_and_block_joins() {
    let text =
        "[flags]\naxis_bend = false\n\n[[assembly.block]]\nrun = \"ring.rtrun\"\ncount = 4\n\n\
                [[assembly.block_join]]\na = { block = 0, copy = 0, site = \"1\" }\n\
                b = { block = 1, copy = 0, site = \"1\" }\n";
    let c = Config::from_toml(text).expect("a config of blocks");
    assert_eq!(describe(&c), ("4 block(s) from saved runs, 1 block join(s)".to_string(), 1));
}
