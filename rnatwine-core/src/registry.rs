//! Where the design inputs live: **`RNATWINE_DESIGNS`**.
//!
//! # Why this module exists
//!
//! This repository ships **no design data**. A PyfuRNAce export — the
//! `.dat`/`.top` pair, the forces file and the pseudoknot annotation — is a
//! research object belonging to whoever designed it, and vendoring a working
//! group's unpublished designs into a public repository publishes them. The
//! Python implementation settled this convention first, and
//! `RNAtwine/scripts/batch_designs.py` states it in as many words:
//!
//! > The design registry lives WITH THE DATA, not in the repo — the
//! > `.dat`/`.txt`/forces files it points at are not distributable.
//! > `RNATWINE_DESIGNS` overrides.
//!
//! So the Rust port adopts the same variable rather than inventing a second
//! answer. Everything that needs a design by name — the parity tests, the
//! examples, the app's fixture picker — resolves it here.
//!
//! # What `RNATWINE_DESIGNS` may be
//!
//! Unset or empty means **no designs are available**, and that is not an error:
//! [`from_env`] returns `None`, and every caller is expected to say so and skip.
//! A fresh clone with no design data must run its test suite green.
//!
//! Otherwise it is one or more entries joined by the platform path separator
//! (`:` on Unix, `;` on Windows). Each entry is one of:
//!
//! | entry | meaning |
//! |---|---|
//! | a directory of per-design subdirectories | `<root>/<name>/<name>.dat` and siblings — the registry layout |
//! | a flat directory of designs | `<root>/<name>.dat` and siblings — the layout the Python repo's `tests/data` uses |
//! | a registry **file** | see below |
//!
//! The two directory layouts are not alternatives to choose between: a single
//! root is scanned for both, one level deep, exactly as
//! `rnatwine_run::discover::scan` does. A folder holding some designs loose and
//! others in subdirectories resolves all of them.
//!
//! A **registry file** is TOML with an optional `roots` list and an optional
//! `[references]` table:
//!
//! ```toml
//! # Paths are relative to this file unless absolute.
//! roots = ["../my_designs", "../more_designs"]
//!
//! # Which sibling design supplies the undeformed reference for which design.
//! # Omit a design and the fallback rule below decides.
//! [references]
//! some_variant = "some_base"
//! ```
//!
//! If the file is not TOML this module can read — the Python side's
//! `designs.py` is the case that matters — it is **not** an error: the file's
//! own parent directory is used as a root instead. That mirrors what
//! `batch_designs.py` does when handed `designs.py` (it puts the file's
//! directory on `sys.path`), so the same value works in both implementations.
//!
//! A registry file may also carry `[goldens.<design>]` tables recording what a
//! design is expected to fold to. See [`Registry::golden`] for why a measured
//! energy belongs with the design rather than in this repository.
//!
//! # The reference mapping is data, not code
//!
//! Some designs cannot supply their own kissing-loop template, so
//! [`build_case`](crate::model::build::build_case) wants an undeformed sibling
//! passed as `reference_dat` / `reference_txt`. **Which** sibling is a property
//! of the design set, not of this crate, so it lives with the design set — in a
//! registry file's `[references]` table. The Python implementation reached the
//! same place: its `designs.py` carries a `BREF` dict for exactly this.
//!
//! There is deliberately **no computed fallback.** Whether a design can source
//! its own template is decided by the maximum rung GAP in the built
//! coordinates, not by `dE` and not by the dot-bracket — an export annotates
//! closed loops `dE = 0.0`, and `build_case` says so at length. A rule cheap
//! enough to run during path resolution would therefore be a guess, and a
//! guessed reference silently changes the physics rather than failing. So a
//! design with no `[references]` entry is built with no reference, `build_case`
//! runs its own four-step chain, and if that reaches the baked motif the report
//! says which template it used. Nothing is silent.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// The environment variable naming the design inputs.
///
/// Same name and same accepted values as the Python implementation's.
pub const ENV_DESIGNS: &str = "RNATWINE_DESIGNS";

/// One design: the triple `build_case` needs, plus the optional `.top`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Design {
    /// The stem every file is named after.
    pub name: String,
    /// The directory the files sit in.
    pub dir: PathBuf,
    /// `<name>.dat` — the built coordinates.
    pub dat: PathBuf,
    /// `<name>_forces.txt` — the pairing.
    pub forces: PathBuf,
    /// `<name>.txt` — the pseudoknot annotation.
    pub txt: PathBuf,
    /// `<name>.top`, when present. Absent is normal, not a defect.
    pub top: Option<PathBuf>,
    /// Which root this design was found under, so a reference is only ever
    /// drawn from the same design set.
    pub root: PathBuf,
}

impl Design {
    /// `(dat, forces, txt)` in the order [`build_case`](crate::model::build::build_case)
    /// takes them.
    #[must_use]
    pub fn triple(&self) -> (PathBuf, PathBuf, PathBuf) {
        (self.dat.clone(), self.forces.clone(), self.txt.clone())
    }
}

/// Every design `RNATWINE_DESIGNS` resolves to, plus the reference mapping.
#[derive(Clone, Debug)]
pub struct Registry {
    /// The roots that were scanned, in the order they were given.
    pub roots: Vec<PathBuf>,
    designs: BTreeMap<String, Design>,
    explicit_refs: BTreeMap<String, String>,
    goldens: BTreeMap<String, toml::value::Table>,
}

impl Registry {
    /// Resolve a `RNATWINE_DESIGNS`-shaped specification.
    ///
    /// Returns `None` when the specification is empty or resolves to no designs
    /// at all. Entries that do not exist are reported on stderr and skipped
    /// rather than failing the whole resolution: a path list with one stale
    /// entry should still deliver the roots that are there.
    #[must_use]
    pub fn resolve(spec: &str) -> Option<Self> {
        let spec = spec.trim();
        if spec.is_empty() {
            return None;
        }

        let mut roots: Vec<PathBuf> = Vec::new();
        let mut explicit_refs: BTreeMap<String, String> = BTreeMap::new();
        let mut goldens: BTreeMap<String, toml::value::Table> = BTreeMap::new();

        for entry in spec.split(SEP).map(str::trim).filter(|s| !s.is_empty()) {
            let p = PathBuf::from(entry);
            if p.is_dir() {
                push_unique(&mut roots, p);
            } else if p.is_file() {
                let (file_roots, refs, gold) = read_registry_file(&p);
                for r in file_roots {
                    push_unique(&mut roots, r);
                }
                explicit_refs.extend(refs);
                goldens.extend(gold);
            } else {
                eprintln!(
                    "{ENV_DESIGNS}: {entry} is neither a file nor a directory — ignoring it"
                );
            }
        }

        let mut designs: BTreeMap<String, Design> = BTreeMap::new();
        for root in &roots {
            for d in scan_root(root) {
                // First root wins, so a path list is a search path rather than
                // an unordered union: a design shadowed by an earlier root is
                // the earlier one, which is what a PATH-shaped variable means.
                designs.entry(d.name.clone()).or_insert(d);
            }
        }

        if designs.is_empty() {
            return None;
        }
        Some(Self {
            roots,
            designs,
            explicit_refs,
            goldens,
        })
    }

    /// Resolve from the environment.
    ///
    /// `None` when [`ENV_DESIGNS`] is unset, empty, or points at nothing that
    /// holds a design. Callers skip on `None`; they do not fail.
    #[must_use]
    pub fn from_env() -> Option<Self> {
        Self::resolve(&std::env::var(ENV_DESIGNS).unwrap_or_default())
    }

    /// Every discovered design name, sorted.
    #[must_use]
    pub fn names(&self) -> Vec<&str> {
        self.designs.keys().map(String::as_str).collect()
    }

    /// How many designs resolved.
    #[must_use]
    pub fn len(&self) -> usize {
        self.designs.len()
    }

    /// Whether the registry resolved to nothing. Never true for a value
    /// returned by [`Registry::resolve`], which returns `None` instead.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.designs.is_empty()
    }

    /// One design by name.
    #[must_use]
    pub fn get(&self, name: &str) -> Option<&Design> {
        self.designs.get(name)
    }

    /// The `(reference_dat, reference_txt)` pair for a design, if it takes one.
    ///
    /// Explicit `[references]` first; then the computed fallback described in
    /// the module docs. `None` means `build_case` is called without a
    /// reference, which is correct for a design that carries its own closed
    /// loop.
    #[must_use]
    pub fn reference_for(&self, name: &str) -> Option<(PathBuf, PathBuf)> {
        let d = self.designs.get(name)?;
        if let Some(donor) = self.explicit_refs.get(name) {
            let r = self.designs.get(donor)?;
            return Some((r.dat.clone(), r.txt.clone()));
        }
        let _ = d;
        None
    }

    /// The recorded expectations for a design, from the registry file's
    /// `[goldens.<design>]` table.
    ///
    /// A measured energy, a converged/capped label, a formed-loop count — these
    /// are results OF a design, and a public repository that ships no design
    /// has no business transcribing them either: an energy and a nucleotide
    /// count describe the object as surely as its name does. So the port's
    /// parity table travels with the design set, and a test that has the
    /// designs asserts against it while a test that does not skips.
    ///
    /// `None` when no registry file declared one. Callers must treat that as
    /// "assert the invariants, report the numbers", never as "pass".
    #[must_use]
    pub fn golden(&self, name: &str) -> Option<&toml::value::Table> {
        self.goldens.get(name)
    }

    /// A `f64` field of a design's golden.
    #[must_use]
    pub fn golden_f64(&self, name: &str, key: &str) -> Option<f64> {
        self.golden(name)?.get(key)?.as_float()
    }

    /// A `usize` field of a design's golden.
    #[must_use]
    pub fn golden_usize(&self, name: &str, key: &str) -> Option<usize> {
        usize::try_from(self.golden(name)?.get(key)?.as_integer()?).ok()
    }

    /// A string field of a design's golden.
    #[must_use]
    pub fn golden_str(&self, name: &str, key: &str) -> Option<&str> {
        self.golden(name)?.get(key)?.as_str()
    }

    /// How many designs carry a golden.
    #[must_use]
    pub fn n_goldens(&self) -> usize {
        self.goldens.len()
    }

    /// Every explicit `design -> reference design` pair the registry declared.
    ///
    /// Exposed so a caller can report the mapping it is running under: a parity
    /// number that depends on a reference must be able to say which one.
    #[must_use]
    pub fn declared_references(&self) -> Vec<(&str, &str)> {
        self.explicit_refs
            .iter()
            .map(|(k, v)| (k.as_str(), v.as_str()))
            .collect()
    }
}

/// The process-wide registry, resolved once.
///
/// `RNATWINE_DESIGNS` is read at first use and cached: a test binary's
/// environment does not change under it, and re-scanning per design would turn
/// a six-fixture loop into six directory walks.
#[must_use]
pub fn from_env() -> Option<&'static Registry> {
    static CACHE: std::sync::OnceLock<Option<Registry>> = std::sync::OnceLock::new();
    CACHE.get_or_init(Registry::from_env).as_ref()
}

/// The line a caller prints when it has to skip for want of design inputs.
///
/// One wording everywhere, so `grep SKIP` over a test run finds all of them and
/// the reader is told how to fix it exactly once.
#[must_use]
pub fn skip_notice(what: &str) -> String {
    format!(
        "SKIP: {what} needs design inputs, and {ENV_DESIGNS} is unset or resolves to none. \
         This repository ships no design data — the PyfuRNAce exports are not \
         distributable. Point {ENV_DESIGNS} at a folder of designs (one \
         subdirectory each, or a flat folder), or at a registry file. \
         See README.md, \"Pointing RNAtwine at your designs\"."
    )
}

/// The platform's path-list separator, so `RNATWINE_DESIGNS` behaves like every
/// other multi-entry path variable on the machine.
#[cfg(windows)]
const SEP: char = ';';
/// The platform's path-list separator.
#[cfg(not(windows))]
const SEP: char = ':';

fn push_unique(v: &mut Vec<PathBuf>, p: PathBuf) {
    let p = p.canonicalize().unwrap_or(p);
    if !v.contains(&p) {
        v.push(p);
    }
}

/// Read a registry file's `roots` and `[references]`.
///
/// A file this cannot parse contributes its own directory as a root, which is
/// the `designs.py` case and is deliberately not an error.
#[allow(clippy::type_complexity)]
fn read_registry_file(
    p: &Path,
) -> (
    Vec<PathBuf>,
    BTreeMap<String, String>,
    BTreeMap<String, toml::value::Table>,
) {
    let here = p.parent().unwrap_or(Path::new(".")).to_path_buf();
    let fallback = (vec![here.clone()], BTreeMap::new(), BTreeMap::new());

    let Ok(text) = std::fs::read_to_string(p) else {
        return fallback;
    };
    let Ok(v) = text.parse::<toml::Value>() else {
        return fallback;
    };

    let mut roots: Vec<PathBuf> = Vec::new();
    if let Some(list) = v.get("roots").and_then(toml::Value::as_array) {
        for r in list.iter().filter_map(toml::Value::as_str) {
            let rp = PathBuf::from(r);
            roots.push(if rp.is_absolute() { rp } else { here.join(rp) });
        }
    }
    if roots.is_empty() {
        roots.push(here);
    }

    let mut refs = BTreeMap::new();
    if let Some(t) = v.get("references").and_then(toml::Value::as_table) {
        for (k, val) in t {
            if let Some(s) = val.as_str() {
                refs.insert(k.clone(), s.to_string());
            }
        }
    }

    let mut goldens = BTreeMap::new();
    if let Some(t) = v.get("goldens").and_then(toml::Value::as_table) {
        for (k, val) in t {
            if let Some(tab) = val.as_table() {
                goldens.insert(k.clone(), tab.clone());
            }
        }
    }
    (roots, refs, goldens)
}

/// A design is complete when the triple is there; the `.top` is optional.
fn design_at(root: &Path, dir: &Path, stem: &str) -> Option<Design> {
    let dat = dir.join(format!("{stem}.dat"));
    let forces = dir.join(format!("{stem}_forces.txt"));
    let txt = dir.join(format!("{stem}.txt"));
    if !(dat.is_file() && forces.is_file() && txt.is_file()) {
        return None;
    }
    let top = dir.join(format!("{stem}.top"));
    Some(Design {
        name: stem.to_string(),
        dir: dir.to_path_buf(),
        dat,
        forces,
        txt,
        top: top.is_file().then_some(top),
        root: root.to_path_buf(),
    })
}

/// This directory plus one level of subdirectories, which covers both layouts.
///
/// One level, not a walk: recursing further would pull `target/` and output
/// folders into a scan of a working directory. Same depth rule as
/// `rnatwine_run::discover::scan`, deliberately.
fn scan_root(root: &Path) -> Vec<Design> {
    let mut dirs = vec![root.to_path_buf()];
    if let Ok(rd) = std::fs::read_dir(root) {
        let mut subs: Vec<PathBuf> = rd
            .flatten()
            .filter(|e| e.file_type().is_ok_and(|t| t.is_dir()))
            .map(|e| e.path())
            .filter(|p| {
                let n = p
                    .file_name()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_default();
                !n.starts_with('.') && n != "__pycache__" && n != "target" && n != "node_modules"
            })
            .collect();
        subs.sort();
        dirs.extend(subs);
    }

    let mut out = Vec::new();
    for dir in dirs {
        let Ok(rd) = std::fs::read_dir(&dir) else {
            continue;
        };
        let mut stems: Vec<String> = rd
            .flatten()
            .filter_map(|e| {
                let n = e.file_name().to_string_lossy().into_owned();
                n.strip_suffix(".dat").map(str::to_string)
            })
            .collect();
        stems.sort();
        for stem in stems {
            if let Some(d) = design_at(root, &dir, &stem) {
                out.push(d);
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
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
        let structure = if closed {
            "((((((......))))))[[[[[[......]]]]]]"
        } else {
            "((((((......))))))"
        };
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
        std::fs::write(
            &f,
            "roots = [\"data\"]\n[references]\nvariant = \"base\"\n",
        )
        .expect("registry file");
        let r = Registry::resolve(&f.display().to_string()).expect("designs");
        assert_eq!(r.names(), vec!["base", "variant"]);
        let (rd, _) = r.reference_for("variant").expect("variant takes a reference");
        assert!(rd.ends_with("base.dat"), "{}", rd.display());
    }

    #[test]
    fn an_unparseable_registry_file_falls_back_to_its_own_directory() {
        // The `designs.py` case: not TOML, and must not be an error.
        let d = scratch("pyfile");
        write_design(&d.join("alpha"), "alpha", 20, true);
        let f = d.join("designs.py");
        std::fs::write(&f, "DESIGNS = [ ( 'alpha', ) ]\n").expect("py file");
        let r = Registry::resolve(&f.display().to_string()).expect("designs");
        assert_eq!(r.names(), vec!["alpha"]);
    }

    #[test]
    fn a_folder_with_no_registry_file_declares_no_references() {
        // Deliberate: guessing a reference would change the physics silently.
        // `build_case` runs its own chain instead and reports the template.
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
        // The port's mapping does exactly this for the flat root's base design,
        // so the resolver must not treat a self-reference as a mistake.
        let d = scratch("selfref");
        write_design(&d.join("base"), "base", 20, true);
        let f = d.join("designs.toml");
        std::fs::write(
            &f,
            format!("roots = [\"{}\"]\n[references]\nbase = \"base\"\n", d.display()),
        )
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
        let r = Registry::resolve(&format!("{}{SEP}{}", a.display(), b.display()))
            .expect("designs");
        assert_eq!(r.len(), 1);
        assert!(r.get("dup").expect("dup").dat.starts_with(
            a.canonicalize().unwrap_or(a.clone())
        ));
    }

    #[test]
    fn a_registry_file_may_record_per_design_goldens() {
        let d = scratch("goldens");
        write_design(&d.join("alpha"), "alpha", 20, true);
        let f = d.join("designs.toml");
        std::fs::write(
            &f,
            format!(
                "roots = [\"{}\"]\n[goldens.alpha]\nenergy = 48.015943\n\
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
}
