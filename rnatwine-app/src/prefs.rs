//! What the app remembers between launches.
//!
//! Currently one thing that matters: **the folder the user last pointed at**. A
//! folder-pointing app that forgets the folder every launch has not solved the
//! problem it was built for.
//!
//! # Why not `eframe`'s `cc.storage`
//!
//! eframe's persistence is behind its `persistence` feature, which pulls in
//! `serde` derives across the egui tree and `ron`, and it stores under the OS
//! app-data directory keyed by the app id. Two reasons that is the wrong trade
//! here:
//!
//! 1. This crate is compiled with `eframe`'s `default-features = false` — the
//!    exact feature set is load-bearing (see the crate's Cargo.toml on the wgpu
//!    re-export), and turning `persistence` on changes the dependency graph for
//!    a 1-field struct.
//! 2. **It would not be testable on this machine.** `cc.storage` only exists
//!    inside a live `eframe::CreationContext`, which needs a window, which needs
//!    a GPU this sandbox does not have. A plain file read/write is exercised by
//!    the unit tests below, so the persistence path ships verified rather than
//!    compiled-and-hoped.
//!
//! The format is a two-line JSON object written by hand — the crate already
//! depends on `toml` but not on `serde_json` outside dev-dependencies, and a
//! preferences file is not worth a new dependency. It is read leniently: an
//! unreadable, truncated or hand-mangled file yields
//! [`Prefs::default`] rather than an error, because failing to launch over a
//! corrupt preferences file is a far worse outcome than forgetting a folder.

use std::path::{Path, PathBuf};

/// The remembered state.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Prefs {
    /// The folder the design browser last scanned.
    pub last_folder: Option<PathBuf>,
    /// The design last loaded from it, by name, so the browser can highlight it.
    pub last_design: Option<String>,
}

impl Prefs {
    /// Where the preferences file lives.
    ///
    /// `$XDG_CONFIG_HOME` or `~/.config` on Unix, `%APPDATA%` on Windows. On the
    /// build machine `$HOME` is not writable, which is why every function here
    /// treats a write failure as a non-event rather than an error to surface.
    #[must_use]
    pub fn path() -> Option<PathBuf> {
        let base = if cfg!(windows) {
            std::env::var_os("APPDATA").map(PathBuf::from)
        } else {
            std::env::var_os("XDG_CONFIG_HOME")
                .map(PathBuf::from)
                .or_else(|| std::env::var_os("HOME").map(|h| PathBuf::from(h).join(".config")))
        }?;
        Some(base.join("rnatwine").join("prefs.json"))
    }

    /// Read the preferences, or the defaults.
    ///
    /// Never fails: see the module docs.
    #[must_use]
    pub fn load() -> Self {
        Self::path()
            .map(|p| Self::load_from(&p))
            .unwrap_or_default()
    }

    /// Read from an explicit path. Testable without touching the real one.
    #[must_use]
    pub fn load_from(path: &Path) -> Self {
        let Ok(text) = std::fs::read_to_string(path) else {
            return Self::default();
        };
        Self::parse(&text)
    }

    /// Write the preferences.
    ///
    /// Returns whether the write succeeded. The caller is not expected to care —
    /// a read-only home directory means the folder is not remembered, which is a
    /// degradation, not a failure worth a dialog.
    pub fn save(&self) -> bool {
        Self::path().is_some_and(|p| self.save_to(&p))
    }

    /// Write to an explicit path.
    pub fn save_to(&self, path: &Path) -> bool {
        if let Some(dir) = path.parent() {
            if std::fs::create_dir_all(dir).is_err() {
                return false;
            }
        }
        std::fs::write(path, self.render()).is_ok()
    }

    /// Render as JSON.
    #[must_use]
    fn render(&self) -> String {
        let f = self
            .last_folder
            .as_ref()
            .map_or_else(String::new, |p| escape(&p.to_string_lossy()));
        let d = self.last_design.as_deref().map_or_else(String::new, escape);
        format!("{{\n  \"last_folder\": \"{f}\",\n  \"last_design\": \"{d}\"\n}}\n")
    }

    /// Parse the two fields out of the JSON, leniently.
    #[must_use]
    fn parse(text: &str) -> Self {
        let mut out = Self::default();
        for (key, slot) in [("last_folder", 0), ("last_design", 1)] {
            let Some(v) = field(text, key) else { continue };
            if v.is_empty() {
                continue;
            }
            if slot == 0 {
                out.last_folder = Some(PathBuf::from(v));
            } else {
                out.last_design = Some(v);
            }
        }
        out
    }
}

/// Escape the two characters that could break the flat JSON above. Paths
/// containing a quote or a backslash are rare but not impossible.
fn escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn unescape(s: &str) -> String {
    s.replace("\\\"", "\"").replace("\\\\", "\\")
}

/// Pull `"key": "value"` out of the flat object.
fn field(text: &str, key: &str) -> Option<String> {
    let needle = format!("\"{key}\"");
    let rest = &text[text.find(&needle)? + needle.len()..];
    let rest = rest.trim_start();
    let rest = rest.strip_prefix(':')?.trim_start();
    let rest = rest.strip_prefix('"')?;
    // Find the closing quote, honouring a backslash escape.
    let bytes: Vec<char> = rest.chars().collect();
    let mut out = String::new();
    let mut i = 0;
    while i < bytes.len() {
        match bytes[i] {
            '\\' if i + 1 < bytes.len() => {
                out.push(bytes[i]);
                out.push(bytes[i + 1]);
                i += 2;
            }
            '"' => return Some(unescape(&out)),
            c => {
                out.push(c);
                i += 1;
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    fn scratch(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("rnatwine_prefs_{name}"));
        std::fs::remove_dir_all(&d).ok();
        std::fs::create_dir_all(&d).expect("scratch");
        d
    }

    #[test]
    fn a_folder_written_is_a_folder_read_back() {
        // The whole point of the module: the app must reopen where it was.
        let d = scratch("roundtrip");
        let p = d.join("prefs.json");
        let want = Prefs {
            last_folder: Some(PathBuf::from("/Users/x/RNAmodeling/Pyfurnace_revised")),
            last_design: Some("6HBC_prog".into()),
        };
        assert!(want.save_to(&p));
        assert_eq!(Prefs::load_from(&p), want);
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn no_preferences_file_yields_the_defaults_rather_than_an_error() {
        let p = std::env::temp_dir()
            .join("rnatwine_prefs_absent")
            .join("prefs.json");
        assert_eq!(Prefs::load_from(&p), Prefs::default());
    }

    #[test]
    fn a_corrupt_file_does_not_stop_the_app_launching() {
        // Failing to start over a mangled preferences file would be a far worse
        // bug than forgetting the folder.
        let d = scratch("corrupt");
        let p = d.join("prefs.json");
        for junk in ["", "{", "not json at all", "{\"last_folder\": ", "\0\0\0"] {
            std::fs::write(&p, junk).expect("w");
            let got = Prefs::load_from(&p);
            assert_eq!(got.last_folder, None, "junk {junk:?}");
        }
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn an_empty_field_reads_as_absent_not_as_an_empty_path() {
        // An empty string would become PathBuf::from(""), which scans the
        // current working directory — a surprising place to reopen.
        let d = scratch("emptyfield");
        let p = d.join("prefs.json");
        Prefs::default().save_to(&p);
        let got = Prefs::load_from(&p);
        assert_eq!(got.last_folder, None);
        assert_eq!(got.last_design, None);
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn a_path_with_a_quote_or_backslash_survives_the_round_trip() {
        let d = scratch("escapes");
        let p = d.join("prefs.json");
        let want = Prefs {
            last_folder: Some(PathBuf::from(r#"/tmp/we"ird\path"#)),
            last_design: Some(r#"a"b"#.into()),
        };
        assert!(want.save_to(&p));
        assert_eq!(Prefs::load_from(&p), want);
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn saving_into_an_unwritable_location_reports_false_and_does_not_panic() {
        // A save that cannot happen must return false rather than panicking:
        // the build machine's $HOME is not writable, and a user can point the
        // app at a read-only volume.
        //
        // The unwritable location is constructed by putting a regular FILE
        // where `save_to` expects a directory, so `create_dir_all` fails with
        // NotADirectory. The earlier version of this test used the absolute
        // Unix path `/rnatwine_prefs_definitely_not_writable/prefs.json` and
        // FAILED ON WINDOWS in CI: there that path resolves to
        // `C:\rnatwine_prefs_definitely_not_writable\`, and the GitHub runner
        // is administrator, so the directory was created and the save
        // succeeded — the test asserted the opposite of what it measured.
        // Do not reintroduce a hardcoded path whose writability depends on the
        // platform's root permissions.
        let d = scratch("unwritable");
        let blocker = d.join("i_am_a_file_not_a_directory");
        std::fs::write(&blocker, b"x").expect("write blocker");
        let p = blocker.join("prefs.json");
        assert!(
            !Prefs::default().save_to(&p),
            "save_to({}) should fail: its parent is a file",
            p.display()
        );
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn the_default_location_is_under_a_config_directory() {
        if let Some(p) = Prefs::path() {
            assert!(p.ends_with("rnatwine/prefs.json"), "{}", p.display());
        }
    }
}
