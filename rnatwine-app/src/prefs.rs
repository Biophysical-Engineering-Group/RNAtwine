//! Persisted user preferences: last folder scanned, last design loaded, the Python the
//! Adjust tab runs pyFuRNAce with, the CPU cores relaxes use, and whether the twine is drawn as
//! plain tubes.
//!
//! Stored as a hand-written flat JSON file, read leniently: a missing,
//! truncated, or corrupt file yields [`Prefs::default`] rather than an error.
//!
//! Long-form notes: docs/app.md

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

/// Set for the rest of the process by [`freeze`].
static FROZEN: AtomicBool = AtomicBool::new(false);

/// Read the preferences as usual but never write them again in this process: a capture run
/// opens designs without making them the user's last.
pub fn freeze() {
    FROZEN.store(true, Ordering::Relaxed);
}

/// The repository's design library, `library/designs/`, in the nearest folder above `start`
/// (itself included) that holds it beside `library/figures.csv`; the second file keeps a
/// stray `library/designs` elsewhere from passing for the repository's.
#[must_use]
pub fn library_above(start: &Path) -> Option<PathBuf> {
    start.ancestors().find_map(|d| {
        let lib = d.join("library");
        (lib.join("designs").is_dir() && lib.join("figures.csv").is_file())
            .then(|| lib.join("designs"))
    })
}

/// The design library of the repository the app was built in: looked for above the
/// executable (`bin/RNAtwine.app/Contents/MacOS/` or `target/release/` in a checkout), then
/// above the working directory. `None` for an app copied out of its checkout.
#[must_use]
pub fn repo_library() -> Option<PathBuf> {
    let exe = std::env::current_exe().ok().and_then(|p| p.canonicalize().ok());
    exe.as_deref()
        .and_then(library_above)
        .or_else(|| std::env::current_dir().ok().as_deref().and_then(library_above))
}

/// The remembered state.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Prefs {
    /// The folder the design browser last scanned.
    pub last_folder: Option<PathBuf>,
    /// The design last loaded from it, by name, so the browser can highlight it.
    pub last_design: Option<String>,
    /// The Python the Adjust tab runs pyFuRNAce with, when the user named one.
    pub pyfurnace_python: Option<PathBuf>,
    /// The CPU cores relaxes draw on, when the user set it (`None`: half the cores).
    pub cpu_cores: Option<usize>,
    /// Draw the twine as plain tubes (View options).
    pub plain_twine: bool,
}

impl Prefs {
    /// Where the preferences file lives.
    ///
    /// `$XDG_CONFIG_HOME` or `~/.config` on Unix, `%APPDATA%` on Windows.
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
        Self::path().map(|p| Self::load_from(&p)).unwrap_or_default()
    }

    /// Read from an explicit path. Testable without touching the real one.
    #[must_use]
    pub fn load_from(path: &Path) -> Self {
        let Ok(text) = std::fs::read_to_string(path) else {
            return Self::default();
        };
        Self::parse(&text)
    }

    /// Write the preferences. Returns whether the write succeeded; a failed
    /// write (e.g. read-only home directory) is a degradation, not an error. Nothing is
    /// written after [`freeze`].
    pub fn save(&self) -> bool {
        !FROZEN.load(Ordering::Relaxed) && Self::path().is_some_and(|p| self.save_to(&p))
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
        let f =
            self.last_folder.as_ref().map_or_else(String::new, |p| escape(&p.to_string_lossy()));
        let d = self.last_design.as_deref().map_or_else(String::new, escape);
        let py = self
            .pyfurnace_python
            .as_ref()
            .map_or_else(String::new, |p| escape(&p.to_string_lossy()));
        let cores = self.cpu_cores.map_or_else(String::new, |n| n.to_string());
        let tubes = if self.plain_twine { "1" } else { "" };
        format!(
            "{{\n  \"last_folder\": \"{f}\",\n  \"last_design\": \"{d}\",\n  \"pyfurnace_python\": \"{py}\",\n  \"cpu_cores\": \"{cores}\",\n  \"plain_twine\": \"{tubes}\"\n}}\n"
        )
    }

    /// Parse the fields out of the JSON, leniently.
    #[must_use]
    fn parse(text: &str) -> Self {
        let mut out = Self::default();
        let keys = [
            ("last_folder", 0),
            ("last_design", 1),
            ("pyfurnace_python", 2),
            ("cpu_cores", 3),
            ("plain_twine", 4),
        ];
        for (key, slot) in keys {
            let Some(v) = field(text, key) else { continue };
            if v.is_empty() {
                continue;
            }
            match slot {
                0 => out.last_folder = Some(PathBuf::from(v)),
                1 => out.last_design = Some(v),
                2 => out.pyfurnace_python = Some(PathBuf::from(v)),
                3 => out.cpu_cores = v.trim().parse().ok().filter(|&n: &usize| n > 0),
                _ => out.plain_twine = v.trim() == "1",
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
#[path = "tests/prefs.rs"]
mod tests;
