//! Persisted user preferences: last folder scanned, last design loaded, the Python the
//! Adjust tab runs pyFuRNAce with, the CPU cores relaxes use, and whether the twine is drawn as
//! plain tubes. Also where the app keeps its own files, and which design library it opens on.
//!
//! Stored as a hand-written flat JSON file, read leniently: a missing,
//! truncated, or corrupt file yields [`Prefs::default`] rather than an error.
//!
//! Long-form notes: docs/app.md

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

/// Set for the rest of the process by [`freeze`].
static FROZEN: AtomicBool = AtomicBool::new(false);

/// The preferences file's name, in [`support_dir`].
pub const PREFS_FILE: &str = "prefs.json";

/// The relax times' file's name, beside the preferences ([`crate::estimate::Timings`]).
pub const TIMINGS_FILE: &str = "timings.tsv";

/// Read the preferences as usual but never write them again in this process: a capture run
/// opens designs without making them the user's last.
pub fn freeze() {
    FROZEN.store(true, Ordering::Relaxed);
}

fn env_path(key: &str) -> Option<PathBuf> {
    std::env::var_os(key).filter(|v| !v.is_empty()).map(PathBuf::from)
}

/// The configuration folder: `$XDG_CONFIG_HOME/rnatwine` or `~/.config/rnatwine` on Unix,
/// `%APPDATA%\rnatwine` on Windows. The preferences live here on every platform but macOS,
/// and lived here on macOS too before it got its own folder ([`migrate`]).
#[must_use]
pub fn config_dir() -> Option<PathBuf> {
    let base = if cfg!(windows) {
        env_path("APPDATA")
    } else {
        env_path("XDG_CONFIG_HOME").or_else(|| env_path("HOME").map(|h| h.join(".config")))
    }?;
    Some(base.join("rnatwine"))
}

/// The folder macOS gives an application for its own files, under the home folder `home`.
#[must_use]
pub fn mac_support_dir(home: &Path) -> PathBuf {
    home.join("Library").join("Application Support").join("RNAtwine")
}

/// The folder for the app's own files: its preferences, its relax times and, on macOS, its
/// copy of the design library. `~/Library/Application Support/RNAtwine` on macOS, where a Mac
/// app keeps them; [`config_dir`] elsewhere.
#[must_use]
pub fn support_dir() -> Option<PathBuf> {
    if cfg!(target_os = "macos") {
        env_path("HOME").map(|h| mac_support_dir(&h))
    } else {
        config_dir()
    }
}

/// The folder for scratch the app can rebuild, such as the Edit step's working copy:
/// `~/Library/Caches/RNAtwine` on macOS, `$XDG_CACHE_HOME/rnatwine` or `~/.cache/rnatwine` on
/// other Unix, `%LOCALAPPDATA%\rnatwine\cache` on Windows, and the system temporary folder
/// when none of those is known. Never beside a design, so a design folder holds only what the
/// user saved.
#[must_use]
pub fn cache_dir() -> PathBuf {
    let dir = if cfg!(target_os = "macos") {
        env_path("HOME").map(|h| h.join("Library").join("Caches").join("RNAtwine"))
    } else if cfg!(windows) {
        env_path("LOCALAPPDATA").map(|d| d.join("rnatwine").join("cache"))
    } else {
        env_path("XDG_CACHE_HOME")
            .or_else(|| env_path("HOME").map(|h| h.join(".cache")))
            .map(|d| d.join("rnatwine"))
    };
    dir.unwrap_or_else(|| std::env::temp_dir().join("rnatwine"))
}

/// Copy the preferences and relax times from `old` to `new`, once: only while `new` holds no
/// preferences file, and never over a file already in `new`. The old files are left as they
/// were, so a copy of an older build still finds its own. Returns the files copied.
#[must_use]
pub fn migrate_from(old: &Path, new: &Path) -> Vec<PathBuf> {
    if old == new || new.join(PREFS_FILE).exists() {
        return Vec::new();
    }
    let mut copied = Vec::new();
    for name in [PREFS_FILE, TIMINGS_FILE] {
        let (from, to) = (old.join(name), new.join(name));
        if !from.is_file() || to.exists() {
            continue;
        }
        if std::fs::create_dir_all(new).is_ok() && std::fs::copy(&from, &to).is_ok() {
            copied.push(to);
        }
    }
    copied
}

/// On macOS, bring the preferences from the configuration folder an earlier build used
/// (`~/.config/rnatwine/`) into [`support_dir`], the first time this build runs
/// ([`migrate_from`]). Nothing on other platforms, whose folder has not moved.
pub fn migrate() -> Vec<PathBuf> {
    if !cfg!(target_os = "macos") {
        return Vec::new();
    }
    match (config_dir(), support_dir()) {
        (Some(old), Some(new)) => migrate_from(&old, &new),
        _ => Vec::new(),
    }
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

/// The copy of the design library an app bundle carries, for the executable `exe` at
/// `RNAtwine.app/Contents/MacOS/RNAtwine`: `Contents/Resources/library/designs`.
#[must_use]
pub fn bundled_library(exe: &Path) -> Option<PathBuf> {
    let contents = exe.parent()?.parent()?;
    let lib = contents.join("Resources").join("library").join("designs");
    lib.is_dir().then_some(lib)
}

/// The user's own copy of the design library, in `support` ([`support_dir`]).
#[must_use]
pub fn user_library(support: &Path) -> PathBuf {
    support.join("library").join("designs")
}

/// The file in the user's library that records which bundle last filled it ([`seed_library`]).
const SEEDED_STAMP: &str = ".seeded-from-bundle";

/// What [`seed_library`] did.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Seeded {
    /// The entries copied in, by name.
    pub copied: Vec<String>,
    /// The bundle's entries already in the user's library, left as they were.
    pub kept: usize,
    /// Nothing was looked at: this bundle filled the library before.
    pub unchanged: bool,
}

/// Fill the user's library `user` from a bundle's copy `bundled`: every design folder (and
/// file) of the bundle's that `user` lacks is copied in, and nothing already in `user` is
/// touched, so a design the user changed keeps the changes. This runs when the bundle differs
/// from the one that last filled `user` (its version or its list of designs, kept in a stamp
/// file), so a newer bundle tops the library up while a design the user deleted on purpose
/// stays deleted until then. A folder is copied under a temporary name and renamed, so an
/// interrupted copy never passes for a design.
///
/// # Errors
/// When `user` cannot be made or an entry cannot be copied; the entries copied before stay.
pub fn seed_library(bundled: &Path, user: &Path, version: &str) -> std::io::Result<Seeded> {
    let mut names: Vec<String> = std::fs::read_dir(bundled)?
        .filter_map(Result::ok)
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| !n.starts_with('.'))
        .collect();
    names.sort();
    let stamp_text = format!("RNAtwine {version}\n{}\n", names.join("\n"));
    let stamp = user.join(SEEDED_STAMP);
    if user.is_dir() && std::fs::read_to_string(&stamp).is_ok_and(|t| t == stamp_text) {
        return Ok(Seeded { unchanged: true, ..Seeded::default() });
    }
    std::fs::create_dir_all(user)?;
    let mut out = Seeded::default();
    for name in names {
        let (from, to) = (bundled.join(&name), user.join(&name));
        if to.exists() || to.is_symlink() {
            out.kept += 1;
            continue;
        }
        let part = user.join(format!(".{name}.partial-{}", std::process::id()));
        let copied = copy_tree(&from, &part).and_then(|()| std::fs::rename(&part, &to));
        if let Err(e) = copied {
            let _ = std::fs::remove_dir_all(&part).or_else(|_| std::fs::remove_file(&part));
            return Err(e);
        }
        out.copied.push(name);
    }
    std::fs::write(&stamp, stamp_text)?;
    Ok(out)
}

/// Copy `from` (a file or a folder, recursively) to `to`, which must not exist.
fn copy_tree(from: &Path, to: &Path) -> std::io::Result<()> {
    if from.is_dir() {
        std::fs::create_dir(to)?;
        for e in std::fs::read_dir(from)? {
            let e = e?;
            copy_tree(&e.path(), &to.join(e.file_name()))?;
        }
        Ok(())
    } else {
        std::fs::copy(from, to).map(|_| ())
    }
}

/// Where the design library was found, and how.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Library {
    /// A repository checkout's `library/designs/`, used where it is.
    Repository(PathBuf),
    /// The user's own copy in the support folder, filled from the app bundle.
    Installed {
        path: PathBuf,
        /// What filling it did this time; `None` when there was no bundle to fill it from.
        seeded: Option<Seeded>,
    },
}

impl Library {
    /// The library's folder.
    #[must_use]
    pub fn path(&self) -> &Path {
        match self {
            Self::Repository(p) | Self::Installed { path: p, .. } => p,
        }
    }
}

/// The design library for an executable at `exe` run from `cwd`, with the support folder
/// `support`. In order: a repository's library above the executable (a developer's checkout,
/// `bin/` or `target/`); the user's copy in `support`, filled from the bundle's copy when the
/// executable is inside an app bundle that carries one ([`seed_library`]); a repository's
/// library above `cwd`; the user's copy when it exists. Nothing is ever written inside the
/// bundle.
///
/// # Errors
/// Never fails on a missing library (`Ok(None)`); fails when filling the user's copy fails
/// and no earlier copy is there to fall back on.
pub fn resolve_library(
    exe: Option<&Path>,
    cwd: Option<&Path>,
    support: Option<&Path>,
    version: &str,
) -> std::io::Result<Option<Library>> {
    if let Some(repo) = exe.and_then(library_above) {
        return Ok(Some(Library::Repository(repo)));
    }
    if let (Some(bundled), Some(support)) = (exe.and_then(bundled_library), support) {
        let user = user_library(support);
        return match seed_library(&bundled, &user, version) {
            Ok(s) => Ok(Some(Library::Installed { path: user, seeded: Some(s) })),
            Err(_) if user.is_dir() => Ok(Some(Library::Installed { path: user, seeded: None })),
            Err(e) => Err(e),
        };
    }
    if let Some(repo) = cwd.and_then(library_above) {
        return Ok(Some(Library::Repository(repo)));
    }
    Ok(support
        .map(user_library)
        .filter(|u| u.is_dir())
        .map(|path| Library::Installed { path, seeded: None }))
}

/// The design library this process opens on ([`resolve_library`] for the running executable,
/// the working directory and [`support_dir`]). Says on stderr when it copies designs in, and
/// when it cannot.
#[must_use]
pub fn library() -> Option<PathBuf> {
    let exe = std::env::current_exe().ok().and_then(|p| p.canonicalize().ok());
    let cwd = std::env::current_dir().ok();
    let support = support_dir();
    match resolve_library(
        exe.as_deref(),
        cwd.as_deref(),
        support.as_deref(),
        env!("CARGO_PKG_VERSION"),
    ) {
        Ok(lib) => {
            if let Some(Library::Installed { path, seeded: Some(s) }) = &lib {
                if !s.copied.is_empty() {
                    eprintln!(
                        "RNAtwine: copied {} design(s) from the app into {} ({} already there, \
                         left as they were)",
                        s.copied.len(),
                        path.display(),
                        s.kept
                    );
                }
            }
            lib.map(|l| l.path().to_path_buf())
        }
        Err(e) => {
            eprintln!("RNAtwine: the design library could not be copied out of the app: {e}");
            None
        }
    }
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
    /// Where the preferences file lives: `prefs.json` in [`support_dir`], that is
    /// `~/Library/Application Support/RNAtwine/` on macOS, `$XDG_CONFIG_HOME/rnatwine/` or
    /// `~/.config/rnatwine/` on other Unix, `%APPDATA%\rnatwine\` on Windows.
    #[must_use]
    pub fn path() -> Option<PathBuf> {
        support_dir().map(|d| d.join(PREFS_FILE))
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
