//! The capture script: a TOML file giving the window and the shots, each a state of the app to
//! put on screen and picture ([`super`]). It is read strictly: an unknown key, a value of the
//! wrong kind or a shot without a `step` is an error naming the shot, so a typo cannot drop a
//! state from a picture unnoticed. Paths are relative to the script, once `{name}` has been
//! replaced from `[paths]` and a leading `~` by the home folder.
//!
//! Long-form notes: docs/app.md

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use anyhow::{bail, ensure, Context, Result};
use rnatwine_run::camera::ViewPreset;
use rnatwine_run::scene::ColourMode;
use toml::{Table, Value};

use crate::app::{InspectPage, Step};
use crate::assemble::AssembleMode;

/// The keys of a shot and what each sets. Unknown keys are refused against this list, and
/// docs/app.md lists the same keys.
pub const SHOT_KEYS: &[(&str, &str)] = &[
    ("name", "the picture's file name, without .png; unique in the script"),
    ("section", "the manual section or figure panel it belongs to"),
    ("caption", "a caption stub, copied into the manifest"),
    ("theme", "light or dark (default dark, as the app starts)"),
    ("themes", "a list of themes: one shot each, named <name>-<theme>"),
    ("design", "a design of the library by name, or the path of a .dat"),
    ("setup", "one of the design's saved setups, by name"),
    ("run", "a run file (.rtrun) to open"),
    ("relax", "relax the design as set up before the picture"),
    ("relax_capture_s", "picture the relax this many seconds in, then stop it"),
    ("press_relax", "press Relax once, as set up, without waiting: a refusal is the picture"),
    ("step", "open, build, inspect, edit or export (required)"),
    ("page", "build: start, setup, tile, copies, lattice, blocks; inspect: run, compare, runs"),
    ("view", "coarse, twine, tube or atom (default coarse)"),
    ("geometry", "relaxed or drawn: the Drawn / Relaxed switch (default relaxed)"),
    ("drawn_model", "the drawing as a pale overlay on the relaxed model (View options)"),
    ("atoms", "build the full-atom structure, whatever the view (for the card)"),
    ("colour", "plain, displacement, flexibility, strand, reference, strain, bend, kl_role"),
    ("camera", "{ preset, yaw, pitch, roll, zoom, pan }: degrees, a factor, then points moved"),
    ("lamp", "{ azimuth, elevation, ambient, rim, edge }: the Camera window's lighting"),
    ("select", "a nucleotide index, or \"front\": a paired one near the view's middle"),
    ("window", "view_options, camera, about, settings, or quit (the unsaved-runs dialog)"),
    ("reference", "a structure, density map or run file to compare with"),
    (
        "map_relax",
        "{ resolution, hand, weight_scale, noise, check } or true: Relax into map with the \
         reference map, as Compare's form sets it",
    ),
    ("map_export", "a folder: the fitted .dat and PDB of the run on screen relaxed into a map"),
    ("overlay", "draw the reference over the model (default on, off for a run)"),
    ("edit", "start an editing session (step edit)"),
    ("apply", "an edit at the selection: slide+, slide-, +1bp, -1bp, +1nt or -1nt"),
    ("compare_runs", "Runs: compare the run on screen to the session's other run"),
    ("blocks", "From runs: the run on screen as a block, this many times"),
    ("scroll", "points to scroll the side panel down before the picture"),
    ("thermal", "the thermal motion on"),
    ("handle", "hover or pin: the loop whose two handles stand farthest apart"),
    ("open", "a file opened as Open opens it: a structure opens the import dialog"),
    ("wait_s", "seconds to wait once the state has settled, before the picture"),
    ("timeout_s", "seconds the state may take to settle before the shot gives up (900)"),
];

/// The keys of `camera = { ... }`.
pub(in crate::app) const CAMERA_KEYS: &[&str] = &["preset", "yaw", "pitch", "roll", "zoom", "pan"];
/// The keys of `lamp = { ... }`.
const LAMP_KEYS: &[&str] = &["azimuth", "elevation", "ambient", "rim", "edge"];
/// The keys of `[window]`.
const WINDOW_KEYS: &[&str] = &["width", "height", "ppp"];
/// The script's top-level keys.
const TOP_KEYS: &[&str] = &["window", "library", "paths", "shot"];

/// The light or the dark theme.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Theme {
    Light,
    Dark,
}

impl Theme {
    /// Its name in a script, a file name and the manifest.
    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            Self::Light => "light",
            Self::Dark => "dark",
        }
    }
}

/// A design: one of the library's, by name, or a `.dat` anywhere.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Design {
    Library(String),
    Dat(PathBuf),
}

impl Design {
    /// The design's name, as the app names it: the library entry, or the file's stem.
    #[must_use]
    pub fn name(&self) -> String {
        match self {
            Self::Library(n) => n.clone(),
            Self::Dat(p) => {
                p.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default()
            }
        }
    }
}

/// A page within a step.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::app) enum Page {
    /// Build: the start screen, with the saved setups and the kinds of build.
    Start,
    /// Build: the panel of what is set up.
    Setup,
    /// Build: a kind of build chosen from the start screen; `true` for the tile alone.
    Mode(AssembleMode, bool),
    Inspect(InspectPage),
}

/// How the model is drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum View {
    Coarse,
    /// The twine as laid rope.
    Twine,
    /// The twine as plain tubes.
    Tube,
    Atom,
}

/// The nucleotide to select.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Select {
    Nt(u32),
    /// A paired nucleotide near the view's middle that a click there would pick.
    Front,
}

/// A window over the app.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Panel {
    ViewOptions,
    Camera,
    About,
    Settings,
    /// The dialog asking about unsaved runs when the window is closed.
    Quit,
}

/// What is done with the loop whose handles stand farthest apart.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Handle {
    /// The pointer over its handle: the bubble naming it.
    Hover,
    /// Pinned, as a click on its handle pins it.
    Pin,
}

/// An edit made at the selected nucleotide, as Edit's buttons make it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Apply {
    /// Slide +1 bp (true) or -1 bp: one pair moved across the loop or motif.
    Slide(bool),
    /// A base pair (false) or an unpaired nucleotide (true) added (+1) or removed (-1).
    Length(i64, bool),
}

const APPLIES: &[(&str, Apply)] = &[
    ("slide+", Apply::Slide(true)),
    ("slide-", Apply::Slide(false)),
    ("+1bp", Apply::Length(1, false)),
    ("-1bp", Apply::Length(-1, false)),
    ("+1nt", Apply::Length(1, true)),
    ("-1nt", Apply::Length(-1, true)),
];

/// The camera, from the framing of the whole model: a named view, then turns in degrees about
/// the view's vertical (yaw), horizontal (pitch) and depth (roll) axes, then a zoom factor
/// (above 1 is closer), then a pan: the points the model moves right and down in the view, as
/// a drag moves it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CameraSpec {
    pub preset: ViewPreset,
    pub yaw: f32,
    pub pitch: f32,
    pub roll: f32,
    pub zoom: f32,
    pub pan: [f32; 2],
}

impl Default for CameraSpec {
    fn default() -> Self {
        Self {
            preset: ViewPreset::Canonical,
            yaw: 0.0,
            pitch: 0.0,
            roll: 0.0,
            zoom: 1.0,
            pan: [0.0, 0.0],
        }
    }
}

/// The lighting, as the Camera window sets it: where the lamp stands (degrees), and the shadow
/// fill, rim and outline of the shot's ground. Unset values keep the app's.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct LampSpec {
    pub azimuth: Option<f32>,
    pub elevation: Option<f32>,
    pub ambient: Option<f32>,
    pub rim: Option<f32>,
    pub edge: Option<f32>,
}

/// What View options draws besides the model: the loop handles and labels over the view, and
/// the bonds, markers and fading of the drawing. A shot that gives none keeps the app's.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ViewShow {
    pub loop_labels: bool,
    pub base_pairs: bool,
    pub loop_bonds: bool,
    pub bkl_bonds: bool,
    pub crossovers: bool,
    pub clashes: bool,
    pub dim_rest: bool,
}

/// The window: its inner size in points and its pixels per point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WindowSize {
    pub width: f32,
    pub height: f32,
    pub ppp: f32,
}

impl Default for WindowSize {
    fn default() -> Self {
        Self { width: 1440.0, height: 900.0, ppp: 2.0 }
    }
}

/// One picture: the state to put on screen and what the manifest says of it.
#[derive(Debug, Clone, PartialEq)]
pub struct Shot {
    pub name: String,
    pub section: String,
    pub caption: String,
    pub theme: Theme,
    pub design: Option<Design>,
    pub setup: Option<String>,
    pub run: Option<PathBuf>,
    pub relax: bool,
    pub relax_capture_s: Option<f64>,
    pub press_relax: bool,
    pub(in crate::app) step: Step,
    pub(in crate::app) page: Option<Page>,
    pub view: View,
    /// The geometry a relax started from (the Drawn switch) rather than its result.
    pub drawn: bool,
    pub drawn_model: bool,
    /// The rest of View options' toggles; `None` keeps the app's.
    pub show: Option<ViewShow>,
    pub atoms: bool,
    pub colour: Option<ColourMode>,
    pub camera: CameraSpec,
    pub lamp: Option<LampSpec>,
    pub select: Option<Select>,
    pub window: Option<Panel>,
    pub reference: Option<PathBuf>,
    /// Relax the run on screen into the reference map, with these settings.
    pub map_relax: Option<MapRelaxSpec>,
    /// Write the fitted structures of the map run on screen into this folder.
    pub map_export: Option<PathBuf>,
    pub overlay: Option<bool>,
    pub edit: bool,
    pub apply: Option<Apply>,
    pub compare_runs: bool,
    pub blocks: Option<usize>,
    /// Points the side panel is scrolled down.
    pub scroll: f32,
    pub thermal: bool,
    pub handle: Option<Handle>,
    pub open: Option<PathBuf>,
    pub wait_s: f64,
    pub timeout_s: f64,
}

/// Compare's Relax into map form, as a shot sets it: `None` keeps the form's value (the
/// resolution the map states, the hand `auto`, weight scale 1, the residual's noise, no check).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct MapRelaxSpec {
    pub resolution: Option<f64>,
    pub hand: Option<rnatwine_run::experiment::Hand>,
    pub weight_scale: Option<f64>,
    pub noise: Option<rnatwine_run::maprelax::NoiseFrom>,
    pub check: Option<PathBuf>,
}

/// The keys of `map_relax = { ... }`.
const MAP_RELAX_KEYS: &[&str] = &["resolution", "hand", "weight_scale", "noise", "check"];

fn map_relax_table(
    t: &Table,
    vars: &HashMap<String, PathBuf>,
    base: &Path,
) -> Result<MapRelaxSpec> {
    refuse_unknown(t, MAP_RELAX_KEYS, "map_relax")?;
    let mut m = MapRelaxSpec::default();
    for (k, v) in t {
        match k.as_str() {
            "resolution" => m.resolution = Some(number_of(v, k)?),
            "hand" => m.hand = Some(rnatwine_run::experiment::Hand::parse(text_of(v, k)?)?),
            "weight_scale" => m.weight_scale = Some(number_of(v, k)?),
            "noise" => m.noise = Some(rnatwine_run::maprelax::NoiseFrom::parse(text_of(v, k)?)?),
            _ => m.check = Some(expand(text_of(v, k)?, vars, base)?),
        }
    }
    Ok(m)
}

/// A whole script.
#[derive(Debug, Clone, PartialEq)]
pub struct Script {
    /// Where it was read from.
    pub path: PathBuf,
    pub window: WindowSize,
    /// The design library the shots' design names are found in; `None` uses the repository's.
    pub library: Option<PathBuf>,
    pub shots: Vec<Shot>,
}

impl Script {
    /// Read the script at `path`.
    ///
    /// # Errors
    /// When it cannot be read or is not a valid script.
    pub fn load(path: &Path) -> Result<Self> {
        let text =
            std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        Self::parse(&text, path).with_context(|| format!("in {}", path.display()))
    }

    /// Parse `text`, as if read from `path`: relative paths are taken from `path`'s folder.
    ///
    /// # Errors
    /// On an unknown key, a value of the wrong kind or out of range, a shot without a step,
    /// a page its step does not have, or two shots of one name.
    pub fn parse(text: &str, path: &Path) -> Result<Self> {
        let top: Table = text.parse().context("not valid TOML")?;
        refuse_unknown(&top, TOP_KEYS, "the script")?;
        let base = path.parent().map_or_else(PathBuf::new, Path::to_path_buf);
        let vars = match top.get("paths") {
            None => HashMap::new(),
            Some(Value::Table(t)) => paths_table(t, &base)?,
            Some(_) => bail!("[paths] must be a table of names and paths"),
        };
        let window = match top.get("window") {
            None => WindowSize::default(),
            Some(Value::Table(t)) => window_table(t)?,
            Some(_) => bail!("[window] must be a table"),
        };
        let library = match top.get("library") {
            None => None,
            Some(v) => Some(expand(text_of(v, "library")?, &vars, &base)?),
        };
        let Some(Value::Array(list)) = top.get("shot") else {
            bail!("no shots: a script needs at least one [[shot]]");
        };
        let mut shots = Vec::new();
        for (k, v) in list.iter().enumerate() {
            let Value::Table(t) = v else { bail!("shot {}: not a table", k + 1) };
            let label = t
                .get("name")
                .and_then(Value::as_str)
                .map_or_else(|| format!("shot {}", k + 1), |n| format!("shot '{n}'"));
            shots.extend(shot_table(t, &vars, &base).context(label)?);
        }
        // Names are file names: a repeat would overwrite a picture. Checked after `themes`.
        let mut seen = HashSet::new();
        for s in &shots {
            ensure!(seen.insert(s.name.clone()), "two shots are named '{}'", s.name);
        }
        Ok(Self { path: path.to_path_buf(), window, library, shots })
    }
}

/// Refuse any key of `t` not in `known`, naming the ones that are.
pub(in crate::app) fn refuse_unknown(t: &Table, known: &[&str], what: &str) -> Result<()> {
    for k in t.keys() {
        ensure!(
            known.contains(&k.as_str()),
            "unknown key '{k}' in {what}; known keys: {}",
            known.join(", ")
        );
    }
    Ok(())
}

pub(in crate::app) fn text_of<'a>(v: &'a Value, key: &str) -> Result<&'a str> {
    v.as_str().with_context(|| format!("'{key}' must be a string"))
}

pub(in crate::app) fn number_of(v: &Value, key: &str) -> Result<f64> {
    match v {
        Value::Float(x) => Ok(*x),
        Value::Integer(i) => Ok(*i as f64),
        _ => bail!("'{key}' must be a number"),
    }
}

pub(in crate::app) fn bool_of(v: &Value, key: &str) -> Result<bool> {
    v.as_bool().with_context(|| format!("'{key}' must be true or false"))
}

/// `[paths]`: each a name and a path, `~` and relative paths resolved; no `{name}` inside.
pub(in crate::app) fn paths_table(t: &Table, base: &Path) -> Result<HashMap<String, PathBuf>> {
    let mut out = HashMap::new();
    for (k, v) in t {
        let raw = text_of(v, k)?;
        ensure!(!raw.contains('{'), "[paths] {k}: a path here cannot use another name");
        out.insert(k.clone(), expand(raw, &HashMap::new(), base)?);
    }
    Ok(out)
}

/// A path from the script: `{name}` from `[paths]`, then a leading `~` as the home folder, then
/// relative to the script's folder `base`.
pub(in crate::app) fn expand(
    raw: &str,
    vars: &HashMap<String, PathBuf>,
    base: &Path,
) -> Result<PathBuf> {
    let mut s = String::new();
    let mut rest = raw;
    while let Some(i) = rest.find('{') {
        let j = rest[i..].find('}').with_context(|| format!("'{raw}': an unclosed '{{'"))? + i;
        let name = &rest[i + 1..j];
        let Some(p) = vars.get(name) else {
            let mut known: Vec<&str> = vars.keys().map(String::as_str).collect();
            known.sort_unstable();
            bail!("'{raw}': no path named '{name}' in [paths] (it has: {})", known.join(", "));
        };
        s.push_str(&rest[..i]);
        s.push_str(&p.to_string_lossy());
        rest = &rest[j + 1..];
    }
    s.push_str(rest);
    // `~` at the start only, as a shell expands it; `~user` is left as written.
    let p = match s.strip_prefix('~') {
        Some(tail) if tail.is_empty() || tail.starts_with('/') => {
            let home = std::env::var_os("HOME").context("'~' used but HOME is not set")?;
            PathBuf::from(home).join(tail.trim_start_matches('/'))
        }
        _ => PathBuf::from(s),
    };
    Ok(if p.is_absolute() { p } else { base.join(p) })
}

fn window_table(t: &Table) -> Result<WindowSize> {
    refuse_unknown(t, WINDOW_KEYS, "[window]")?;
    let mut w = WindowSize::default();
    for (k, v) in t {
        let x = number_of(v, k)? as f32;
        match k.as_str() {
            "width" => w.width = x,
            "height" => w.height = x,
            _ => w.ppp = x,
        }
    }
    // 900 x 600 is the app's least window (main.rs): below it the layout is not the app's.
    ensure!(
        (900.0..=8000.0).contains(&w.width) && (600.0..=8000.0).contains(&w.height),
        "[window] {} x {} points: the app's least window is 900 x 600",
        w.width,
        w.height
    );
    ensure!((0.5..=4.0).contains(&w.ppp), "[window] ppp {} is outside 0.5 to 4", w.ppp);
    Ok(w)
}

/// Pick `word` from `choices`, or say what the choices are.
pub(in crate::app) fn one_of<T: Copy>(word: &str, key: &str, choices: &[(&str, T)]) -> Result<T> {
    choices.iter().find(|c| c.0 == word).map(|c| c.1).with_context(|| {
        let names: Vec<&str> = choices.iter().map(|c| c.0).collect();
        format!("'{key}' = \"{word}\": expected one of {}", names.join(", "))
    })
}

const STEPS: &[(&str, Step)] = &[
    ("open", Step::Open),
    ("build", Step::Build),
    ("inspect", Step::Inspect),
    ("edit", Step::Edit),
    ("export", Step::Export),
];

const BUILD_PAGES: &[(&str, Page)] = &[
    ("start", Page::Start),
    ("setup", Page::Setup),
    ("tile", Page::Mode(AssembleMode::Copies, true)),
    ("copies", Page::Mode(AssembleMode::Copies, false)),
    ("lattice", Page::Mode(AssembleMode::Lattice, false)),
    ("blocks", Page::Mode(AssembleMode::Blocks, false)),
];

const INSPECT_PAGES: &[(&str, Page)] = &[
    ("run", Page::Inspect(InspectPage::Results)),
    ("compare", Page::Inspect(InspectPage::Experiment)),
    ("runs", Page::Inspect(InspectPage::Runs)),
];

pub(in crate::app) const VIEWS: &[(&str, View)] =
    &[("coarse", View::Coarse), ("twine", View::Twine), ("tube", View::Tube), ("atom", View::Atom)];

pub(in crate::app) const COLOURS: &[(&str, ColourMode)] = &[
    ("plain", ColourMode::Uniform),
    ("displacement", ColourMode::Displacement),
    ("flexibility", ColourMode::Flexibility),
    ("strand", ColourMode::FiveToThree),
    ("reference", ColourMode::Reference),
    ("strain", ColourMode::Strain),
    ("bend", ColourMode::BendChange),
    ("kl_role", ColourMode::KlRole),
];

const PANELS: &[(&str, Panel)] = &[
    ("view_options", Panel::ViewOptions),
    ("camera", Panel::Camera),
    ("about", Panel::About),
    ("settings", Panel::Settings),
    ("quit", Panel::Quit),
];

pub(in crate::app) const PRESETS: &[(&str, ViewPreset)] = &[
    ("front", ViewPreset::Canonical),
    ("long", ViewPreset::DownLong),
    ("second", ViewPreset::DownSecond),
    ("quarter", ViewPreset::RollQuarter),
];

pub(in crate::app) const THEMES: &[(&str, Theme)] =
    &[("light", Theme::Light), ("dark", Theme::Dark)];

/// One `[[shot]]`: one shot, or one for each of its `themes`.
fn shot_table(t: &Table, vars: &HashMap<String, PathBuf>, base: &Path) -> Result<Vec<Shot>> {
    let known: Vec<&str> = SHOT_KEYS.iter().map(|k| k.0).collect();
    refuse_unknown(t, &known, "the shot")?;
    let get = |k: &str| t.get(k);
    let text = |k: &str| get(k).map(|v| text_of(v, k)).transpose();
    let path = |k: &str| text(k)?.map(|r| expand(r, vars, base)).transpose();
    let name = text("name")?.context("a shot needs a name")?.to_string();
    ensure!(
        !name.is_empty()
            && name.chars().all(|c| c.is_ascii_alphanumeric() || "-_.".contains(c))
            && !name.starts_with('.'),
        "name '{name}': use letters, digits, '-', '_' and '.' (it names a file)"
    );
    let step = one_of(text("step")?.context("a shot needs a step")?, "step", STEPS)?;
    let page = match (text("page")?, step) {
        (None, _) => None,
        (Some(p), Step::Build) => Some(one_of(p, "page", BUILD_PAGES)?),
        (Some(p), Step::Inspect) => Some(one_of(p, "page", INSPECT_PAGES)?),
        (Some(p), s) => bail!("page '{p}': the {s:?} step has no pages"),
    };
    // A library entry's name holds no '/' and no '.dat': anything that does is a path.
    let design = text("design")?.map(|d| {
        if d.ends_with(".dat") || d.contains('/') {
            expand(d, vars, base).map(Design::Dat)
        } else {
            Ok(Design::Library(d.to_string()))
        }
    });
    let flag = |k: &str| get(k).map_or(Ok(false), |v| bool_of(v, k));
    let seconds = |k: &str, d: f64| -> Result<f64> {
        let x = get(k).map_or(Ok(d), |v| number_of(v, k))?;
        ensure!(x.is_finite() && x >= 0.0, "'{k}' must be a number of seconds, not {x}");
        Ok(x)
    };
    // A relax pictured under way is stopped after its picture, so it needs a relax to start.
    let relax = flag("relax")?;
    let relax_capture_s = match get("relax_capture_s") {
        None => None,
        Some(_) => Some(seconds("relax_capture_s", 0.0)?),
    };
    ensure!(relax || relax_capture_s.is_none(), "'relax_capture_s' needs relax = true");
    let edit = flag("edit")?;
    ensure!(!edit || step == Step::Edit, "'edit' starts a session on the edit step only");
    let apply = text("apply")?.map(|a| one_of(a, "apply", APPLIES)).transpose()?;
    ensure!(apply.is_none() || (edit && get("select").is_some()), "'apply' needs edit and select");
    let press_relax = flag("press_relax")?;
    ensure!(!(press_relax && relax), "give 'relax' or 'press_relax', not both");
    let blocks = match get("blocks") {
        None => None,
        Some(Value::Integer(n)) if (1..=16).contains(n) => Some(*n as usize),
        Some(_) => bail!("'blocks' must be a count from 1 to 16"),
    };
    let scroll = match get("scroll") {
        None => 0.0,
        Some(v) => number_of(v, "scroll")?,
    };
    ensure!(scroll.is_finite() && scroll >= 0.0, "'scroll' must be points, 0 or more");
    let select = match get("select") {
        None => None,
        Some(Value::Integer(i)) => {
            Some(Select::Nt(u32::try_from(*i).context("'select' must be a nucleotide index")?))
        }
        Some(Value::String(s)) if s == "front" => Some(Select::Front),
        Some(_) => bail!("'select' must be a nucleotide index or \"front\""),
    };
    let geometry = [("relaxed", false), ("drawn", true)];
    let shot = Shot {
        name: name.clone(),
        section: text("section")?.unwrap_or_default().to_string(),
        caption: text("caption")?.unwrap_or_default().to_string(),
        theme: Theme::Dark,
        design: design.transpose()?,
        setup: text("setup")?.map(str::to_string),
        run: path("run")?,
        relax,
        relax_capture_s,
        press_relax,
        step,
        page,
        view: text("view")?.map_or(Ok(View::Coarse), |v| one_of(v, "view", VIEWS))?,
        drawn: text("geometry")?.map_or(Ok(false), |g| one_of(g, "geometry", &geometry))?,
        drawn_model: flag("drawn_model")?,
        show: None,
        atoms: flag("atoms")?,
        colour: text("colour")?.map(|c| one_of(c, "colour", COLOURS)).transpose()?,
        camera: match get("camera") {
            None => CameraSpec::default(),
            Some(Value::Table(c)) => camera_table(c)?,
            Some(_) => bail!("'camera' must be a table: camera = {{ yaw = 30 }}"),
        },
        lamp: match get("lamp") {
            None => None,
            Some(Value::Table(l)) => Some(lamp_table(l)?),
            Some(_) => bail!("'lamp' must be a table: lamp = {{ azimuth = 160 }}"),
        },
        select,
        window: text("window")?.map(|w| one_of(w, "window", PANELS)).transpose()?,
        reference: path("reference")?,
        map_relax: match get("map_relax") {
            None | Some(Value::Boolean(false)) => None,
            Some(Value::Boolean(true)) => Some(MapRelaxSpec::default()),
            Some(Value::Table(m)) => Some(map_relax_table(m, vars, base)?),
            Some(_) => {
                bail!("'map_relax' must be true or a table: map_relax = {{ resolution = 6.2 }}")
            }
        },
        map_export: path("map_export")?,
        overlay: get("overlay").map(|v| bool_of(v, "overlay")).transpose()?,
        edit,
        apply,
        compare_runs: flag("compare_runs")?,
        blocks,
        scroll: scroll as f32,
        thermal: flag("thermal")?,
        handle: text("handle")?
            .map(|h| one_of(h, "handle", &[("hover", Handle::Hover), ("pin", Handle::Pin)]))
            .transpose()?,
        open: path("open")?,
        wait_s: seconds("wait_s", 0.0)?,
        timeout_s: seconds("timeout_s", 900.0)?,
    };
    match (get("theme"), get("themes")) {
        (Some(_), Some(_)) => bail!("give 'theme' or 'themes', not both"),
        (Some(v), None) => {
            let theme = one_of(text_of(v, "theme")?, "theme", THEMES)?;
            Ok(vec![Shot { theme, ..shot }])
        }
        (None, None) => Ok(vec![shot]),
        // Each theme's shot keeps every other key: the pair differ in the ground alone.
        (None, Some(v)) => {
            let list = v.as_array().context("'themes' must be a list: [\"light\", \"dark\"]")?;
            ensure!(!list.is_empty(), "'themes' is empty");
            list.iter()
                .map(|w| {
                    let theme = one_of(text_of(w, "themes")?, "themes", THEMES)?;
                    Ok(Shot { name: format!("{name}-{}", theme.word()), theme, ..shot.clone() })
                })
                .collect()
        }
    }
}

pub(in crate::app) fn camera_table(t: &Table) -> Result<CameraSpec> {
    refuse_unknown(t, CAMERA_KEYS, "camera")?;
    let mut c = CameraSpec::default();
    for (k, v) in t {
        match k.as_str() {
            "preset" => c.preset = one_of(text_of(v, "preset")?, "preset", PRESETS)?,
            "zoom" => {
                c.zoom = number_of(v, k)? as f32;
                ensure!(c.zoom > 0.0, "camera zoom must be above 0");
            }
            "pan" => {
                let xy = v.as_array().filter(|a| a.len() == 2).context(
                    "camera pan must be [right, down], points: pan = [200, 0] moves the model right",
                )?;
                c.pan = [number_of(&xy[0], "pan")? as f32, number_of(&xy[1], "pan")? as f32];
            }
            "yaw" => c.yaw = number_of(v, k)? as f32,
            "pitch" => c.pitch = number_of(v, k)? as f32,
            _ => c.roll = number_of(v, k)? as f32,
        }
    }
    Ok(c)
}

pub(in crate::app) fn lamp_table(t: &Table) -> Result<LampSpec> {
    refuse_unknown(t, LAMP_KEYS, "lamp")?;
    let mut l = LampSpec::default();
    for (k, v) in t {
        let x = Some(number_of(v, k)? as f32);
        match k.as_str() {
            "azimuth" => l.azimuth = x,
            "elevation" => l.elevation = x,
            "ambient" => l.ambient = x,
            "rim" => l.rim = x,
            _ => l.edge = x,
        }
    }
    for x in [l.ambient, l.rim, l.edge].into_iter().flatten() {
        ensure!((0.0..=1.0).contains(&x), "lamp ambient, rim and edge are shares, 0 to 1");
    }
    Ok(l)
}

#[cfg(test)]
#[path = "../../tests/app_capture_script.rs"]
mod tests;
