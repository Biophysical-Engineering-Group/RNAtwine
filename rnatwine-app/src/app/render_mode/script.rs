//! The render script: a TOML file of images, each a state of the app and how its 3D view is
//! drawn ([`super`]). It is read strictly, with the capture script's readers and types
//! ([`crate::app::capture::script`]): an unknown key, a value of the wrong kind or out of
//! range is an error naming the image. Paths are relative to the script, once `{name}` has
//! been replaced from `[paths]` and a leading `~` by the home folder.
//!
//! Long-form notes: docs/app.md

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use anyhow::{bail, ensure, Context, Result};
use rnatwine_run::scene::ColourMode;
use toml::{Table, Value};

use crate::app::capture::script::{
    bool_of, camera_table, expand, lamp_table, number_of, one_of, paths_table, refuse_unknown,
    text_of, CameraSpec, Design, LampSpec, Theme, View, CAMERA_KEYS, COLOURS, THEMES, VIEWS,
};

/// The keys of an image and what each sets. Unknown keys are refused against this list, and
/// docs/app.md lists the same keys.
pub const IMAGE_KEYS: &[(&str, &str)] = &[
    ("name", "the image's file name, without .png; unique in the script"),
    ("theme", "light or dark (default dark, as the app starts): the model's colors and light"),
    ("themes", "a list of themes: one image each, named <name>-<theme>"),
    ("design", "a design of the library by name, or the path of a .dat"),
    ("setup", "one of the design's saved setups, by name"),
    ("run", "a run file (.rtrun) to open"),
    ("relax", "relax the design as set up before the picture"),
    ("view", "coarse, twine (rope), tube (plain tubes) or atom (default coarse)"),
    ("geometry", "relaxed or drawn: the Drawn / Relaxed switch (default relaxed)"),
    ("colour", "plain, displacement, flexibility, strand, reference, strain, bend, kl_role"),
    ("camera", "{ preset, yaw, pitch, roll, zoom, pan, fit }: capture's, and the framing"),
    ("lamp", "{ azimuth, elevation, ambient, rim, edge }: the Camera window's lighting"),
    ("show", "View options: { loop_labels, base_pairs, loop_bonds, bkl_bonds, ... }"),
    ("background", "transparent, theme (the view's ground; default) or #rrggbb"),
    ("size", "[width, height] pixels, or a width alone, the height from the framed model"),
    ("supersample", "samples along each side of a pixel, 1 to 4 (default 2)"),
    ("reference", "a structure, density map or run file, compared with and drawn over"),
    ("overlay", "draw the reference over the model (default on)"),
    ("timeout_s", "seconds the state may take to settle before the image gives up (900)"),
];

/// The keys of `show = { ... }`, View options' toggles.
pub const SHOW_KEYS: &[&str] = &[
    "loop_labels",
    "base_pairs",
    "loop_bonds",
    "bkl_bonds",
    "crossovers",
    "clashes",
    "drawn_model",
    "dim_rest",
];

/// The script's top-level keys.
const TOP_KEYS: &[&str] = &["library", "paths", "image"];

/// The least and the most pixels along a side: the GPU's largest texture is 8192 on most.
pub const SIDE: (u32, u32) = (16, 8192);

/// An image's size when it gives none, pixels.
pub const SIZE_DEFAULT: (u32, u32) = (1600, 1000);

/// The margin a framing leaves at each side, a share of the side, when `fit` is on.
pub const FIT_DEFAULT: f32 = 0.05;

/// The widest margin `fit` takes: past it the model would be a speck.
pub const FIT_MAX: f32 = 0.45;

/// What the view is drawn on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Background {
    /// Nothing: alpha 0 wherever the model is not.
    Transparent,
    /// The view's ground in the image's theme.
    Theme,
    /// A color, sRGB.
    Colour([u8; 3]),
}

impl Background {
    /// Its name in a script and the manifest.
    #[must_use]
    pub fn word(self) -> String {
        match self {
            Self::Transparent => "transparent".into(),
            Self::Theme => "theme".into(),
            Self::Colour([r, g, b]) => format!("#{r:02x}{g:02x}{b:02x}"),
        }
    }
}

/// How large an image is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Size {
    Pixels(u32, u32),
    /// The width, the height following the framed model's shape.
    Width(u32),
}

/// View options' toggles. The loop handles and labels are off unless asked for; the rest
/// start as the app does.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Show {
    pub loop_labels: bool,
    pub base_pairs: bool,
    pub loop_bonds: bool,
    pub bkl_bonds: bool,
    pub crossovers: bool,
    pub clashes: bool,
    pub drawn_model: bool,
    pub dim_rest: bool,
}

impl Default for Show {
    fn default() -> Self {
        let v = crate::build_draw::ViewOptions::default();
        Self {
            loop_labels: false,
            base_pairs: v.show_rungs,
            loop_bonds: v.show_kl,
            bkl_bonds: v.show_bkl,
            crossovers: v.show_crossovers,
            clashes: v.show_clashes,
            drawn_model: v.show_built,
            dim_rest: v.dim_unhighlighted,
        }
    }
}

/// One image: the state to put on the app and how its view is drawn.
#[derive(Debug, Clone, PartialEq)]
pub struct Image {
    pub name: String,
    pub theme: Theme,
    pub design: Option<Design>,
    pub setup: Option<String>,
    pub run: Option<PathBuf>,
    pub relax: bool,
    pub view: View,
    /// The geometry a relax started from (the Drawn switch) rather than its result.
    pub drawn: bool,
    pub colour: Option<ColourMode>,
    pub camera: CameraSpec,
    /// Framed to fill the image but for this margin at each side, a share of the side; `None`
    /// keeps the app's framing of the whole model.
    pub fit: Option<f32>,
    pub lamp: Option<LampSpec>,
    pub show: Show,
    pub background: Background,
    pub size: Size,
    pub supersample: u32,
    pub reference: Option<PathBuf>,
    pub overlay: bool,
    pub timeout_s: f64,
}

/// A whole script.
#[derive(Debug, Clone, PartialEq)]
pub struct Script {
    /// Where it was read from.
    pub path: PathBuf,
    /// The design library the images' design names are found in; `None` uses the repository's.
    pub library: Option<PathBuf>,
    pub images: Vec<Image>,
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
    /// On an unknown key, a value of the wrong kind or out of range, an image with nothing to
    /// draw, or two images of one name.
    pub fn parse(text: &str, path: &Path) -> Result<Self> {
        let top: Table = text.parse().context("not valid TOML")?;
        refuse_unknown(&top, TOP_KEYS, "the script")?;
        let base = path.parent().map_or_else(PathBuf::new, Path::to_path_buf);
        let vars = match top.get("paths") {
            None => HashMap::new(),
            Some(Value::Table(t)) => paths_table(t, &base)?,
            Some(_) => bail!("[paths] must be a table of names and paths"),
        };
        let library = match top.get("library") {
            None => None,
            Some(v) => Some(expand(text_of(v, "library")?, &vars, &base)?),
        };
        let Some(Value::Array(list)) = top.get("image") else {
            bail!("no images: a script needs at least one [[image]]");
        };
        let mut images = Vec::new();
        for (k, v) in list.iter().enumerate() {
            let Value::Table(t) = v else { bail!("image {}: not a table", k + 1) };
            let label = t
                .get("name")
                .and_then(Value::as_str)
                .map_or_else(|| format!("image {}", k + 1), |n| format!("image '{n}'"));
            images.extend(image_table(t, &vars, &base).context(label)?);
        }
        // Names are file names: a repeat would overwrite a picture. Checked after `themes`.
        let mut seen = HashSet::new();
        for i in &images {
            ensure!(seen.insert(i.name.clone()), "two images are named '{}'", i.name);
        }
        Ok(Self { path: path.to_path_buf(), library, images })
    }
}

/// A count from a script: a whole number in `range`.
fn count_of(v: &Value, key: &str, range: std::ops::RangeInclusive<u32>) -> Result<u32> {
    match v {
        Value::Integer(i) if u32::try_from(*i).is_ok_and(|n| range.contains(&n)) => Ok(*i as u32),
        _ => bail!("'{key}' must be a whole number from {} to {}", range.start(), range.end()),
    }
}

/// One `[[image]]`: one image, or one for each of its `themes`.
fn image_table(t: &Table, vars: &HashMap<String, PathBuf>, base: &Path) -> Result<Vec<Image>> {
    let known: Vec<&str> = IMAGE_KEYS.iter().map(|k| k.0).collect();
    refuse_unknown(t, &known, "the image")?;
    let get = |k: &str| t.get(k);
    let text = |k: &str| get(k).map(|v| text_of(v, k)).transpose();
    let path = |k: &str| text(k)?.map(|r| expand(r, vars, base)).transpose();
    let name = text("name")?.context("an image needs a name")?.to_string();
    ensure!(
        !name.is_empty()
            && name.chars().all(|c| c.is_ascii_alphanumeric() || "-_.".contains(c))
            && !name.starts_with('.'),
        "name '{name}': use letters, digits, '-', '_' and '.' (it names a file)"
    );
    // A library entry's name holds no '/' and no '.dat': anything that does is a path.
    let design = text("design")?
        .map(|d| {
            if d.ends_with(".dat") || d.contains('/') {
                expand(d, vars, base).map(Design::Dat)
            } else {
                Ok(Design::Library(d.to_string()))
            }
        })
        .transpose()?;
    let run = path("run")?;
    ensure!(design.is_some() || run.is_some(), "an image needs a design or a run to draw");
    let flag = |k: &str| get(k).map_or(Ok(false), |v| bool_of(v, k));
    let (camera, fit) = match get("camera") {
        None => (CameraSpec::default(), Some(FIT_DEFAULT)),
        Some(Value::Table(c)) => camera_with_fit(c)?,
        Some(_) => bail!("'camera' must be a table: camera = {{ yaw = 30, fit = 0.05 }}"),
    };
    let geometry = [("relaxed", false), ("drawn", true)];
    let timeout_s = get("timeout_s").map_or(Ok(900.0), |v| number_of(v, "timeout_s"))?;
    ensure!(timeout_s.is_finite() && timeout_s >= 0.0, "'timeout_s' must be seconds, 0 or more");
    let image = Image {
        name: name.clone(),
        theme: Theme::Dark,
        design,
        setup: text("setup")?.map(str::to_string),
        run,
        relax: flag("relax")?,
        view: text("view")?.map_or(Ok(View::Coarse), |v| one_of(v, "view", VIEWS))?,
        drawn: text("geometry")?.map_or(Ok(false), |g| one_of(g, "geometry", &geometry))?,
        colour: text("colour")?.map(|c| one_of(c, "colour", COLOURS)).transpose()?,
        camera,
        fit,
        lamp: match get("lamp") {
            None => None,
            Some(Value::Table(l)) => Some(lamp_table(l)?),
            Some(_) => bail!("'lamp' must be a table: lamp = {{ azimuth = 160 }}"),
        },
        show: match get("show") {
            None => Show::default(),
            Some(Value::Table(s)) => show_table(s)?,
            Some(_) => bail!("'show' must be a table: show = {{ drawn_model = true }}"),
        },
        background: text("background")?.map_or(Ok(Background::Theme), background_of)?,
        size: get("size").map_or(Ok(Size::Pixels(SIZE_DEFAULT.0, SIZE_DEFAULT.1)), size_of)?,
        supersample: get("supersample").map_or(Ok(2), |v| count_of(v, "supersample", 1..=4))?,
        reference: path("reference")?,
        overlay: get("overlay").map_or(Ok(true), |v| bool_of(v, "overlay"))?,
        timeout_s,
    };
    match (get("theme"), get("themes")) {
        (Some(_), Some(_)) => bail!("give 'theme' or 'themes', not both"),
        (Some(v), None) => {
            let theme = one_of(text_of(v, "theme")?, "theme", THEMES)?;
            Ok(vec![Image { theme, ..image }])
        }
        (None, None) => Ok(vec![image]),
        // Each theme's image keeps every other key: the pair differ in the theme alone.
        (None, Some(v)) => {
            let list = v.as_array().context("'themes' must be a list: [\"light\", \"dark\"]")?;
            ensure!(!list.is_empty(), "'themes' is empty");
            list.iter()
                .map(|w| {
                    let theme = one_of(text_of(w, "themes")?, "themes", THEMES)?;
                    Ok(Image { name: format!("{name}-{}", theme.word()), theme, ..image.clone() })
                })
                .collect()
        }
    }
}

/// `camera = { ... }`: capture's keys, read by its reader, and `fit`: `true` for the default
/// margin, `false` for the app's framing, or the margin, a share of each side.
fn camera_with_fit(t: &Table) -> Result<(CameraSpec, Option<f32>)> {
    let mut known = CAMERA_KEYS.to_vec();
    known.push("fit");
    refuse_unknown(t, &known, "camera")?;
    let mut rest = t.clone();
    // `fit` is the render's own; the rest go to capture's reader, which knows no `fit`.
    let fit = match rest.remove("fit") {
        None | Some(Value::Boolean(true)) => Some(FIT_DEFAULT),
        Some(Value::Boolean(false)) => None,
        Some(v) => {
            let m = number_of(&v, "fit")
                .context("camera fit must be true, false or a margin from 0 to 0.45")?;
            ensure!(
                (0.0..=f64::from(FIT_MAX)).contains(&m),
                "camera fit {m}: the margin is a share of each side, from 0 to {FIT_MAX}"
            );
            Some(m as f32)
        }
    };
    Ok((camera_table(&rest)?, fit))
}

fn show_table(t: &Table) -> Result<Show> {
    refuse_unknown(t, SHOW_KEYS, "show")?;
    let mut s = Show::default();
    for (k, v) in t {
        let on = bool_of(v, k)?;
        match k.as_str() {
            "loop_labels" => s.loop_labels = on,
            "base_pairs" => s.base_pairs = on,
            "loop_bonds" => s.loop_bonds = on,
            "bkl_bonds" => s.bkl_bonds = on,
            "crossovers" => s.crossovers = on,
            "clashes" => s.clashes = on,
            "drawn_model" => s.drawn_model = on,
            _ => s.dim_rest = on,
        }
    }
    Ok(s)
}

fn background_of(word: &str) -> Result<Background> {
    match word {
        "transparent" => Ok(Background::Transparent),
        "theme" => Ok(Background::Theme),
        hex => {
            let digits = hex
                .strip_prefix('#')
                .filter(|d| d.len() == 6 && d.chars().all(|c| c.is_ascii_hexdigit()));
            let d = digits.with_context(|| {
                format!("background \"{hex}\": expected transparent, theme or #rrggbb")
            })?;
            let at = |k: usize| u8::from_str_radix(&d[k..k + 2], 16).expect("hex digits");
            Ok(Background::Colour([at(0), at(2), at(4)]))
        }
    }
}

fn size_of(v: &Value) -> Result<Size> {
    let side = |v: &Value| count_of(v, "size", SIDE.0..=SIDE.1);
    match v {
        Value::Array(a) if a.len() == 2 => Ok(Size::Pixels(side(&a[0])?, side(&a[1])?)),
        Value::Integer(_) => Ok(Size::Width(side(v)?)),
        _ => bail!("'size' must be [width, height] in pixels, or a width alone"),
    }
}

/// How the one-image form is written.
pub const USAGE_ONE: &str = "usage: RNAtwine --render-one <design.dat | run.rtrun | library \
     design> <out.png> [--library DIR] [--setup NAME] [--relax] [--view V] [--geometry G] \
     [--colour C] [--theme T] [--size WxH | --size W] [--background B | --transparent] \
     [--supersample N] [--camera k=v,...] [--lamp k=v,...] [--show k=v,...] [--reference FILE] \
     [--overlay true|false] [--timeout S] [--cpu]";

/// `s` as a TOML string.
fn quoted(s: &str) -> String {
    Value::String(s.to_string()).to_string()
}

/// A value from the command line as TOML: as written when it is a TOML value (a number, a
/// boolean, a list), else as a string.
fn literal(v: &str) -> String {
    match format!("x = {v}").parse::<Table>() {
        Ok(_) => v.to_string(),
        Err(_) => quoted(v),
    }
}

/// `k=v,k=v` as a TOML inline table; a comma inside brackets stays with its list.
fn inline_table(list: &str, flag: &str) -> Result<String> {
    let (mut parts, mut depth, mut start) = (Vec::new(), 0i32, 0);
    for (i, c) in list.char_indices() {
        match c {
            '[' => depth += 1,
            ']' => depth -= 1,
            ',' if depth == 0 => {
                parts.push(&list[start..i]);
                start = i + 1;
            }
            _ => {}
        }
    }
    parts.push(&list[start..]);
    let mut out = Vec::new();
    for p in parts.into_iter().map(str::trim).filter(|p| !p.is_empty()) {
        let (k, v) =
            p.split_once('=').with_context(|| format!("{flag} {list}: '{p}' is not k=v"))?;
        out.push(format!("{} = {}", k.trim(), literal(v.trim())));
    }
    Ok(format!("{{ {} }}", out.join(", ")))
}

/// The one image `RNAtwine --render-one <input> <out.png> [options]` asks for (`args` from the
/// input on), as a script of one image read as if it stood in `cwd`, and the folder the image
/// is written to. The input is a run file by its `.rtrun`, a design file by its `.dat` or a
/// `/`, else a design of the library.
///
/// # Errors
/// On a missing input or output, an output that is not a `.png`, an unknown option, or an
/// image the script reader refuses.
pub fn one(args: &[String], cwd: &Path) -> Result<(Script, PathBuf)> {
    let (Some(input), Some(out)) = (args.first(), args.get(1)) else { bail!("{USAGE_ONE}") };
    let out = cwd.join(out);
    ensure!(
        out.extension().is_some_and(|e| e == "png"),
        "{}: the image is written as a .png",
        out.display()
    );
    let name = out.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let dir = out.parent().map_or_else(|| cwd.to_path_buf(), Path::to_path_buf);
    // The flags become a script's lines and are read by the script's reader, so the two
    // forms cannot accept different values.
    let mut lines = vec![format!("name = {}", quoted(&name))];
    let source = if input.ends_with(".rtrun") { "run" } else { "design" };
    lines.push(format!("{source} = {}", quoted(input)));
    let mut library = None;
    let mut k = 2;
    while k < args.len() {
        let flag = args[k].as_str();
        let next = args.get(k + 1);
        let value = || next.with_context(|| format!("{flag} needs a value"));
        // The line the option adds, and the arguments it takes up.
        let (line, used) = match flag {
            "--cpu" => (None, 1),
            "--relax" => (Some("relax = true".to_string()), 1),
            "--transparent" => (Some("background = \"transparent\"".to_string()), 1),
            "--library" => {
                library = Some(value()?.clone());
                (None, 2)
            }
            "--size" => {
                let v = value()?;
                let line = match v.split_once('x') {
                    Some((w, h)) => format!("size = [{}, {}]", literal(w), literal(h)),
                    None => format!("size = {}", literal(v)),
                };
                (Some(line), 2)
            }
            "--camera" | "--lamp" | "--show" => {
                (Some(format!("{} = {}", &flag[2..], inline_table(value()?, flag)?)), 2)
            }
            _ => {
                let key = match flag {
                    "--setup" | "--view" | "--geometry" | "--theme" | "--background" => &flag[2..],
                    "--reference" => "reference",
                    "--colour" | "--color" => "colour",
                    "--supersample" => "supersample",
                    "--overlay" => "overlay",
                    "--timeout" => "timeout_s",
                    _ => bail!("unknown option {flag}\n{USAGE_ONE}"),
                };
                let v = value()?;
                let bare = ["supersample", "overlay", "timeout_s"].contains(&key);
                (Some(format!("{key} = {}", if bare { literal(v) } else { quoted(v) })), 2)
            }
        };
        lines.extend(line);
        k += used;
    }
    let mut text = String::new();
    if let Some(l) = library {
        text.push_str(&format!("library = {}\n", quoted(&l)));
    }
    text.push_str("[[image]]\n");
    for l in lines {
        text.push_str(&l);
        text.push('\n');
    }
    let script = Script::parse(&text, &cwd.join("render-one.toml"))?;
    Ok((script, dir))
}

#[cfg(test)]
#[path = "../../tests/app_render_mode_script.rs"]
mod tests;
