//! The Adjust tab: add or remove base pairs and linker nucleotides at the nucleotide selected
//! in the view, through the user's own pyFuRNAce, as many times as wanted. After each edit
//! the shape on screen is carried across it and a relax starts from there, so the view shows
//! the effect as it relaxes. See [`rnatwine_run::adjust`].
//!
//! Edits go to a working copy in the app's cache folder ([`adj::work_dir`],
//! [`crate::prefs::cache_dir`]); the design itself is never written. Save writes the edited
//! design as a new design folder.
//!
//! With copies or a lattice set up in Assemble, the view shows the assembly: an edit is made
//! to the tile, so every copy changes with it, each copy's shape is carried across it on its
//! own, and the relax keeps the junction state the last relax chose.
//!
//! Long-form notes: docs/app.md

use std::path::PathBuf;
use std::sync::mpsc::{self, Receiver, Sender, TryRecvError};

use rnatwine_core::geom::Positions;
use rnatwine_core::model::assembly::AssemblySpec;
use rnatwine_core::model::junction_state::JunctionPivot;
use rnatwine_run::adjust::{self as adj, Cell, Edited, Found};

use super::*;

/// Bases offered for what an edit adds; `None` copies the clicked pair or base.
const PAIR_CHOICES: [(&str, Option<&str>); 5] = [
    ("copy", None),
    ("G·C", Some("GC")),
    ("C·G", Some("CG")),
    ("A·U", Some("AU")),
    ("U·A", Some("UA")),
];
const NT_CHOICES: [(&str, Option<&str>); 5] =
    [("copy", None), ("A", Some("A")), ("U", Some("U")), ("G", Some("G")), ("C", Some("C"))];

type Reference = Option<(PathBuf, PathBuf)>;
/// The assembly the view shows (`None`: the tile alone).
type Assembly = Option<AssemblySpec>;

/// What the search for pyFuRNAce found, and each Python tried with why it would not do.
type SearchResult = (Option<Found>, Vec<(PathBuf, String)>);

/// Nucleotides in requests are the tile's: what a view index `i` is, `i % tile_nt`.
enum Req {
    Describe(usize),
    Edit {
        nt: usize,
        delta: i64,
        bases: Option<String>,
        /// Unpaired nucleotides after a paired one (a bulge), not pairs.
        unpaired: bool,
        flags: Flags,
        reference: Reference,
        assembly: Assembly,
    },
    Undo {
        flags: Flags,
        reference: Reference,
        assembly: Assembly,
    },
    /// The loop or motif at `nt` one pair along its helix ([`adj::Editor::slide`]).
    Slide {
        nt: usize,
        grow_first: bool,
        flags: Flags,
        reference: Reference,
        assembly: Assembly,
    },
    Save {
        dir: PathBuf,
        name: String,
    },
}

/// The working copy as drawn: its scene (the assembly, when one is set up), every
/// nucleotide's coordinates in the solver's frame, and one copy's, which a new nucleotide is
/// placed from.
struct Drawn {
    loaded: Loaded,
    pos: Positions,
    tile: Positions,
    copies: usize,
    spec: Assembly,
}

struct Started {
    files: DesignFiles,
    /// Who makes the edits ([`adj::Editor::line`]).
    engine: String,
    drawn: Drawn,
}

enum Rep {
    Started(Result<Box<Started>, String>),
    Described(usize, Result<Box<Cell>, String>),
    Edited(Result<Box<(Edited, Drawn)>, String>),
    Undone(Result<Box<(usize, usize, Drawn)>, String>),
    /// The folder, its nucleotides, and a note on its `.json` (native saves).
    Saved(Result<(PathBuf, usize, Option<String>), String>),
}

/// The worker thread: it owns the editor (RNAtwine's own, or the pyFuRNAce process), and
/// rebuilds the working copy's drawing after each change so the UI thread never waits on
/// either. Dropping this ends both.
struct Session {
    tx: Sender<Req>,
    rx: Receiver<Rep>,
}

fn msg(e: &anyhow::Error) -> String {
    format!("{e:#}")
}

fn draw(
    files: &DesignFiles,
    flags: &Flags,
    reference: &Reference,
    assembly: &Assembly,
) -> Result<Drawn, String> {
    let (loaded, tile) =
        loader::load_built_with_positions(files, flags, reference.as_ref()).map_err(|e| msg(&e))?;
    let Some(spec) = assembly.as_ref().filter(|a| a.copies > 1) else {
        return Ok(Drawn { loaded, pos: tile.clone(), tile, copies: 1, spec: None });
    };
    // Drawn in the drawn junction state: the state a relax keeps changes its geometry only.
    let mut drawn = spec.clone();
    drawn.pivots.clear();
    let (loaded, pos) = loader::assembled_scene_at(files, flags, reference.as_ref(), &drawn, None)
        .map_err(|e| msg(&e))?;
    let copies = pos.len() / tile.len().max(1);
    if copies * tile.len() != pos.len() {
        return Err(format!(
            "the assembly has {} nucleotides, not a whole number of {}-nt copies",
            pos.len(),
            tile.len()
        ));
    }
    Ok(Drawn { loaded, pos, tile, copies, spec: Some(spec.clone()) })
}

impl Session {
    /// `python`: pyFuRNAce's Python, required for [`adj::Engine::Pyfurnace`]; with the native
    /// engine it only writes a saved pyFuRNAce design's `.json`.
    fn start(
        engine: adj::Engine,
        python: Option<PathBuf>,
        origin: DesignFiles,
        flags: Flags,
        reference: Reference,
        assembly: Assembly,
    ) -> Self {
        let (tx, requests) = mpsc::channel::<Req>();
        let (reply, rx) = mpsc::channel::<Rep>();
        std::thread::spawn(move || {
            let opened = (|| -> anyhow::Result<(adj::Editor, DesignFiles)> {
                let dir = adj::work_dir(&crate::prefs::cache_dir(), &origin);
                std::fs::create_dir_all(&dir)?;
                let (w, _) = match (engine, &python) {
                    (adj::Engine::Native, _) => {
                        adj::Editor::open_native(&origin, &dir, &origin.name)?
                    }
                    (adj::Engine::Pyfurnace, Some(py)) => {
                        adj::Editor::open_pyfurnace(py, &origin, &dir, &origin.name)?
                    }
                    (adj::Engine::Pyfurnace, None) => anyhow::bail!("pyFuRNAce was not found"),
                };
                let files = adj::working_files(&origin, &dir)?;
                Ok((w, files))
            })();
            let (mut w, files) = match opened {
                Ok(x) => x,
                Err(e) => {
                    let _ = reply.send(Rep::Started(Err(msg(&e))));
                    return;
                }
            };
            let started = draw(&files, &flags, &reference, &assembly)
                .map(|drawn| Box::new(Started { files: files.clone(), engine: w.line(), drawn }));
            let ok = started.is_ok();
            if reply.send(Rep::Started(started)).is_err() || !ok {
                return;
            }
            // Ends when the session is dropped, and the worker process with it.
            for req in requests {
                let rep = match req {
                    Req::Describe(nt) => {
                        Rep::Described(nt, w.describe(nt).map(Box::new).map_err(|e| msg(&e)))
                    }
                    Req::Edit { nt, delta, bases, unpaired, flags, reference, assembly } => {
                        Rep::Edited(
                            w.edit_as(nt, delta, bases.as_deref(), unpaired)
                                .map_err(|e| msg(&e))
                                .and_then(|e| {
                                    draw(&files, &flags, &reference, &assembly)
                                        .map(|d| Box::new((e, d)))
                                }),
                        )
                    }
                    Req::Slide { nt, grow_first, flags, reference, assembly } => {
                        Rep::Edited(w.slide(nt, grow_first).map_err(|e| msg(&e)).and_then(|e| {
                            draw(&files, &flags, &reference, &assembly).map(|d| Box::new((e, d)))
                        }))
                    }
                    Req::Undo { flags, reference, assembly } => {
                        Rep::Undone(w.undo().map_err(|e| msg(&e)).and_then(|(n, depth)| {
                            draw(&files, &flags, &reference, &assembly)
                                .map(|d| Box::new((n, depth, d)))
                        }))
                    }
                    Req::Save { dir, name } => Rep::Saved(
                        w.save(&dir, &name, python.as_deref())
                            .and_then(|(n, note)| {
                                adj::copy_roles(&files, &dir, &name)?;
                                Ok((dir.clone(), n, note))
                            })
                            .map_err(|e| msg(&e)),
                    ),
                };
                if reply.send(rep).is_err() {
                    break;
                }
            }
        });
        Self { tx, rx }
    }
}

/// The Adjust tab's state.
pub(super) struct AdjustUi {
    /// The search for a Python with pyFuRNAce while it runs, and its result.
    search: Option<Receiver<SearchResult>>,
    found: Option<Result<Found, String>>,
    /// The Python path typed in the tab.
    python_field: String,
    /// Who makes the edits of the next session.
    engine: adj::Engine,
    session: Option<Session>,
    /// The design being adjusted, and its working copy once the session has opened it.
    origin: Option<DesignFiles>,
    work: Option<DesignFiles>,
    /// The working copy's shape (solver frame) when no relax result or live iterate holds it.
    shape: Option<Positions>,
    /// What the selected nucleotide is, and which nucleotide that answer is for.
    pub(super) cell: Option<Cell>,
    described: Option<usize>,
    describing: bool,
    /// An edit is with the worker. Clicks meanwhile wait in `queued` (merged when they repeat
    /// the same change) and are renumbered by the edit's map when it lands.
    in_flight: bool,
    queued: Vec<adj::Queued>,
    /// What an added pair or base is (`None`: a copy of the clicked one).
    bases: Option<String>,
    /// Relax after each edit, from the carried shape.
    relax_after: bool,
    /// That relax without the start-up stages (`quick_start`).
    quick: bool,
    /// Keep the selected pair in the middle of the view.
    centre: bool,
    /// The nucleotide the view is following and its partner; `None` after an edit, so the
    /// partner is looked up again in the new numbering.
    centred_on: Option<(u32, Option<usize>)>,
    /// A pan moved the view off the pair: stay put until the next click or edit.
    pub(super) centre_paused: bool,
    /// Edits in force (after undos).
    pub(super) edits: usize,
    /// Before each edit: the shape then (empty when there was none), the edit's map (the
    /// tile's), and the junction state then.
    undo: Vec<(Positions, Vec<i64>, Option<Vec<JunctionPivot>>)>,
    /// Copies on screen (1: the tile alone) and one copy's length: view nucleotide `i` is
    /// the tile's `i % tile_nt`, in copy `i / tile_nt`.
    pub(super) copies: usize,
    tile_nt: usize,
    /// The assembly on screen, as the last drawing was made.
    spec: Assembly,
    /// The junction state relaxes keep, in the working copy's numbering: `None` until a relax
    /// of this assembly has chosen one (the next relax searches the states, as Relax does).
    pivots: Option<Vec<JunctionPivot>>,
    last: Option<String>,
    pub(super) error: Option<String>,
    save_name: String,
    saved: Option<String>,
    /// The folder the last save wrote, so the name box does not call it taken.
    saved_dir: Option<std::path::PathBuf>,
    /// The running relax is one this tab started: its result keeps the view and the tab.
    pub(super) relaxing: bool,
    /// A relax held because loops have no role, and the shape it starts from once each has one.
    held: Option<(Vec<Roleless>, Positions)>,
}

/// A loop with no role, for the tab to ask about: its key, pairs and halves' drawn distance, nm.
type Roleless = (String, usize, f64);

impl Default for AdjustUi {
    fn default() -> Self {
        Self {
            search: None,
            found: None,
            python_field: String::new(),
            engine: adj::Engine::Native,
            session: None,
            origin: None,
            work: None,
            shape: None,
            cell: None,
            described: None,
            describing: false,
            in_flight: false,
            queued: Vec::new(),
            bases: None,
            relax_after: true,
            quick: true,
            centre: true,
            centred_on: None,
            centre_paused: false,
            edits: 0,
            undo: Vec::new(),
            copies: 1,
            tile_nt: 0,
            spec: None,
            pivots: None,
            last: None,
            error: None,
            save_name: String::new(),
            saved: None,
            saved_dir: None,
            relaxing: false,
            held: None,
        }
    }
}

impl AdjustUi {
    /// Whether the worker or the search has something outstanding (the UI keeps repainting).
    pub(super) fn busy(&self) -> bool {
        self.search.is_some()
            || self.in_flight
            || self.describing
            || (self.session.is_some() && self.work.is_none())
    }

    /// End the session, keeping what was found about pyFuRNAce and the tab's choices.
    pub(super) fn end(&mut self) {
        let fresh = Self {
            found: self.found.take(),
            python_field: std::mem::take(&mut self.python_field),
            engine: self.engine,
            relax_after: self.relax_after,
            quick: self.quick,
            centre: self.centre,
            bases: self.bases.take(),
            ..Self::default()
        };
        *self = fresh;
    }
}

impl RnatwineApp {
    /// Once per frame: the pyFuRNAce search, the worker's replies, and the description of
    /// the selected nucleotide.
    pub(super) fn poll_adjust(&mut self) {
        if let Some(rx) = &self.adjust.search {
            match rx.try_recv() {
                Ok((found, tried)) => {
                    self.adjust.found = Some(found.ok_or_else(|| {
                        let t: Vec<String> = tried
                            .iter()
                            .map(|(p, why)| format!("{}: {why}", p.display()))
                            .collect();
                        if t.is_empty() {
                            "no Python found to try".to_string()
                        } else {
                            format!("none of these has pyFuRNAce:\n{}", t.join("\n"))
                        }
                    }));
                    self.adjust.search = None;
                }
                Err(TryRecvError::Disconnected) => self.adjust.search = None,
                Err(TryRecvError::Empty) => {}
            }
        }
        if self.adjust.session.is_none() {
            return;
        }
        // Another design opened: the session was for the one before.
        let open = self.files.as_ref().map(|f| f.dat.clone());
        let ours = self.adjust.work.as_ref().or(self.adjust.origin.as_ref()).map(|f| f.dat.clone());
        if open != ours {
            self.adjust.end();
            return;
        }
        loop {
            let Some(s) = &self.adjust.session else { return };
            let rep = match s.rx.try_recv() {
                Ok(r) => r,
                Err(TryRecvError::Empty) => break,
                Err(TryRecvError::Disconnected) => {
                    self.adjust.end();
                    self.adjust.error = Some("the pyFuRNAce worker stopped".into());
                    return;
                }
            };
            match rep {
                Rep::Started(r) => self.adjust_started(r),
                Rep::Described(nt, r) => {
                    self.adjust.describing = false;
                    self.adjust.described = Some(nt);
                    match r {
                        Ok(c) => self.adjust.cell = Some(*c),
                        Err(e) => {
                            self.adjust.cell = None;
                            self.adjust.error = Some(e);
                        }
                    }
                }
                Rep::Edited(r) => self.adjust_edited(r),
                Rep::Undone(r) => self.adjust_undone(r),
                Rep::Saved(r) => match r {
                    Ok((dir, n, note)) => {
                        let mut m = format!(
                            "saved {n} nt to {}, with the edits that made it",
                            dir.display()
                        );
                        if let Some(note) = note {
                            m.push_str("; ");
                            m.push_str(&note);
                        }
                        self.adjust.saved = Some(m);
                        // The folder just written now exists: offer the next free name, so
                        // the field does not read as taken by someone else.
                        if let Some(o) = &self.adjust.origin {
                            self.adjust.save_name = adj::next_save_name(o);
                        }
                        self.adjust.saved_dir = Some(dir);
                    }
                    Err(e) => self.adjust.error = Some(format!("save: {e}")),
                },
            }
        }
        if self.adjust.work.is_none() || self.adjust.describing || self.adjust.in_flight {
            return;
        }
        let n = self.loaded.as_ref().map_or(0, |l| l.scene.n_nt);
        let want =
            self.selection.map(|s| s as usize).filter(|&s| s < n).map(|s| self.adjust_tile_nt(s));
        if want == self.adjust.described {
            return;
        }
        match want {
            Some(nt) => {
                if let Some(s) = &self.adjust.session {
                    if s.tx.send(Req::Describe(nt)).is_ok() {
                        self.adjust.describing = true;
                    }
                }
            }
            None => {
                self.adjust.cell = None;
                self.adjust.described = None;
            }
        }
    }

    fn adjust_started(&mut self, r: Result<Box<Started>, String>) {
        let s = match r {
            Ok(s) => *s,
            Err(e) => {
                self.adjust.end();
                self.adjust.error = Some(e);
                return;
            }
        };
        let n = s.drawn.pos.len();
        let assembled = s.drawn.copies > 1;
        self.adjust.copies = s.drawn.copies;
        self.adjust.tile_nt = s.drawn.tile.len();
        self.adjust.spec = s.drawn.spec.clone();
        // The shape on screen is the design's: a relax of it (of this assembly, if one is set
        // up), or its drawing. A relaxed assembly's junction state is kept by the edits' relaxes.
        let relaxed = self
            .solved
            .as_ref()
            .filter(|x| x.pos.len() == n && x.case.assembly.is_some() == assembled);
        self.adjust.shape = Some(relaxed.map_or_else(|| s.drawn.pos.clone(), |x| x.pos.clone()));
        self.adjust.pivots = relaxed.filter(|_| assembled).map(|x| x.pivots.clone());
        if self.loaded.as_ref().is_none_or(|l| l.scene.n_nt != n) {
            // What was on screen was not this (the tile, with an assembly now set up).
            self.camera = Camera::framing(&s.drawn.loaded.scene.bounds, 42_f32.to_radians());
            self.loaded = Some(s.drawn.loaded);
            self.selection = None;
            self.solved = None;
            self.atoms.clear();
            self.representation = Representation::Coarse;
            self.showing_start = false;
            self.draw_state.mark_dirty();
        }
        let origin = self.adjust.origin.clone().unwrap_or_else(|| s.files.clone());
        self.status = format!(
            "{}: editing lengths, {}; edits go to {}",
            s.files.name,
            s.engine,
            adj::work_dir(&crate::prefs::cache_dir(), &origin).display()
        );
        self.adjust.save_name = adj::next_save_name(&origin);
        self.files = Some(s.files.clone());
        self.adjust.work = Some(s.files);
    }

    /// Where the design on screen is now, in the solver's frame: the running relax's latest
    /// iterate, a finished relax, or the shape carried across the last edit.
    fn adjust_current(&self, n: usize) -> Option<Positions> {
        if let Some(x) = self.job.as_ref().and_then(SolveHandle::preview) {
            if x.len() == 3 * n {
                if let Ok(p) = Positions::from_flat(x) {
                    return Some(p);
                }
            }
        }
        let assembled = self.adjust.copies > 1;
        if let Some(s) = self
            .solved
            .as_ref()
            .filter(|s| s.pos.len() == n && s.case.assembly.is_some() == assembled)
        {
            return Some(s.pos.clone());
        }
        self.adjust.shape.clone().filter(|p| p.len() == n)
    }

    /// Stop a running relax without a result, so an edit can replace it.
    fn adjust_stop_relax(&mut self) {
        if let Some(job) = self.job.take() {
            job.cancel();
            let n = job.last.as_ref().map_or(0, |p| p.n_iter);
            self.end_live("replaced by an edit", n);
        }
        self.adjust.relaxing = false;
    }

    /// Put a rebuilt drawing on screen at `shape`, the camera following so nothing jumps:
    /// `pairs` match nucleotides on screen now to the new drawing's.
    fn adjust_show(&mut self, mut loaded: Loaded, shape: &Positions, pairs: Vec<(usize, usize)>) {
        loaded.scene.show_iterate(shape.as_slice());
        if let Some(old) = &self.loaded {
            if let Some((r, t)) = adj::scene_motion(&old.scene.pos, &loaded.scene.pos, pairs) {
                self.camera.follow(r, t);
            }
        }
        self.loaded = Some(loaded);
        self.solved = None;
        self.atoms.clear();
        self.representation = Representation::Coarse;
        self.showing_start = false;
        self.highlight_kl = None;
        // A run of another length can be neither drawn on this design nor compared with it.
        self.history.clear();
        self.showing = None;
        self.compare_with = None;
        self.solve_serial += 1;
        self.adjust.shape = Some(shape.clone());
        self.adjust.cell = None;
        self.adjust.described = None;
        self.adjust.centred_on = None;
        self.shown = Some(Shown::Edited { edits: self.adjust.edits });
        self.draw_state.mark_dirty();
        if self.adjust.relax_after {
            self.adjust_relax(shape.clone());
        }
    }

    /// Once per frame while adjusting: glide the view onto the selected nucleotide and its
    /// partner, following it as a relax moves it. A click or an edit starts the following
    /// again after a pan paused it.
    pub(super) fn adjust_track_view(&mut self, ctx: &egui::Context) {
        if self.adjust.work.is_none() || !self.adjust.centre {
            return;
        }
        let (Some(sel), Some(l)) = (self.selection, &self.loaded) else {
            self.adjust.centred_on = None;
            return;
        };
        let partner = match self.adjust.centred_on {
            Some((nt, p)) if nt == sel => p,
            _ => {
                let p = rnatwine_run::scene::pair_partner(&l.scene.bonds, sel as usize);
                self.adjust.centred_on = Some((sel, p));
                self.adjust.centre_paused = false;
                p
            }
        };
        if self.adjust.centre_paused {
            return;
        }
        let Some(to) = rnatwine_run::scene::pair_centre(&l.scene.pos, sel as usize, partner) else {
            return;
        };
        let dt = ctx.input(|i| i.stable_dt).min(0.1);
        if self.camera.glide_to(to, dt) {
            ctx.request_repaint();
        }
    }

    /// Give loop `key` `role` in the working copy's roles file (saved with the design), then
    /// run the held relax once no loop is left without a role.
    pub(super) fn adjust_give_role(
        &mut self,
        key: &str,
        role: rnatwine_core::model::loop_roles::Role,
    ) {
        let Some(f) = self.files.clone() else { return };
        let pinned = rnatwine_run::session::loop_roles(&f)
            .and_then(|loops| adj::pin_roles(&f, &loops, Some((key, role))));
        if let Err(e) = pinned {
            self.adjust.error = Some(format!("{e:#}"));
            return;
        }
        // The Build step's loop table reads the file again.
        self.loops_sig = None;
        if let Some((_, start)) = self.adjust.held.take() {
            self.adjust_relax(start);
        }
    }

    fn adjust_relax(&mut self, start: Positions) {
        let Some(f) = self.files.clone() else { return };
        if let Err(e) = knobs::validate(&self.flags) {
            self.adjust.error =
                Some(format!("Not relaxed: the loaded settings are not valid ({e})"));
            return;
        }
        // A loop with no role stops a solve: ask in the tab ([`Self::adjust_give_role`]) and
        // relax from this shape once every loop has one.
        if let Ok(loops) = rnatwine_run::session::loop_roles_for(&f, self.adjust.spec.as_ref()) {
            let need: Vec<(String, usize, f64)> =
                rnatwine_core::model::loop_roles::undecided(&loops)
                    .iter()
                    .map(|l| (l.key.clone(), l.bp, l.drawn_nm))
                    .collect();
            if !need.is_empty() {
                self.adjust.held = Some((need, start));
                return;
            }
        }
        self.adjust.held = None;
        self.load_error = None;
        let name = f.name.clone();
        // A quick relax skips the start-up stages; a junction-state search runs them anyway.
        let mut flags = self.flags.clone();
        flags.quick_start = self.adjust.quick;
        let (job, how) = match self.adjust.spec.clone() {
            None => {
                (SolveHandle::spawn_from(f, flags, self.reference.clone(), start), String::new())
            }
            Some(mut spec) => {
                let how = match &self.adjust.pivots {
                    // The state the last relax kept: relaxed alone, not searched again.
                    Some(p) => {
                        spec.pivots = p.clone();
                        flags.assembly_junction_states = rnatwine_core::config::JunctionStates::Off;
                        "the kept junction state"
                    }
                    None => "the junction states searched as Relax does",
                };
                let copies = spec.copies;
                (
                    SolveHandle::spawn_assembled_from(
                        f,
                        flags,
                        self.reference.clone(),
                        Some(spec),
                        start,
                    ),
                    format!(" x{copies}, {how}"),
                )
            }
        };
        self.status = format!(
            "relaxing {name}{how} from the edited shape ({})...",
            knobs::arm_label(&self.flags)
        );
        self.job = Some(job);
        self.adjust.relaxing = true;
    }

    fn adjust_edited(&mut self, r: Result<Box<(Edited, Drawn)>, String>) {
        self.adjust.in_flight = false;
        let (e, drawn) = match r {
            Ok(b) => *b,
            Err(err) => {
                self.adjust.error = Some(err);
                self.adjust.queued.clear();
                return;
            }
        };
        self.adjust.error = None;
        let (n_old, n_new, copies) = (e.map.len(), drawn.tile.len(), drawn.copies);
        let same_copies = copies == self.adjust.copies;
        let current = self.adjust_current(n_old * self.adjust.copies);
        self.adjust_stop_relax();
        let carried = current.as_ref().map(|c| adj::carry_copies(c, &e.map, &drawn.tile, copies));
        let start = match carried {
            Some(Ok(s)) => s,
            Some(Err(err)) => {
                self.adjust.error = Some(format!(
                    "the shape could not be kept across the edit ({err}): starting from \
                         the drawing"
                ));
                drawn.pos.clone()
            }
            None => drawn.pos.clone(),
        };
        let before = self.adjust.pivots.take();
        self.adjust.pivots = match &before {
            Some(p) if same_copies => {
                let r = adj::renumber_pivots(p, &e.map);
                if r.is_none() {
                    self.adjust.error =
                        Some("the edit changed the junction: its states are searched again".into());
                }
                r
            }
            _ => None,
        };
        self.adjust.undo.push((
            current.unwrap_or_else(|| Positions::from_rows(&[])),
            e.map.clone(),
            before,
        ));
        self.adjust.edits = e.undo_depth;
        self.adjust.last = Some(e.line());
        // The nucleotides on screen now, matched to the new drawing's, copy by copy.
        let lifted = if same_copies { adj::lift_map(&e.map, n_new, copies) } else { Vec::new() };
        let pairs: Vec<(usize, usize)> = lifted
            .iter()
            .enumerate()
            .filter_map(|(i, &j)| usize::try_from(j).ok().map(|j| (i, j)))
            .collect();
        // The edit's nucleotide, in the copy that was clicked.
        let copy = self.selection.map_or(0, |s| s as usize / n_old.max(1)).min(copies - 1);
        self.adjust.copies = copies;
        self.adjust.tile_nt = n_new;
        self.adjust.spec = drawn.spec.clone();
        self.adjust_show(drawn.loaded, &start, pairs);
        self.selection = e.nt_after.map(|n| (copy * n_new + n) as u32);
        // Clicks made meanwhile were in the old numbering.
        let (waiting, dropped) =
            adj::renumber_queue(std::mem::take(&mut self.adjust.queued), &e.map);
        if !dropped.is_empty() {
            self.adjust.error = Some(format!(
                "waiting edit(s) at nucleotide(s) {dropped:?} dropped: the edit removed them"
            ));
        }
        for (nt, delta, bases, unpaired) in waiting {
            self.adjust_send(nt, delta, bases, unpaired);
        }
    }

    fn adjust_undone(&mut self, r: Result<Box<(usize, usize, Drawn)>, String>) {
        self.adjust.in_flight = false;
        let (n, depth, drawn) = match r {
            Ok(b) => *b,
            Err(err) => {
                self.adjust.error = Some(err);
                return;
            }
        };
        self.adjust_stop_relax();
        self.adjust.edits = depth;
        let copies = drawn.copies;
        let (shape, pairs, back, pivots) = match self.adjust.undo.pop() {
            Some((shape, map, pivots))
                if shape.len() == n * copies && copies == self.adjust.copies =>
            {
                // On screen now is the edited design; `map` takes the restored one's indices to
                // it, one copy's, so lifted to every copy.
                let lifted = adj::lift_map(&map, self.adjust.tile_nt, copies);
                let pairs: Vec<(usize, usize)> = lifted
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &j)| usize::try_from(j).ok().map(|j| (j, i)))
                    .collect();
                let back =
                    self.selection.and_then(|s| lifted.iter().position(|&j| j == i64::from(s)));
                (shape, pairs, back, pivots)
            }
            _ => (drawn.pos.clone(), Vec::new(), None, None),
        };
        self.adjust.last = Some(format!("undone; {depth} edit(s) in force"));
        self.adjust.pivots = pivots;
        self.adjust.copies = copies;
        self.adjust.tile_nt = n;
        self.adjust.spec = drawn.spec.clone();
        self.adjust_show(drawn.loaded, &shape, pairs);
        self.selection = back.map(|i| i as u32);
    }

    /// Send an edit, or queue it behind the one with the worker.
    fn adjust_send(&mut self, nt: usize, delta: i64, bases: Option<String>, unpaired: bool) {
        if self.adjust.in_flight {
            adj::queue_click(&mut self.adjust.queued, nt, delta, bases, unpaired);
            return;
        }
        if delta == 0 {
            return;
        }
        let assembly = match self.adjust_assembly() {
            Ok(a) => a,
            Err(e) => {
                self.adjust.error = Some(format!("not editing: {e}"));
                self.adjust.queued.clear();
                return;
            }
        };
        let Some(s) = &self.adjust.session else { return };
        let req = Req::Edit {
            nt,
            delta,
            bases,
            unpaired,
            flags: self.flags.clone(),
            reference: self.reference.clone(),
            assembly,
        };
        if s.tx.send(req).is_ok() {
            self.adjust.in_flight = true;
            self.adjust.saved = None;
            self.adjust.saved_dir = None;
        }
    }

    /// Slide the loop or motif at the selected nucleotide one pair along its helix.
    pub(super) fn adjust_slide(&mut self, grow_first: bool) {
        let Some(nt) = self.selection.map(|s| self.adjust_tile_nt(s as usize)) else { return };
        if self.adjust.in_flight {
            return;
        }
        let assembly = match self.adjust_assembly() {
            Ok(a) => a,
            Err(e) => {
                self.adjust.error = Some(format!("not editing: {e}"));
                return;
            }
        };
        let Some(s) = &self.adjust.session else { return };
        let req = Req::Slide {
            nt,
            grow_first,
            flags: self.flags.clone(),
            reference: self.reference.clone(),
            assembly,
        };
        if s.tx.send(req).is_ok() {
            self.adjust.in_flight = true;
            self.adjust.saved = None;
            self.adjust.saved_dir = None;
        }
    }

    /// A +1 or -1 on the selected nucleotide, if it can change there.
    /// The tile's nucleotide a view index is.
    fn adjust_tile_nt(&self, i: usize) -> usize {
        i % self.adjust.tile_nt.max(1)
    }

    /// The assembly the Assemble tab is set up for (`None`: the tile alone), or why Adjust
    /// cannot follow it.
    fn adjust_assembly(&self) -> Result<Assembly, String> {
        use crate::assemble::AssembleMode;
        match self.assemble_mode {
            AssembleMode::Copies if !self.assembly.errors.is_empty() => Err(format!(
                "the assembly setup is contradictory: {}",
                self.assembly.errors.join("; ")
            )),
            AssembleMode::Copies => Ok(self.assembly.spec.clone().filter(|a| a.copies > 1)),
            AssembleMode::Lattice => self
                .lattice_ui
                .to_lattice()
                .and_then(|l| AssemblySpec::from_lattice(l).map_err(|e| e.to_string()))
                .map(Some),
            AssembleMode::Dendrimer | AssembleMode::Blocks => {
                Err("Length edits work on copies, tubes and sheets.".into())
            }
        }
    }

    /// Called with every relax adopted while adjusting: an assembly's result names the
    /// junction state the next edits' relaxes keep.
    pub(super) fn adjust_note_solved(&mut self, s: &rnatwine_run::session::Solved) {
        if self.adjust.work.is_some()
            && self.adjust.copies > 1
            && s.case.assembly.is_some()
            && s.pos.len() == self.adjust.copies * self.adjust.tile_nt
        {
            self.adjust.pivots = Some(s.pivots.clone());
        }
    }

    pub(super) fn adjust_click(&mut self, delta: i64, unpaired: bool) {
        let Some(nt) = self.selection.map(|s| self.adjust_tile_nt(s as usize)) else { return };
        // While an edit is out the click goes by that edit's cell; otherwise by this one's.
        if !self.adjust.in_flight
            && !self.adjust.cell.as_ref().is_some_and(|c| c.nt == nt && c.editable())
        {
            return;
        }
        self.adjust_send(nt, delta, self.adjust.bases.clone(), unpaired);
    }

    fn adjust_start_search(&mut self) {
        let configured = self.prefs.pyfurnace_python.clone();
        let (tx, rx) = mpsc::channel();
        std::thread::spawn(move || {
            let _ = tx.send(adj::find_pyfurnace(configured.as_deref()));
        });
        self.adjust.search = Some(rx);
        self.adjust.found = None;
    }

    /// Why Adjust cannot start on what is open, if it cannot.
    fn adjust_blocked(&self) -> Option<String> {
        self.files.as_ref()?;
        if let Err(e) = self.adjust_assembly() {
            return Some(e);
        }
        if self.job.is_some() {
            return Some("wait for the running relax, or cancel it".into());
        }
        None
    }

    /// A slide: the two helices flanking the loop or motif, and a pair moved across it either
    /// way, each way disabled with its reason at the bound.
    fn slide_controls(&mut self, ui: &mut egui::Ui, s: &adj::Slide) {
        let [(_, a), (_, b)] = &s.flanks;
        let (one, two) = if s.kissing { ("here", "partner") } else { ("outer", "inner") };
        ui.label(if s.kissing {
            format!(
                "Kissing loop between this loop's stem ({a} bp) and its partner's ({b} bp); a \
                 slide moves one pair across it."
            )
        } else {
            format!(
                "Motif between helices of {a} bp (outer) and {b} bp (inner); a slide moves one \
                 pair across it."
            )
        });
        let idle = !self.adjust.in_flight;
        let mut grow = None;
        ui.horizontal_wrapped(|ui| {
            for (first, text, hover) in [
                (true, "Slide +1 bp", format!("+1 bp {one}, -1 bp {two}.")),
                (false, "Slide -1 bp", format!("-1 bp {one}, +1 bp {two}.")),
            ] {
                let why = s.blocked[usize::from(!first)].as_deref();
                let b = ui
                    .add_enabled(idle && why.is_none(), egui::Button::new(text))
                    .on_hover_text(format!(
                        "{hover} The closing pairs move with it; the pair moved keeps its bases."
                    ))
                    .on_disabled_hover_text(why.unwrap_or("an edit is running"));
                if b.clicked() {
                    grow = Some(first);
                }
            }
        });
        for why in s.blocked.iter().flatten() {
            ui.label(RichText::new(why.as_str()).small());
        }
        if let Some(g) = grow {
            self.adjust_slide(g);
        }
    }

    /// The Adjust tab.
    pub(super) fn adjust_panel(&mut self, ui: &mut egui::Ui) {
        ui.label(
            "Add or remove base pairs in a stem or dovetail, or nucleotides in a linker, \
                 at the selected nucleotide. Each edit is relaxed from the shape on screen.",
        );
        // The edits are RNAtwine's own. pyFuRNAce is looked for all the same: saving an edited
        // pyFuRNAce design writes its .json through it.
        if self.adjust.found.is_none() && self.adjust.search.is_none() {
            self.adjust_start_search();
        }
        ui.add_space(4.0);

        if self.adjust.session.is_none() {
            self.adjust_start_ui(ui);
            return;
        }
        if self.adjust.work.is_none() {
            ui.label("opening the working copy...");
            return;
        }
        self.adjust_edit_ui(ui);
        ui.separator();
        self.adjust_save_ui(ui);
    }

    /// A new editing session on `f`'s working copy.
    pub(super) fn adjust_begin(
        &mut self,
        engine: adj::Engine,
        python: Option<PathBuf>,
        f: DesignFiles,
    ) {
        self.adjust.end();
        self.adjust.origin = Some(f.clone());
        let assembly = self.adjust_assembly().ok().flatten();
        self.adjust.session = Some(Session::start(
            engine,
            python,
            f,
            self.flags.clone(),
            self.reference.clone(),
            assembly,
        ));
    }

    fn adjust_start_ui(&mut self, ui: &mut egui::Ui) {
        let python = match &self.adjust.found {
            Some(Ok(f)) => Some(f.python.clone()),
            _ => None,
        };
        // Ready once pyFuRNAce has been looked for: found or not, the edits are RNAtwine's.
        let engine = adj::Engine::Native;
        let ready = self.adjust.found.is_some();
        match (self.files.clone(), self.adjust_blocked()) {
            (None, _) => {
                ui.label("Open a design first.");
            }
            (Some(_), Some(why)) => {
                ui.colored_label(crate::theme::warn(ui), why);
            }
            (Some(f), None) => {
                let go =
                    ui.add_enabled(ready, egui::Button::new(format!("Start editing {}", f.name)));
                if go.clicked() && ready {
                    self.adjust_begin(engine, python, f);
                } else {
                    self.adjust_json_ui(ui);
                }
            }
        }
        if let Some(e) = &self.adjust.error {
            ui.colored_label(crate::theme::alert(ui), e.as_str());
        }
    }

    fn adjust_edit_ui(&mut self, ui: &mut egui::Ui) {
        if self.adjust.copies > 1 {
            ui.label(format!(
                "{} copies: an edit is made to the tile, so every copy changes with it",
                self.adjust.copies
            ));
        }
        if let Some((need, _)) = self.adjust.held.clone() {
            use rnatwine_core::model::loop_roles::Role;
            ui.colored_label(crate::theme::warn(ui), "Not relaxed: loops with no role.");
            let mut give = None;
            for (key, bp, nm) in &need {
                ui.horizontal_wrapped(|ui| {
                    ui.label(format!("loop {key}: {bp} bp, halves {nm:.1} nm apart"));
                    for role in [Role::Close, Role::Open, Role::Join] {
                        if ui.button(role.as_str()).clicked() {
                            give = Some((key.clone(), role));
                        }
                    }
                });
            }
            if let Some((key, role)) = give {
                self.adjust_give_role(&key, role);
            }
            ui.separator();
        }
        let tile = self.selection.map(|s| self.adjust_tile_nt(s as usize));
        let cell = self.adjust.cell.clone().filter(|c| Some(c.nt) == tile);
        let t = self.adjust.tile_nt.max(1);
        let name = |i: u32| {
            let i = i as usize;
            if self.adjust.copies > 1 {
                format!("nt {} of copy {}", i % t, i / t + 1)
            } else {
                format!("nt {i}")
            }
        };
        let mut slide = None;
        match (self.selection, &cell) {
            (None, _) => {
                ui.label("Click a nucleotide in the view.");
            }
            (Some(i), None) => {
                ui.label(format!("{}...", name(i)));
            }
            (Some(i), Some(c)) => {
                ui.label(
                    RichText::new(format!("{} ({}): {}", name(i), c.base, c.label())).strong(),
                );
                if let Some(h) = &c.helix {
                    let end = |e: &Option<[usize; 2]>| {
                        e.map_or_else(|| "the row's end".to_string(), |[r, c]| format!("({r},{c})"))
                    };
                    ui.label(format!(
                        "helix {} bp between {} and {}",
                        h.pairs,
                        end(&h.from),
                        end(&h.to)
                    ));
                }
                if let Some(s) = &c.slide {
                    slide = Some(s.clone());
                } else if !c.editable() {
                    ui.colored_label(crate::theme::warn(ui), format!("not editable: {}", c.why));
                }
                if let Some(why) = c.no_slide.as_deref() {
                    ui.label(RichText::new(format!("no slide: {why}")).small());
                }
            }
        }
        if let Some(s) = slide {
            self.slide_controls(ui, &s);
        }
        let editable = cell.as_ref().is_some_and(Cell::editable)
            || (self.adjust.in_flight && self.selection.is_some());
        let unit = cell.as_ref().map_or("", Cell::unit);
        let mut delta = 0;
        let mut bulge = false;
        ui.horizontal(|ui| {
            if ui
                .add_enabled(editable, egui::Button::new(format!("-1 {unit}")))
                .on_hover_text("key: -")
                .clicked()
            {
                delta = -1;
            }
            if ui
                .add_enabled(editable, egui::Button::new(format!("+1 {unit}")))
                .on_hover_text("key: + or =")
                .clicked()
            {
                delta = 1;
            }
            if unit == "bp"
                && ui
                    .add_enabled(editable, egui::Button::new("+1 nt"))
                    .on_hover_text(
                        "Add an unpaired nucleotide after this one: a bulge, for a new hinge. \
                         +1 nt on it lengthens the bulge; -1 nt on its last nucleotide removes \
                         it.",
                    )
                    .clicked()
            {
                delta = 1;
                bulge = true;
            }
            let choices = if unit == "nt" { &NT_CHOICES } else { &PAIR_CHOICES };
            let shown = choices
                .iter()
                .find(|(_, b)| b.map(str::to_string) == self.adjust.bases)
                .map_or("copy", |(l, _)| *l);
            egui::ComboBox::from_id_salt("adjust_bases")
                .selected_text(format!("adds {shown}"))
                .show_ui(ui, |ui| {
                    for (label, b) in choices {
                        ui.selectable_value(&mut self.adjust.bases, b.map(str::to_string), *label);
                    }
                });
        });
        if editable && !ui.ctx().egui_wants_keyboard_input() {
            ui.input(|i| {
                if i.key_pressed(egui::Key::Plus) || i.key_pressed(egui::Key::Equals) {
                    delta = 1;
                } else if i.key_pressed(egui::Key::Minus) {
                    delta = -1;
                }
            });
        }
        if delta != 0 {
            self.adjust_click(delta, bulge);
        }
        if ui
            .checkbox(&mut self.adjust.centre, "keep the selected pair centered")
            .on_hover_text(
                "The view follows the selected pair through edits. Panning releases it \
                     until the next click or edit.",
            )
            .changed()
        {
            self.adjust.centre_paused = false;
        }
        ui.checkbox(&mut self.adjust.relax_after, "relax after each edit").on_hover_text(
            "Each relax starts from the shape on screen. Relax in Build relaxes the edited \
                 design from its drawing.",
        );
        ui.add_enabled_ui(self.adjust.relax_after, |ui| {
            ui.checkbox(&mut self.adjust.quick, "quick relax (fast, approximate)").on_hover_text(
                "A fast, approximate relax after each edit, skipping the start-up stages. \
                     When you are done editing, use Relax in Build for the final model.",
            );
        });
        if self.adjust.in_flight {
            let q: i64 = self.adjust.queued.iter().map(|q| q.1.abs()).sum();
            ui.label(if q > 0 {
                format!("editing... ({q} more waiting)")
            } else {
                "editing...".to_string()
            });
        }
        if let Some(l) = &self.adjust.last {
            ui.label(RichText::new(l.as_str()).small());
        }
        if let Some(e) = &self.adjust.error {
            ui.colored_label(crate::theme::alert(ui), e.as_str());
        }
        ui.horizontal(|ui| {
            ui.label(format!("{} edit(s) in force", self.adjust.edits));
            let can_undo = !self.adjust.in_flight && self.adjust.edits > 0;
            if ui.add_enabled(can_undo, egui::Button::new("Undo")).clicked() {
                match self.adjust_assembly() {
                    Err(e) => self.adjust.error = Some(format!("not undoing: {e}")),
                    Ok(assembly) => {
                        if let Some(s) = &self.adjust.session {
                            let req = Req::Undo {
                                flags: self.flags.clone(),
                                reference: self.reference.clone(),
                                assembly,
                            };
                            if s.tx.send(req).is_ok() {
                                self.adjust.in_flight = true;
                            }
                        }
                    }
                }
            }
        });
    }

    /// For a pyFuRNAce design: whether its saved copy gets a pyFuRNAce .json, which
    /// pyFuRNAce writes, and the Python to find pyFuRNAce in when it was not found. Said
    /// under Start editing for the open design, and in the save section for the edited one.
    fn adjust_json_ui(&mut self, ui: &mut egui::Ui) {
        let design = self.adjust.origin.as_ref().or(self.files.as_ref());
        let drawn_in_pyfurnace = design.is_some_and(|o| adj::design_json(o).is_ok());
        if !drawn_in_pyfurnace {
            return;
        }
        let dim = crate::theme::of(ui).text_dim;
        let missing = match &self.adjust.found {
            None => {
                ui.label(RichText::new("looking for pyFuRNAce...").small().color(dim));
                return;
            }
            Some(Ok(_)) => {
                let note = "The saved design gets its pyFuRNAce .json.";
                ui.label(RichText::new(note).small().color(dim));
                return;
            }
            Some(Err(e)) => e.clone(),
        };
        let note = "pyFuRNAce was not found: the saved design gets no .json.";
        ui.label(RichText::new(note).small().color(crate::theme::warn(ui)));
        if self.adjust.python_field.is_empty() {
            if let Some(p) = &self.prefs.pyfurnace_python {
                self.adjust.python_field = p.display().to_string();
            }
        }
        ui.collapsing(RichText::new("Where pyFuRNAce is").small(), |ui| {
            let mut use_python = false;
            ui.horizontal(|ui| {
                ui.label("Python");
                ui.add(
                    crate::theme::field(egui::TextEdit::singleline(&mut self.adjust.python_field))
                        .hint_text("found automatically"),
                )
                .on_hover_text(format!(
                    "The Python that has pyFuRNAce. Empty: {}, then conda and PATH. It is used \
                     by the next editing session.",
                    adj::PYTHON_ENV
                ));
                use_python = ui.button("Use").clicked();
            });
            if use_python {
                let t = self.adjust.python_field.trim();
                self.prefs.pyfurnace_python = (!t.is_empty()).then(|| PathBuf::from(t));
                let _ = self.prefs.save();
                self.adjust_start_search();
            }
            ui.label(RichText::new(missing).small().monospace());
        });
    }

    fn adjust_save_ui(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.label("Save as");
            ui.add(crate::theme::field(egui::TextEdit::singleline(&mut self.adjust.save_name)));
        });
        let name = self.adjust.save_name.trim().to_string();
        let target = self.adjust.origin.as_ref().map(|o| adj::save_dir(o, &name));
        let name_ok = !name.is_empty() && !name.contains(['/', '\\']) && !name.starts_with('.');
        let free = target.as_ref().is_some_and(|t| !t.exists());
        if let Some(t) = &target {
            ui.label(RichText::new(format!("to {}", t.display())).small());
        }
        let just_saved = target.is_some() && target == self.adjust.saved_dir;
        if name_ok && !free && !just_saved {
            ui.colored_label(crate::theme::warn(ui), "that folder exists; pick another name");
        } else if just_saved {
            ui.label(RichText::new("saved there; a new name saves another copy").small());
        }
        if ui
            .add_enabled(name_ok && free && !self.adjust.in_flight, egui::Button::new("Save"))
            .clicked()
        {
            if let (Some(s), Some(dir)) = (&self.adjust.session, target) {
                let _ = s.tx.send(Req::Save { dir, name });
            }
        }
        if let Some(m) = &self.adjust.saved {
            ui.label(RichText::new(m.as_str()).small());
        }
        self.adjust_json_ui(ui);
        ui.separator();
        let stop = ui
            .button("Stop editing")
            .on_hover_text("Reopen the design as it was. Edits not saved are dropped.")
            .clicked();
        if let Some(w) = &self.adjust.work {
            let dir = w.dat.parent().map_or_else(String::new, |d| d.display().to_string());
            ui.label(RichText::new(format!("working copy: {dir}")).small());
        }
        if stop {
            let origin = self.adjust.origin.clone();
            self.adjust_stop_relax();
            self.adjust.end();
            if let Some(o) = origin {
                self.adopt(&o.dat);
            }
        }
    }
}
