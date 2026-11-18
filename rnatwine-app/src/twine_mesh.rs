//! The twine model as a triangle mesh in binary glTF 2.0 (`.glb`), for a renderer outside
//! RNAtwine: each strand is three plies, each a core tube with seven fibres wound on it (or
//! one smooth tube a ply, for a lighter file), and base pairs are thin rods. Every tube is a
//! closed surface. Coordinates are in angstrom in the frame of the design's coordinates, the
//! frame an exported PDB is in, so the two lie on each other. Colours are per vertex
//! (`COLOR_0`, linear RGB): the file carries the colouring it was written with.
//!
//! Long-form notes: docs/app.md

use std::f32::consts::TAU;
use std::io::Write;

use rnatwine_run::colour::{self, Rgb};
use rnatwine_run::math::{add, cross, dot, length, normalize_or, scale, sub, Vec3};
use rnatwine_run::scene::{BondKind, Scene};

use crate::build_draw::{smooth, strands, twine_colours, ViewOptions};

/// The twine, nm: the same as `twine_impostor.wgsl` draws. Three plies of radius `PLY_R`,
/// their centres `PLY_OFFSET` off the strand's axis, one turn in `LAY` of strand, laid
/// against the duplex; on each ply `FIBRES` fibres of radius `FIBRE_R`, one turn in
/// `FIBRE_LAY`, each a little lighter or darker than the next by up to `FIBRE_TONE`.
const PLIES: usize = 3;
const PLY_R: f32 = 0.17;
const PLY_OFFSET: f32 = 0.196;
const LAY: f32 = -3.0;
const FIBRES: usize = 7;
const FIBRE_R: f32 = 0.045;
const FIBRE_LAY: f32 = 1.4;
const FIBRE_TONE: f32 = 0.10;
/// A ply's core, seen between its fibres, is drawn at this share of the strand's colour.
const CORE_TONE: f32 = 0.6;
/// Spacing of the rings of a tube along the strand, nm, and the vertices round a ring.
const STEP: f32 = 0.1;
const SIDES: usize = 6;
/// A base pair's rod: radius, nm, and colour.
const PAIR_R: f32 = 0.075;
const PAIR_COLOUR: u32 = 0xc4_c7_cc;
/// Angstrom per nm.
const ANGSTROM: f32 = 10.0;

/// A tube along `pts`, coloured per point.
struct Tube {
    pts: Vec<Vec3>,
    radius: f32,
    cols: Vec<Rgb>,
}

/// Triangles with a position, normal and colour per vertex.
#[derive(Default)]
pub struct Mesh {
    pos: Vec<Vec3>,
    nrm: Vec<Vec3>,
    col: Vec<Rgb>,
    idx: Vec<u32>,
}

impl Mesh {
    #[must_use]
    pub fn triangles(&self) -> usize {
        self.idx.len() / 3
    }

    #[must_use]
    pub fn vertices(&self) -> usize {
        self.pos.len()
    }

    /// The box the mesh lies in: its least and greatest coordinates.
    #[must_use]
    pub fn bounds(&self) -> (Vec3, Vec3) {
        let lo = self.pos.iter().fold([f32::MAX; 3], |lo, p| [0, 1, 2].map(|k| lo[k].min(p[k])));
        let hi = self.pos.iter().fold([f32::MIN; 3], |hi, p| [0, 1, 2].map(|k| hi[k].max(p[k])));
        (lo, hi)
    }

    /// Sweep a ring of `sides` vertices along the tube and cap both ends, so the tube is one
    /// closed surface wound outward.
    fn tube(&mut self, t: &Tube, sides: usize) {
        let n = t.pts.len();
        if n < 2 {
            return;
        }
        let tan = |i: usize| {
            normalize_or(
                sub(t.pts[(i + 1).min(n - 1)], t.pts[i.saturating_sub(1)]),
                [0.0, 0.0, 1.0],
            )
        };
        let t0 = tan(0);
        let mut u: Vec3 =
            if dot(t0, [0.0, 0.0, 1.0]).abs() < 0.9 { [0.0, 0.0, 1.0] } else { [0.0, 1.0, 0.0] };
        let base = self.pos.len() as u32;
        let s = sides as u32;
        for i in 0..n {
            let ti = tan(i);
            u = normalize_or(sub(u, scale(ti, dot(u, ti))), cross(ti, [1.0, 0.0, 0.0]));
            // u x w = t, so a ring runs anticlockwise seen from ahead.
            let w = cross(ti, u);
            for k in 0..sides {
                let a = TAU * k as f32 / sides as f32;
                let r = add(scale(u, a.cos()), scale(w, a.sin()));
                self.pos.push(add(t.pts[i], scale(r, t.radius)));
                self.nrm.push(r);
                self.col.push(t.cols[i]);
            }
            if i > 0 {
                let (p, q) = (base + (i as u32 - 1) * s, base + i as u32 * s);
                for k in 0..s {
                    let k1 = (k + 1) % s;
                    self.idx.extend_from_slice(&[p + k, p + k1, q + k1, p + k, q + k1, q + k]);
                }
            }
        }
        // Caps: a fan from a centre vertex to the end ring itself.
        for (end, i) in [(0, 0), (1, n - 1)] {
            let c = self.pos.len() as u32;
            self.pos.push(t.pts[i]);
            self.nrm.push(if end == 0 { scale(tan(i), -1.0) } else { tan(i) });
            self.col.push(t.cols[i]);
            let ring = base + i as u32 * s;
            for k in 0..s {
                let k1 = (k + 1) % s;
                let fan =
                    if end == 0 { [c, ring + k1, ring + k] } else { [c, ring + k, ring + k1] };
                self.idx.extend_from_slice(&fan);
            }
        }
    }
}

/// `c` lighter (`f` above 1) or darker (below).
fn tone(c: Rgb, f: f32) -> Rgb {
    c.map(|x| if f < 1.0 { x * f } else { x + (1.0 - x) * (f - 1.0) })
}

/// One strand through `path` (its nucleotides, coloured `cols`) as the centrelines of its
/// tubes: with `fibres`, each ply's core and its fibres; without, each ply as one tube.
fn strand_tubes(path: &[Vec3], cols: &[Rgb], fibres: bool) -> Vec<Tube> {
    const PER_STEP: usize = 6;
    let fine = smooth(path, PER_STEP);
    // Arc length at every point of the smooth curve; a nucleotide sits at every sixth.
    let mut along = vec![0.0f32; fine.len()];
    for i in 1..fine.len() {
        along[i] = along[i - 1] + length(sub(fine[i], fine[i - 1]));
    }
    let total = along[fine.len() - 1];
    let rings = ((total / STEP).ceil() as usize).max(1);
    let per_ply = if fibres { 1 + FIBRES } else { 1 };
    let rho = PLY_R - FIBRE_R;
    let radius = |t: usize| match (fibres, t % per_ply) {
        (false, _) => PLY_R,
        (true, 0) => rho,
        (true, _) => FIBRE_R,
    };
    let mut out: Vec<Tube> = (0..PLIES * per_ply)
        .map(|t| Tube { pts: Vec::with_capacity(rings + 1), radius: radius(t), cols: Vec::new() })
        .collect();
    let mut frame: Vec3 = [0.0; 3];
    let mut seg = 0;
    for r in 0..=rings {
        let s = total * r as f32 / rings as f32;
        while seg + 2 < fine.len() && along[seg + 1] < s {
            seg += 1;
        }
        let span = (along[seg + 1] - along[seg]).max(1e-9);
        let f = ((s - along[seg]) / span).clamp(0.0, 1.0);
        let p = add(scale(fine[seg], 1.0 - f), scale(fine[seg + 1], f));
        let t = normalize_or(sub(fine[seg + 1], fine[seg]), [0.0, 0.0, 1.0]);
        // The strand's colour here: between the two nucleotides this point lies between.
        let x = (seg as f32 + f) / PER_STEP as f32;
        let lo = (x.floor() as usize).min(cols.len() - 2);
        let c = add(scale(cols[lo], 1.0 - (x - lo as f32)), scale(cols[lo + 1], x - lo as f32));
        // A frame carried along the strand without twist.
        if r == 0 {
            frame =
                if dot(t, [0.0, 0.0, 1.0]).abs() < 0.9 { [0.0, 0.0, 1.0] } else { [0.0, 1.0, 0.0] };
        }
        frame = normalize_or(sub(frame, scale(t, dot(frame, t))), cross(t, [1.0, 0.0, 0.0]));
        let b = cross(t, frame);
        let turn = TAU * s / LAY;
        for k in 0..PLIES {
            let a = turn + TAU * k as f32 / PLIES as f32;
            let er = add(scale(frame, a.cos()), scale(b, a.sin()));
            let et = add(scale(frame, -a.sin()), scale(b, a.cos()));
            let centre = add(p, scale(er, PLY_OFFSET));
            let core = &mut out[k * per_ply];
            core.pts.push(centre);
            core.cols.push(if fibres { tone(c, CORE_TONE) } else { c });
            for j in 0..per_ply - 1 {
                let be = TAU * s / FIBRE_LAY + TAU * j as f32 / FIBRES as f32;
                let h = ((k * 7 + j * 13) as f32 * 2.399).sin();
                let fibre = &mut out[k * per_ply + 1 + j];
                fibre
                    .pts
                    .push(add(centre, add(scale(er, rho * be.cos()), scale(et, rho * be.sin()))));
                fibre.cols.push(tone(c, 1.0 + FIBRE_TONE * h));
            }
        }
    }
    out
}

/// The scene as twine: the strands, and the base pairs and formed kissing-loop pairs as
/// rods. Colours are the colour mode's, as the twine view draws them. In angstrom, in the
/// frame the scene's coordinates were read in.
#[must_use]
pub fn build(scene: &Scene, opts: &ViewOptions, fibres: bool) -> (Mesh, Mesh) {
    // Out of the viewing frame: `y = axes * (x - centre)` undone, then nm to angstrom.
    let f = &scene.frame;
    let home = |p: Vec3| -> Vec3 {
        [0, 1, 2].map(|c| {
            let x = f.centre[c] + (0..3).map(|r| f.axes[r][c] * f64::from(p[r])).sum::<f64>();
            x as f32 * ANGSTROM
        })
    };
    let moved = |t: Tube| Tube {
        pts: t.pts.into_iter().map(home).collect(),
        radius: t.radius * ANGSTROM,
        cols: t.cols,
    };
    let cols = twine_colours(scene, opts);
    let mut twine = Mesh::default();
    for chain in strands(scene) {
        let path: Vec<Vec3> = chain.iter().map(|&i| scene.pos[i]).collect();
        let tint: Vec<Rgb> = chain.iter().map(|&i| cols[i]).collect();
        for t in strand_tubes(&path, &tint, fibres) {
            let sides = if t.radius > FIBRE_R { SIDES + 2 } else { SIDES };
            twine.tube(&moved(t), sides);
        }
    }
    let mut pairs = Mesh::default();
    let grey = colour::srgb_hex(PAIR_COLOUR);
    for b in &scene.bonds {
        if matches!(b.kind, BondKind::Rung | BondKind::KlFormed) {
            let pts = vec![scene.pos[b.i as usize], scene.pos[b.j as usize]];
            pairs.tube(&moved(Tube { pts, radius: PAIR_R, cols: vec![grey; 2] }), 8);
        }
    }
    (twine, pairs)
}

/// Write `meshes` (name, mesh, roughness) as one `.glb`: a node, a mesh and a material each.
///
/// # Errors
/// When the file cannot be written.
pub fn write_glb(path: &std::path::Path, meshes: &[(&str, &Mesh, f32)]) -> std::io::Result<()> {
    let mut bin: Vec<u8> = Vec::new();
    let (mut views, mut accessors) = (Vec::new(), Vec::new());
    let (mut gl_meshes, mut nodes, mut materials) = (Vec::new(), Vec::new(), Vec::new());
    for (m, (name, mesh, rough)) in meshes.iter().enumerate() {
        let (lo, hi) = mesh.bounds();
        let first = accessors.len();
        for (k, v) in [&mesh.pos, &mesh.nrm, &mesh.col].into_iter().enumerate() {
            let at = bin.len();
            v.iter().flatten().for_each(|c| bin.extend_from_slice(&c.to_le_bytes()));
            views.push(format!(
                r#"{{"buffer":0,"byteOffset":{at},"byteLength":{},"target":34962}}"#,
                v.len() * 12
            ));
            // glTF asks for the bounds of positions.
            let bounds = if k == 0 {
                format!(
                    r#","min":[{},{},{}],"max":[{},{},{}]"#,
                    lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]
                )
            } else {
                String::new()
            };
            accessors.push(format!(
                r#"{{"bufferView":{},"componentType":5126,"count":{},"type":"VEC3"{bounds}}}"#,
                views.len() - 1,
                v.len()
            ));
        }
        let at = bin.len();
        mesh.idx.iter().for_each(|i| bin.extend_from_slice(&i.to_le_bytes()));
        views.push(format!(
            r#"{{"buffer":0,"byteOffset":{at},"byteLength":{},"target":34963}}"#,
            mesh.idx.len() * 4
        ));
        accessors.push(format!(
            r#"{{"bufferView":{},"componentType":5125,"count":{},"type":"SCALAR"}}"#,
            views.len() - 1,
            mesh.idx.len()
        ));
        gl_meshes.push(format!(
            r#"{{"name":"{name}","primitives":[{{"attributes":{{"POSITION":{first},"NORMAL":{},"COLOR_0":{}}},"indices":{},"material":{m},"mode":4}}]}}"#,
            first + 1,
            first + 2,
            first + 3
        ));
        nodes.push(format!(r#"{{"name":"{name}","mesh":{m}}}"#));
        materials.push(format!(
            r#"{{"name":"{name}","pbrMetallicRoughness":{{"baseColorFactor":[1,1,1,1],"metallicFactor":0,"roughnessFactor":{rough}}}}}"#
        ));
    }
    let scene_nodes: Vec<String> = (0..nodes.len()).map(|i| i.to_string()).collect();
    let mut json = format!(
        r#"{{"asset":{{"version":"2.0","generator":"RNAtwine"}},"scene":0,"scenes":[{{"nodes":[{}]}}],"nodes":[{}],"meshes":[{}],"materials":[{}],"accessors":[{}],"bufferViews":[{}],"buffers":[{{"byteLength":{}}}]}}"#,
        scene_nodes.join(","),
        nodes.join(","),
        gl_meshes.join(","),
        materials.join(","),
        accessors.join(","),
        views.join(","),
        bin.len()
    )
    .into_bytes();
    // Both chunks end on a four-byte boundary: the text padded with spaces, the data with zeros.
    json.resize(json.len().next_multiple_of(4), b' ');
    bin.resize(bin.len().next_multiple_of(4), 0);
    let total = 12 + 8 + json.len() + 8 + bin.len();
    let mut f = std::io::BufWriter::new(std::fs::File::create(path)?);
    f.write_all(b"glTF")?;
    for x in [2u32, total as u32, json.len() as u32, 0x4E4F_534A] {
        f.write_all(&x.to_le_bytes())?;
    }
    f.write_all(&json)?;
    for x in [bin.len() as u32, 0x004E_4942] {
        f.write_all(&x.to_le_bytes())?;
    }
    f.write_all(&bin)?;
    f.flush()
}

/// Write the scene's twine model to `path`, and say what was written: vertices and triangles.
///
/// # Errors
/// When the file cannot be written.
pub fn export(
    path: &std::path::Path,
    scene: &Scene,
    opts: &ViewOptions,
    fibres: bool,
) -> std::io::Result<(usize, usize)> {
    let (twine, pairs) = build(scene, opts, fibres);
    write_glb(path, &[("strands", &twine, 0.75), ("base_pairs", &pairs, 0.5)])?;
    Ok((twine.vertices() + pairs.vertices(), twine.triangles() + pairs.triangles()))
}

#[cfg(test)]
#[path = "tests/twine_mesh.rs"]
mod tests;
