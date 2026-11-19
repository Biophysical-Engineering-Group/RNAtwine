//! What the view says about one nucleotide: where it sits (strand, copy, helix), what it
//! pairs and stacks with, how the elastic model treats it, and, once full atoms are built
//! for the geometry on screen, its conformation (sugar pucker, glycosidic and backbone
//! torsions, base-pair and stacking geometry). The nucleotide card over the view shows it
//! (`app/nt_card.rs`); everything here is a pure function of the scene and the atoms.
//!
//! Atom names are read in either notation (`C1'` or `C1*`). Torsions follow the IUPAC
//! definitions; references are the A-form RNA fiber values.
//!
//! Long-form notes: docs/app.md

use std::collections::BTreeMap;

use rnatwine_core::geom::Vec3;
use rnatwine_run::scene::{BondKind, Scene};

/// A nucleotide's place along its strand: the strand's number among the scene's strands
/// (1-based, in index order), how many there are, and the place (1-based, 5' to 3').
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StrandPlace {
    pub strand: usize,
    pub strands: usize,
    pub place: usize,
    pub len: usize,
}

/// One covalent step from the nucleotide: to which, its base, whether it is a crossover, and
/// the bead-to-bead distance, nm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Step {
    pub nt: u32,
    pub base: Option<char>,
    pub crossover: bool,
    pub dist_nm: f32,
}

/// What a nucleotide's partner is to it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PairKind {
    /// A base pair of a helix.
    BasePair,
    /// A pair across a kissing loop.
    KissingLoop,
    /// A pair of an undeclared bulged kissing loop.
    BulgedLoop,
}

impl PairKind {
    /// What the card says of it; nothing for a pair of a helix, the ordinary case.
    #[must_use]
    pub fn word(self) -> Option<&'static str> {
        match self {
            Self::BasePair => None,
            Self::KissingLoop => Some("kissing loop"),
            Self::BulgedLoop => Some("bulged kissing loop"),
        }
    }
}

/// The nucleotide's partner.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Partner {
    pub nt: u32,
    pub base: Option<char>,
    pub kind: PairKind,
    /// "Watson–Crick", "G·U wobble" or "non-canonical", from the two bases; `None` with
    /// either base unknown.
    pub class: Option<&'static str>,
    pub dist_nm: f32,
}

/// The names of the two canonical pair classes.
pub const WATSON_CRICK: &str = "Watson–Crick";
/// See [`WATSON_CRICK`].
pub const WOBBLE: &str = "G·U wobble";

/// The class of the pair two bases make, from their letters alone.
#[must_use]
pub fn pair_class(a: char, b: char) -> Option<&'static str> {
    let n = |c: char| match c.to_ascii_uppercase() {
        'T' => 'U',
        c => c,
    };
    let (a, b) = (n(a), n(b));
    if !"ACGU".contains(a) || !"ACGU".contains(b) {
        return None;
    }
    let mut p = [a, b];
    p.sort_unstable();
    Some(match p {
        ['C', 'G'] | ['A', 'U'] => WATSON_CRICK,
        ['G', 'U'] => WOBBLE,
        _ => "non-canonical",
    })
}

/// The mark between two paired bases in the sequence window: `|` Watson-Crick, `:` wobble,
/// `.` any other pair, a space for none.
fn pair_mark(class: Option<&str>) -> char {
    match class {
        Some(c) if c == WATSON_CRICK => '|',
        Some(c) if c == WOBBLE => ':',
        Some(_) => '.',
        None => ' ',
    }
}

/// The nucleotide's neighbourhood as three monospace lines: its strand 5' to 3' with it in
/// brackets, the pairing marks, and what each pairs with, read 3' to 5' beneath it
/// (`-` for an unpaired one).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Window {
    pub strand: String,
    pub marks: String,
    pub partners: String,
}

/// How a nucleotide stacks on a neighbor, from the two bases' ring atoms: the distance
/// between the ring centers, A, and the angle between the ring planes, degrees (0..90).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Stacking {
    pub nt: u32,
    pub centroid_ang: f64,
    pub angle_deg: f64,
}

/// Ring centers closer than this, A, with planes within [`STACK_MAX_ANGLE_DEG`], stack.
pub const STACK_MAX_CENTROID_ANG: f64 = 4.5;
/// See [`STACK_MAX_CENTROID_ANG`].
pub const STACK_MAX_ANGLE_DEG: f64 = 30.0;

impl Stacking {
    /// Whether the two bases stack by the criteria above.
    #[must_use]
    pub fn stacked(&self) -> bool {
        self.centroid_ang <= STACK_MAX_CENTROID_ANG && self.angle_deg <= STACK_MAX_ANGLE_DEG
    }
}

/// The backbone torsions' names, in order, and their A-form RNA values, degrees.
pub const TORSIONS: [(&str, f64); 6] = [
    ("alpha", -68.0),
    ("beta", 178.0),
    ("gamma", 54.0),
    ("delta", 82.0),
    ("epsilon", -153.0),
    ("zeta", -71.0),
];
/// The glycosidic torsion's A-form value, degrees.
pub const CHI_A_FORM_DEG: f64 = -158.0;
/// A Watson-Crick pair's C1'-C1' distance in A-form RNA, A.
pub const C1C1_A_FORM_ANG: f64 = 10.5;

/// The conformation of one residue of the full-atom model.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Conformation {
    /// The atom the pointer was on, if it was.
    pub clicked_atom: Option<String>,
    /// Pseudorotation phase, degrees 0..360.
    pub pucker_deg: Option<f64>,
    /// Glycosidic torsion, degrees.
    pub chi_deg: Option<f64>,
    /// alpha to zeta, degrees; `None` where an atom is missing (alpha at a 5' end, epsilon
    /// and zeta at a 3' end).
    pub torsions: [Option<f64>; 6],
    /// O3' of this residue to P of the next, A.
    pub link3_ang: Option<f64>,
    /// To the partner: C1'-C1', and N1-N3 between the purine and the pyrimidine, A.
    pub c1c1_ang: Option<f64>,
    pub n1n3_ang: Option<f64>,
    /// On the 5' and on the 3' neighbor.
    pub stack5: Option<Stacking>,
    pub stack3: Option<Stacking>,
}

/// The sugar pucker's name, from its pseudorotation phase: the envelope whose sector it lies in.
#[must_use]
pub fn pucker_name(phase_deg: f64) -> &'static str {
    const NAMES: [&str; 10] = [
        "C3'-endo", "C4'-exo", "O4'-endo", "C1'-exo", "C2'-endo", "C3'-exo", "C4'-endo", "O4'-exo",
        "C1'-endo", "C2'-exo",
    ];
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let k = (phase_deg.rem_euclid(360.0) / 36.0).floor() as usize;
    NAMES[k.min(9)]
}

/// The pucker's family: north (the A-form's, C3'-endo), south (C2'-endo, B-form), or between.
#[must_use]
pub fn pucker_family(phase_deg: f64) -> &'static str {
    let p = phase_deg.rem_euclid(360.0);
    if p >= rnatwine_pdb::quality::NORTH_FROM_DEG || p <= rnatwine_pdb::quality::NORTH_TO_DEG {
        "north"
    } else if (126.0..=198.0).contains(&p) {
        "south"
    } else {
        "between"
    }
}

/// `anti` or `syn`, from the glycosidic torsion.
#[must_use]
pub fn chi_name(chi_deg: f64) -> &'static str {
    if chi_deg.abs() >= 90.0 {
        "anti"
    } else {
        "syn"
    }
}

/// Everything the card shows about one nucleotide.
#[derive(Debug, Clone, PartialEq)]
pub struct NtReport {
    pub nt: u32,
    pub base: Option<char>,
    /// Copy (0-based) and copies, in an assembly.
    pub copy: Option<(usize, usize)>,
    pub strand: Option<StrandPlace>,
    pub prime5: Option<Step>,
    pub prime3: Option<Step>,
    pub partner: Option<Partner>,
    /// The key of the kissing loop it is in.
    pub kl: Option<String>,
    /// The helical stack it is in, and how many nucleotides that stack holds.
    pub stack: Option<(i32, usize)>,
    pub window: Window,
    /// The elastic model's numbers for it, as label and value: how far the relax moved it
    /// from the drawing, and its thermal fluctuation once that is computed.
    pub model: Vec<(&'static str, String)>,
    /// Close approaches: the other nucleotide, the distance in nm, and whether it is a hard clash.
    pub contacts: Vec<(u32, f32, bool)>,
    pub conformation: Option<Conformation>,
}

/// The full-atom model behind a report: the placed residues (A, the design's frame) and the
/// frame the view draws them in.
pub struct Atoms<'a> {
    pub placed: &'a BTreeMap<usize, rnatwine_pdb::residues::Residue>,
    pub frame: &'a rnatwine_run::camera::CanonicalFrame,
    /// Where the pointer met an atom, nm, the view's frame.
    pub clicked: Option<[f32; 3]>,
}

fn dist(a: [f32; 3], b: [f32; 3]) -> f32 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

fn sub(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}

/// The torsion about `b`-`c` of `a`-`b`-`c`-`d`, degrees in -180..180 (IUPAC sign).
#[must_use]
pub fn dihedral_deg(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> f64 {
    let (b0, b1, b2) = (sub(a, b), sub(c, b), sub(d, c));
    let n = norm(b1).max(1e-12);
    let u = [b1[0] / n, b1[1] / n, b1[2] / n];
    let v = sub(b0, [u[0] * dot(b0, u), u[1] * dot(b0, u), u[2] * dot(b0, u)]);
    let w = sub(b2, [u[0] * dot(b2, u), u[1] * dot(b2, u), u[2] * dot(b2, u)]);
    dot(cross(u, v), w).atan2(dot(v, w)).to_degrees()
}

/// An atom of `r` by name, in either notation.
fn atom(r: &rnatwine_pdb::residues::Residue, name: &str) -> Option<Vec3> {
    let canon = |s: &str| s.trim().replace('*', "'");
    let want = canon(name);
    r.iter().find(|(n, _)| canon(n) == want).map(|(_, x)| *x)
}

/// The ring atoms of a base: the purine's nine, else the pyrimidine's six.
fn ring(r: &rnatwine_pdb::residues::Residue) -> Option<Vec<Vec3>> {
    const PURINE: [&str; 9] = ["N9", "C8", "N7", "C5", "C6", "N1", "C2", "N3", "C4"];
    const PYRIMIDINE: [&str; 6] = ["N1", "C2", "N3", "C4", "C5", "C6"];
    let names: &[&str] = if atom(r, "N9").is_some() { &PURINE } else { &PYRIMIDINE };
    names.iter().map(|n| atom(r, n)).collect()
}

/// A base ring's center and unit normal (Newell's method, orientation free).
fn plane(ring: &[Vec3]) -> (Vec3, Vec3) {
    let k = ring.len() as f64;
    let c = ring.iter().fold([0.0; 3], |s, p| [s[0] + p[0] / k, s[1] + p[1] / k, s[2] + p[2] / k]);
    let mut n = [0.0; 3];
    for (i, p) in ring.iter().enumerate() {
        let q = ring[(i + 1) % ring.len()];
        n[0] += (p[1] - q[1]) * (p[2] + q[2]);
        n[1] += (p[2] - q[2]) * (p[0] + q[0]);
        n[2] += (p[0] - q[0]) * (p[1] + q[1]);
    }
    let l = norm(n).max(1e-12);
    (c, [n[0] / l, n[1] / l, n[2] / l])
}

/// How the bases of `a` and `b` stack, by their ring atoms.
#[must_use]
pub fn stacking(
    a: &rnatwine_pdb::residues::Residue,
    b: &rnatwine_pdb::residues::Residue,
    nt: u32,
) -> Option<Stacking> {
    let (ca, na) = plane(&ring(a)?);
    let (cb, nb) = plane(&ring(b)?);
    let angle = dot(na, nb).abs().clamp(0.0, 1.0).acos().to_degrees();
    Some(Stacking { nt, centroid_ang: norm(sub(ca, cb)), angle_deg: angle })
}

/// The conformation of residue `i`, with its strand neighbors and its partner where known.
#[must_use]
pub fn conformation(
    atoms: &Atoms<'_>,
    i: u32,
    prime5: Option<u32>,
    prime3: Option<u32>,
    partner: Option<u32>,
) -> Option<Conformation> {
    let res = |k: u32| atoms.placed.get(&(k as usize));
    let r = res(i)?;
    let prev = prime5.and_then(res);
    let next = prime3.and_then(res);
    let at = |r: Option<&rnatwine_pdb::residues::Residue>, n: &str| r.and_then(|r| atom(r, n));
    let me = |n: &str| atom(r, n);
    let tor =
        |p: [Option<Vec3>; 4]| -> Option<f64> { Some(dihedral_deg(p[0]?, p[1]?, p[2]?, p[3]?)) };
    let purine = me("N9").is_some();
    let torsions = [
        tor([at(prev, "O3'"), me("P"), me("O5'"), me("C5'")]),
        tor([me("P"), me("O5'"), me("C5'"), me("C4'")]),
        tor([me("O5'"), me("C5'"), me("C4'"), me("C3'")]),
        tor([me("C5'"), me("C4'"), me("C3'"), me("O3'")]),
        tor([me("C4'"), me("C3'"), me("O3'"), at(next, "P")]),
        tor([me("C3'"), me("O3'"), at(next, "P"), at(next, "O5'")]),
    ];
    let chi = if purine {
        tor([me("O4'"), me("C1'"), me("N9"), me("C4")])
    } else {
        tor([me("O4'"), me("C1'"), me("N1"), me("C2")])
    };
    // The pucker through the crate's own measure, on the residue in prime notation.
    let primed: rnatwine_pdb::residues::Residue =
        r.iter().map(|(n, x)| (n.trim().replace('*', "'"), *x)).collect();
    let pucker = rnatwine_pdb::quality::pucker_phase_deg(&primed);
    let link3 = me("O3'").zip(at(next, "P")).map(|(a, b)| norm(sub(a, b)));
    let pr = partner.and_then(res);
    let c1c1 = me("C1'").zip(at(pr, "C1'")).map(|(a, b)| norm(sub(a, b)));
    // N1 of the purine to N3 of the pyrimidine.
    let n1n3 = pr.and_then(|p| {
        let p_purine = atom(p, "N9").is_some();
        match (purine, p_purine) {
            (true, false) => Some(norm(sub(me("N1")?, atom(p, "N3")?))),
            (false, true) => Some(norm(sub(me("N3")?, atom(p, "N1")?))),
            _ => None,
        }
    });
    // The atom the pointer was on: the residue's atom nearest that point, in the view's frame.
    let clicked_atom = atoms.clicked.and_then(|q| {
        r.iter()
            .map(|(n, x)| {
                let p = atoms.frame.apply([x[0] * 0.1, x[1] * 0.1, x[2] * 0.1]);
                #[allow(clippy::cast_possible_truncation)]
                let d = dist([p[0] as f32, p[1] as f32, p[2] as f32], q);
                (d, n)
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .filter(|(d, _)| *d < 0.15)
            .map(|(_, n)| n.trim().replace('*', "'"))
    });
    Some(Conformation {
        clicked_atom,
        pucker_deg: pucker,
        chi_deg: chi,
        torsions,
        link3_ang: link3,
        c1c1_ang: c1c1,
        n1n3_ang: n1n3,
        stack5: prev.zip(prime5).and_then(|(p, k)| stacking(r, p, k)),
        stack3: next.zip(prime3).and_then(|(n, k)| stacking(r, n, k)),
    })
}

/// A covalent neighbor: which nucleotide, and whether the step to it is a crossover.
pub type Neighbor = Option<(u32, bool)>;

/// The covalent neighbors of `i`: the nucleotide before it (5') and after it (3') along its
/// strand, by backbone or crossover step.
#[must_use]
pub fn neighbors(scene: &Scene, i: u32) -> (Neighbor, Neighbor) {
    let mut out = (None, None);
    for b in &scene.bonds {
        let crossover = match b.kind {
            BondKind::Backbone => false,
            BondKind::Crossover => true,
            _ => continue,
        };
        // Nucleotides are numbered 5' to 3' along a strand.
        if b.j == i && b.i + 1 == i {
            out.0 = Some((b.i, crossover));
        } else if b.i == i && b.j == i + 1 {
            out.1 = Some((b.j, crossover));
        }
    }
    out
}

/// The report on nucleotide `i`. `seq` is the base of every nucleotide where known (empty
/// otherwise), `copy` its copy and the copies in an assembly, `atoms` the full-atom model
/// when it is built for the geometry on screen. `pos` is where each nucleotide is drawn.
#[must_use]
#[allow(clippy::too_many_lines)]
pub fn report(
    scene: &Scene,
    pos: &[[f32; 3]],
    i: u32,
    seq: &[char],
    copy: Option<(usize, usize)>,
    atoms: Option<&Atoms<'_>>,
) -> Option<NtReport> {
    let iu = i as usize;
    if iu >= scene.n_nt || pos.len() != scene.n_nt {
        return None;
    }
    let base = |k: u32| seq.get(k as usize).copied();
    let at = |k: u32| pos[k as usize];
    let chains = crate::build_draw::strands(scene);
    let strand = chains.iter().enumerate().find_map(|(s, c)| {
        c.iter().position(|&k| k == iu).map(|place| StrandPlace {
            strand: s + 1,
            strands: chains.len(),
            place: place + 1,
            len: c.len(),
        })
    });
    let (n5, n3) = neighbors(scene, i);
    let step = |n: Option<(u32, bool)>| {
        n.map(|(k, crossover)| Step {
            nt: k,
            base: base(k),
            crossover,
            dist_nm: dist(at(i), at(k)),
        })
    };
    let (prime5, prime3) = (step(n5), step(n3));

    let partner = rnatwine_run::scene::pair_partner(&scene.bonds, iu).and_then(|p| {
        let p = u32::try_from(p).ok()?;
        let (lo, hi) = (i.min(p), i.max(p));
        let kind = scene.bonds.iter().find(|b| (b.i, b.j) == (lo, hi)).map(|b| match b.kind {
            BondKind::KlFormed | BondKind::KlUnformed => PairKind::KissingLoop,
            BondKind::Bkl => PairKind::BulgedLoop,
            _ => PairKind::BasePair,
        })?;
        let class = base(i).zip(base(p)).and_then(|(a, b)| pair_class(a, b));
        Some(Partner { nt: p, base: base(p), kind, class, dist_nm: dist(at(i), at(p)) })
    });

    let kl = scene
        .kl_of
        .get(iu)
        .copied()
        .flatten()
        .and_then(|k| scene.kl_units.get(k as usize))
        .map(|u| u.key.split('#').next().unwrap_or(&u.key).to_string());
    let stack = scene
        .stack_of
        .get(iu)
        .copied()
        .filter(|&s| s >= 0)
        .map(|s| (s, scene.stack_of.iter().filter(|&&t| t == s).count()));

    // The window: three nucleotides either side along the strand.
    let window = {
        let chain = chains.iter().find(|c| c.contains(&iu));
        let around: Vec<Option<u32>> = match chain {
            Some(c) => {
                let at_i = c.iter().position(|&k| k == iu).unwrap_or(0) as isize;
                (-3..=3)
                    .map(|d| {
                        let j = at_i + d;
                        (j >= 0 && (j as usize) < c.len()).then(|| c[j as usize] as u32)
                    })
                    .collect()
            }
            None => (-3..=3).map(|d| (d == 0).then_some(i)).collect(),
        };
        let letter = |k: u32| base(k).unwrap_or('N');
        let (mut strand_line, mut marks, mut partners) =
            (String::from("5' "), String::from("   "), String::from("3' "));
        for (d, k) in (-3..=3).zip(&around) {
            let (open, close) = if d == 0 { ('[', ']') } else { (' ', ' ') };
            match k {
                Some(k) => {
                    let p = rnatwine_run::scene::pair_partner(&scene.bonds, *k as usize)
                        .and_then(|p| u32::try_from(p).ok());
                    let class =
                        p.and_then(|p| base(*k).zip(base(p))).and_then(|(a, b)| pair_class(a, b));
                    strand_line.extend([open, letter(*k), close]);
                    marks.extend([
                        ' ',
                        if p.is_some() { pair_mark(class.or(Some("?"))) } else { ' ' },
                        ' ',
                    ]);
                    partners.extend([open, p.map_or('-', letter), close]);
                }
                None => {
                    strand_line.push_str("   ");
                    marks.push_str("   ");
                    partners.push_str("   ");
                }
            }
        }
        strand_line.push_str(" 3'");
        partners.push_str(" 5'");
        Window { strand: strand_line, marks, partners }
    };

    let mut model: Vec<(&'static str, String)> = Vec::new();
    if let Some(d) = scene.displacement_nm.get(iu) {
        model.push(("Moved", format!("{d:.2} nm")));
    }
    let rmsf = scene
        .rmsf_nm
        .get(iu)
        .filter(|_| !scene.rmsf_undetermined.get(iu).copied().unwrap_or(false));
    if let Some(v) = rmsf {
        model.push(("Fluctuation", format!("{v:.2} nm")));
    }

    let mut contacts: Vec<(u32, f32, bool)> = scene
        .clashes
        .iter()
        .filter_map(|c| {
            let other = if c.i == iu {
                c.j
            } else if c.j == iu {
                c.i
            } else {
                return None;
            };
            #[allow(clippy::cast_possible_truncation)]
            let d = c.d_nm as f32;
            Some((other as u32, d, c.d_nm < rnatwine_core::analysis::report::CLASH_HARD_NM))
        })
        .collect();
    contacts.sort_by(|a, b| a.1.total_cmp(&b.1));

    let conformation = atoms
        .and_then(|a| conformation(a, i, n5.map(|x| x.0), n3.map(|x| x.0), partner.map(|p| p.nt)));

    Some(NtReport {
        nt: i,
        base: base(i),
        copy,
        strand,
        prime5,
        prime3,
        partner,
        kl,
        stack,
        window,
        model,
        contacts,
        conformation,
    })
}

#[cfg(test)]
#[path = "tests/inspect.rs"]
mod tests;
