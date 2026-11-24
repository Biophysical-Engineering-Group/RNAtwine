//! oxRNA's nucleotide frame read from atoms: the inverse of oxRNA's own atomistic export.
//!
//! oxRNA writes each nucleotide as one rigid template per base type, placed in its site's frame
//! (`a1`, `a3 x a1`, `a3`). Fitting a template's base ring and C1' onto a residue recovers the
//! site and both vectors: exactly for oxRNA's own output, and to the base's own fit for any
//! other structure. Angstrom throughout; the site is oxRNA's center of mass, the model's footing.
//!
//! Long-form notes: docs/pdb_import.md

use rnatwine_core::geom::Vec3;
use rnatwine_core::linalg::rigid_align;

use crate::residues::Residue;

/// A nucleotide's oxRNA frame, angstrom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Frame {
    /// The site, oxRNA's center of mass.
    pub site: Vec3,
    /// Base-pairing direction, unit.
    pub a1: Vec3,
    /// Stacking direction, unit and perpendicular to `a1`.
    pub a3: Vec3,
    /// Residual of the template fit over the atoms it used; zero when not fitted.
    pub fit_rms: f64,
    /// Atoms the fit used; zero when not fitted.
    pub n_fit: usize,
}

/// Fewest atoms a frame is fitted from.
pub const MIN_FIT_ATOMS: usize = 4;

const FIT_PURINE: [&str; 10] = ["N9", "C8", "N7", "C5", "C6", "N1", "C2", "N3", "C4", "C1'"];
const FIT_PYRIMIDINE: [&str; 7] = ["N1", "C2", "N3", "C4", "C5", "C6", "C1'"];

// Heavy atoms of oxRNA's per-base templates in the site frame: x along a1, y along a3 x a1,
// z along a3. Measured from three oxRNA exports, which agree to 0.002 A; every nucleotide of
// each export sits on its template to within 0.03 A (the files' own rounding).
/// A: 22 heavy atoms.
// Atom positions, A: C4's x of 1.6180 is a coordinate, not the golden ratio clippy (1.100)
// reads in it.
#[allow(clippy::approx_constant)]
const TEMPLATE_A: [(&str, Vec3); 22] = [
    ("N9", [0.2798, -0.1141, -0.3079]),
    ("C8", [0.1425, -1.4647, -0.4781]),
    ("N7", [1.2696, -2.0742, -0.4876]),
    ("C5", [2.2136, -1.0847, -0.2990]),
    ("C6", [3.6240, -1.0415, -0.2023]),
    ("N6", [4.3661, -2.1784, -0.3283]),
    ("N1", [4.2570, 0.1073, -0.0032]),
    ("C2", [3.5758, 1.2587, 0.0735]),
    ("N3", [2.2526, 1.3467, -0.0116]),
    ("C4", [1.6180, 0.1405, -0.1949]),
    ("P", [-4.2297, -2.3832, 1.1290]),
    ("OP1", [-3.7884, -3.2840, 0.0404]),
    ("OP2", [-4.3275, -3.0013, 2.4663]),
    ("O5'", [-3.2147, -1.1714, 1.1686]),
    ("C5'", [-3.6520, 0.1234, 1.5905]),
    ("C4'", [-2.7410, 1.1831, 1.0047]),
    ("O4'", [-1.3693, 0.7931, 1.1261]),
    ("C3'", [-3.0192, 1.4004, -0.5005]),
    ("O3'", [-3.3933, 2.7903, -0.6906]),
    ("C2'", [-1.7517, 1.2303, -1.2820]),
    ("O2'", [-1.3415, 2.3277, -2.0318]),
    ("C1'", [-0.7290, 0.9127, -0.1708]),
];
/// C: 20 heavy atoms.
// Measured coordinates; N4's z (-0.3183 A) only resembles 1/pi.
#[allow(clippy::approx_constant)]
const TEMPLATE_C: [(&str, Vec3); 20] = [
    ("N1", [0.8478, 0.5325, 0.1976]),
    ("C2", [2.1255, 0.9517, -0.1969]),
    ("O2", [2.4099, 2.1361, -0.3841]),
    ("N3", [3.0574, -0.0203, -0.3579]),
    ("C4", [2.8047, -1.2884, -0.1974]),
    ("N4", [3.8877, -2.0886, -0.3183]),
    ("C5", [1.4883, -1.8368, 0.1077]),
    ("C6", [0.5731, -0.8401, 0.3173]),
    ("P", [-3.2695, -2.6988, 0.9249]),
    ("OP1", [-4.6927, -2.7430, 0.5292]),
    ("OP2", [-2.3890, -3.6799, 0.2416]),
    ("O5'", [-2.6868, -1.2630, 0.5874]),
    ("C5'", [-3.3298, -0.0446, 0.9593]),
    ("C4'", [-2.4397, 1.1320, 0.6123]),
    ("O4'", [-1.1997, 1.1565, 1.3634]),
    ("C3'", [-2.0260, 1.1270, -0.8642]),
    ("O3'", [-3.0419, 1.5802, -1.7573]),
    ("C2'", [-0.8601, 2.0984, -0.8078]),
    ("O2'", [-1.3045, 3.4427, -0.6417]),
    ("C1'", [-0.1574, 1.6125, 0.4563]),
];
/// G: 23 heavy atoms.
const TEMPLATE_G: [(&str, Vec3); 23] = [
    ("N9", [0.2389, -0.4382, 0.2170]),
    ("C8", [0.1514, -1.7930, 0.3538]),
    ("N7", [1.2979, -2.3678, 0.2632]),
    ("C5", [2.2144, -1.3537, 0.0577]),
    ("C6", [3.6644, -1.3619, -0.1300]),
    ("O6", [4.4082, -2.3318, -0.1339]),
    ("N1", [4.1973, -0.0711, -0.3214]),
    ("C2", [3.4161, 1.0478, -0.3494]),
    ("N2", [3.9795, 2.2283, -0.6864]),
    ("N3", [2.1391, 1.0636, -0.1059]),
    ("C4", [1.5616, -0.1538, 0.0476]),
    ("P", [-4.6991, -2.6518, 1.4674]),
    ("OP1", [-6.1120, -2.2436, 1.3088]),
    ("OP2", [-4.3025, -3.8676, 0.7208]),
    ("O5'", [-3.7580, -1.4412, 1.0547]),
    ("C5'", [-4.0841, -0.0891, 1.4085]),
    ("C4'", [-3.0433, 0.8402, 0.8183]),
    ("O4'", [-1.7602, 0.4025, 1.2935]),
    ("C3'", [-2.9944, 0.7395, -0.7218]),
    ("O3'", [-3.6351, 1.8492, -1.3859]),
    ("C2'", [-1.5294, 0.8567, -1.1062]),
    ("O2'", [-1.1243, 2.0874, -1.6529]),
    ("C1'", [-0.7981, 0.5775, 0.2321]),
];
/// U: 20 heavy atoms.
const TEMPLATE_U: [(&str, Vec3); 20] = [
    ("N1", [1.0337, 0.4351, 0.0201]),
    ("C2", [2.3455, 0.9033, -0.1738]),
    ("O2", [2.6140, 2.0878, -0.3388]),
    ("N3", [3.3566, -0.0469, -0.1539]),
    ("C4", [3.1298, -1.4069, -0.0048]),
    ("O4", [4.1024, -2.1378, 0.0058]),
    ("C5", [1.7228, -1.8427, 0.1464]),
    ("C6", [0.7533, -0.9121, 0.1679]),
    ("P", [-3.0189, -2.7570, 1.2892]),
    ("OP1", [-4.4729, -2.9496, 1.1337]),
    ("OP2", [-2.2175, -3.7777, 0.5792]),
    ("O5'", [-2.4942, -1.3296, 0.8245]),
    ("C5'", [-3.1147, -0.0822, 1.1159]),
    ("C4'", [-2.2907, 1.0035, 0.4616]),
    ("O4'", [-0.9963, 1.0823, 1.0748]),
    ("C3'", [-1.9898, 0.7474, -1.0186]),
    ("O3'", [-3.0008, 1.1563, -1.9430]),
    ("C2'", [-0.8092, 1.6689, -1.1859]),
    ("O2'", [-1.3067, 2.9898, -1.1828]),
    ("C1'", [-0.0265, 1.4568, 0.0816]),
];

/// The template for `base` (A, C, G or U), heavy atoms in the site frame.
#[must_use]
pub fn template(base: char) -> Option<&'static [(&'static str, Vec3)]> {
    match base.to_ascii_uppercase() {
        'A' => Some(&TEMPLATE_A),
        'C' => Some(&TEMPLATE_C),
        'G' => Some(&TEMPLATE_G),
        'U' => Some(&TEMPLATE_U),
        _ => None,
    }
}

/// The atoms a frame is fitted on: the base ring and C1', the part of a nucleotide oxRNA and a
/// real structure share whatever the sugar pucker and backbone do.
#[must_use]
pub fn fit_atoms(base: char) -> &'static [&'static str] {
    match base.to_ascii_uppercase() {
        'A' | 'G' => &FIT_PURINE,
        _ => &FIT_PYRIMIDINE,
    }
}

/// The frame of a residue of `base` with these atoms (primed names), or `None` when fewer than
/// [`MIN_FIT_ATOMS`] of the fit atoms are present.
#[must_use]
pub fn fit(base: char, atoms: &Residue) -> Option<Frame> {
    let tpl = template(base)?;
    let (mut p, mut q) = (Vec::new(), Vec::new());
    for name in fit_atoms(base) {
        let (Some(t), Some(a)) =
            (tpl.iter().find(|(n, _)| n == name), atoms.iter().find(|(n, _)| n == name))
        else {
            continue;
        };
        p.push(t.1);
        q.push(a.1);
    }
    if p.len() < MIN_FIT_ATOMS {
        return None;
    }
    // `p @ R.T + c` matches `q`: the template origin lands on `c`, its axes on R's columns.
    let (r, c) = rigid_align(&p, &q);
    let map = |v: Vec3| {
        [
            r[0][0] * v[0] + r[0][1] * v[1] + r[0][2] * v[2] + c[0],
            r[1][0] * v[0] + r[1][1] * v[1] + r[1][2] * v[2] + c[1],
            r[2][0] * v[0] + r[2][1] * v[1] + r[2][2] * v[2] + c[2],
        ]
    };
    let ss: f64 = p
        .iter()
        .zip(&q)
        .map(|(a, b)| {
            let m = map(*a);
            (m[0] - b[0]).powi(2) + (m[1] - b[1]).powi(2) + (m[2] - b[2]).powi(2)
        })
        .sum();
    Some(Frame {
        site: c,
        a1: [r[0][0], r[1][0], r[2][0]],
        a3: [r[0][2], r[1][2], r[2][2]],
        fit_rms: (ss / p.len() as f64).sqrt(),
        n_fit: p.len(),
    })
}

/// Whether a uracil's base joins C1' at C5 rather than N1 (a pseudouridine under a name the
/// table does not know): C5 is the nearer of the two to C1'.
fn c_glycosidic(r: &crate::pdbread::ReadResidue) -> bool {
    let at = |n: &str| r.atoms.iter().find(|(m, _)| m == n).map(|(_, x)| *x);
    let d = |a: Vec3, b: Vec3| {
        ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
    };
    match (r.base, at("C1'"), at("N1"), at("C5")) {
        ('U', Some(c1), Some(n1), Some(c5)) => d(c1, c5) < d(c1, n1),
        _ => false,
    }
}

/// The frame of a residue as read: [`fit`] on its atoms, a pseudouridine's base atoms taken
/// under the uridine names of the places they hold (its N1 sits where uridine's C5 does, C2
/// where C4 does, and back), so its stacking and pairing directions read as uridine's.
#[must_use]
pub fn fit_read(r: &crate::pdbread::ReadResidue) -> Option<Frame> {
    if !crate::pdbread::is_pseudouridine(&r.id.name) && !c_glycosidic(r) {
        return fit(r.base, &r.atoms);
    }
    let swap = |n: &str| -> String {
        match n {
            "N1" => "C5",
            "C5" => "N1",
            "C2" => "C4",
            "C4" => "C2",
            "O2" => "O4",
            "O4" => "O2",
            other => other,
        }
        .to_string()
    };
    let atoms: Residue = r.atoms.iter().map(|(n, x)| (swap(n), *x)).collect();
    fit(r.base, &atoms)
}

/// The template of `base` placed in `frame`: heavy atoms, primed names, angstrom. `a3` is
/// taken perpendicular to `a1`, so a frame read from a configuration file need not be exact.
#[must_use]
pub fn place(base: char, frame: &Frame) -> Residue {
    let Some(tpl) = template(base) else { return Vec::new() };
    let unit = |v: Vec3| {
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        [v[0] / n, v[1] / n, v[2] / n]
    };
    let e1 = unit(frame.a1);
    let d = e1[0] * frame.a3[0] + e1[1] * frame.a3[1] + e1[2] * frame.a3[2];
    let e3 = unit([frame.a3[0] - d * e1[0], frame.a3[1] - d * e1[1], frame.a3[2] - d * e1[2]]);
    let e2 = [
        e3[1] * e1[2] - e3[2] * e1[1],
        e3[2] * e1[0] - e3[0] * e1[2],
        e3[0] * e1[1] - e3[1] * e1[0],
    ];
    tpl.iter()
        .map(|(n, v)| {
            let x =
                std::array::from_fn(|k| frame.site[k] + v[0] * e1[k] + v[1] * e2[k] + v[2] * e3[k]);
            ((*n).to_string(), x)
        })
        .collect()
}

/// How far `atoms` sit from `base`'s whole template placed in `frame`: rms over every template
/// atom present, A. oxRNA's own export places the whole nucleotide rigidly, backbone included,
/// so its residues sit within the files' rounding; a real structure's backbone does not.
#[must_use]
pub fn placement_rms(base: char, frame: &Frame, atoms: &Residue) -> Option<f64> {
    let placed = place(base, frame);
    let (mut ss, mut n) = (0.0, 0usize);
    for (name, x) in &placed {
        if let Some((_, y)) = atoms.iter().find(|(m, _)| m == name) {
            ss += (0..3).map(|k| (x[k] - y[k]).powi(2)).sum::<f64>();
            n += 1;
        }
    }
    (n >= MIN_FIT_ATOMS).then(|| (ss / n as f64).sqrt())
}

#[cfg(test)]
#[path = "tests/oxframe.rs"]
mod tests;
