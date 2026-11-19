use super::*;

/// A right-handed helix of `n` sites, nm: chiral, so its mirror image is not a rotation of it.
fn helix(n: usize) -> Vec<Vec3> {
    (0..n)
        .map(|k| {
            let a = 0.6 * k as f64;
            [1.0 * a.cos(), 1.0 * a.sin(), 0.28 * k as f64 + 0.002 * (k * k) as f64]
        })
        .collect()
}

/// A proper rotation about an oblique axis and a shift.
fn moved(p: &[Vec3]) -> Vec<Vec3> {
    let (c, s) = (0.6_f64.cos(), 0.6_f64.sin());
    let r: Mat3 = [[c, -s, 0.0], [s * 0.8, c * 0.8, -0.6], [s * 0.6, c * 0.6, 0.8]];
    let r = rnatwine_core::linalg::orthonormalise(&r);
    p.iter().map(|&x| add(mat_vec(&r, x), [3.0, -2.0, 7.5])).collect()
}

fn seq(n: usize) -> Vec<char> {
    (0..n).map(|k| ['G', 'A', 'C', 'U', 'U', 'G', 'C'][(k * 7 + k / 3) % 7]).collect()
}

#[test]
fn an_alignment_pairs_identical_sequences_one_to_one_and_skips_an_insertion() {
    let a: Vec<char> = "GGACUCAUCCG".chars().collect();
    let (pairs, identical) = align(&a, &a).unwrap();
    assert_eq!(identical, a.len());
    assert!(pairs.iter().all(|&(i, j)| i == j));
    // The reference has two extra nucleotides in the middle and a tail.
    let b: Vec<char> = "GGACUAACAUCCGUUU".chars().collect();
    let (pairs, identical) = align(&a, &b).unwrap();
    assert_eq!(identical, a.len(), "{pairs:?}");
    assert_eq!(pairs.first(), Some(&(0, 0)));
    assert_eq!(pairs.last(), Some(&(10, 12)));
    // T reads as U; N matches anything but is not counted identical.
    let (_, id) = align(&['G', 'T', 'N'], &['G', 'U', 'A']).unwrap();
    assert_eq!(id, 2);
}

#[test]
fn half_floats_read_as_their_values() {
    assert_eq!(f16_to_f32(0x3c00), 1.0);
    assert_eq!(f16_to_f32(0xc000), -2.0);
    assert_eq!(f16_to_f32(0x3800), 0.5);
    assert_eq!(f16_to_f32(0x0000), 0.0);
    assert!((f16_to_f32(0x0001) - 2f32.powi(-24)).abs() < 1e-12);
}

#[test]
fn a_matching_structure_is_compared_nucleotide_for_nucleotide() {
    let x = helix(120);
    let pos = Positions::from_rows(&x);
    let s = seq(120);
    let strands = vec![(0..120).collect::<Vec<_>>()];
    let model = Model { pos: &pos, seq: &s, strands: &strands };
    // The reference: the same strand moved, missing its first ten, one site off by 0.5 nm.
    let mut c1 = moved(&x)[10..].to_vec();
    c1[50][0] += 0.5;
    let st = Structure { chains: vec![Chain { id: "B".into(), bases: s[10..].to_vec(), c1 }] };
    let c = compare(&Reference::Structure(st), &model, ENCLOSE_DEFAULT).unwrap();
    assert_eq!(c.how, How::ByResidue);
    assert_eq!(c.matched, 110);
    assert!(c.per_nt_ang[..10].iter().all(|d| d.is_nan()), "not in the reference: not compared");
    let rmsd = c.rmsd_ang.unwrap();
    assert!(rmsd > 0.1 && rmsd < 1.0, "{rmsd}");
    let worst = (10..120).max_by(|&a, &b| c.per_nt_ang[a].total_cmp(&c.per_nt_ang[b])).unwrap();
    assert_eq!(worst, 60, "the site moved stands out");
    assert_eq!(c.chains.len(), 1);
    assert_eq!((c.chains[0].chain.as_str(), c.chains[0].identical), ("B", 110));
    assert_eq!(c.overlay.points.len(), 110);
    // The overlay is in the model's frame: the moved reference lies back on the model.
    let p = c.overlay.points[0];
    assert!(dist([p[0].into(), p[1].into(), p[2].into()], x[10]) < 0.05);
}

#[test]
fn a_structure_of_another_sequence_is_fitted_by_shape() {
    let x = helix(150);
    let pos = Positions::from_rows(&x);
    let s = seq(150);
    let strands = vec![(0..150).collect::<Vec<_>>()];
    let model = Model { pos: &pos, seq: &s, strands: &strands };
    let other: Vec<char> = s.iter().map(|_| 'A').collect();
    let st = Structure { chains: vec![Chain { id: "A".into(), bases: other, c1: moved(&x) }] };
    let c = compare(&Reference::Structure(st), &model, ENCLOSE_DEFAULT).unwrap();
    assert_eq!(c.how, How::ByShape);
    assert!(c.mean_ang < 1.5, "the shape is found: {} A", c.mean_ang);
    assert!(c.covered > 0.9, "{}", c.covered);
    assert!(!c.mirrored);
}

/// A map of Gaussian blobs at `sites` on a 0.2 nm grid.
fn blob_map(sites: &[Vec3]) -> DensityMap {
    let lo = [-1.5, -1.5, -1.5];
    let hi = sites
        .iter()
        .fold([f64::NEG_INFINITY; 3], |m, p| [m[0].max(p[0]), m[1].max(p[1]), m[2].max(p[2])]);
    let step = 0.2;
    let lo = [
        sites.iter().map(|p| p[0]).fold(f64::INFINITY, f64::min) + lo[0],
        sites.iter().map(|p| p[1]).fold(f64::INFINITY, f64::min) + lo[1],
        sites.iter().map(|p| p[2]).fold(f64::INFINITY, f64::min) + lo[2],
    ];
    let n = [0, 1, 2].map(|k| ((hi[k] + 1.5 - lo[k]) / step).ceil() as usize + 1);
    let mut data = vec![0.0f32; n[0] * n[1] * n[2]];
    // Each blob over the voxels within 1 nm of its site.
    for c in sites {
        let lo_i = [0, 1, 2].map(|k| (((c[k] - 1.0 - lo[k]) / step).floor().max(0.0)) as usize);
        let hi_i = [0, 1, 2].map(|k| (((c[k] + 1.0 - lo[k]) / step).ceil() as usize).min(n[k] - 1));
        for z in lo_i[2]..=hi_i[2] {
            for y in lo_i[1]..=hi_i[1] {
                for x in lo_i[0]..=hi_i[0] {
                    let p =
                        [lo[0] + x as f64 * step, lo[1] + y as f64 * step, lo[2] + z as f64 * step];
                    let v = (-(dist(p, *c).powi(2)) / (2.0 * 0.25 * 0.25)).exp();
                    data[x + n[0] * (y + n[1] * z)] += v as f32;
                }
            }
        }
    }
    let (s, ss) =
        data.iter().fold((0.0, 0.0), |(s, ss), &v| (s + f64::from(v), ss + f64::from(v).powi(2)));
    let count = data.len() as f64;
    DensityMap {
        n,
        axes: [0, 1, 2],
        step_ang: [10.0 * step; 3],
        origin_ang: lo.map(|v| 10.0 * v),
        data,
        mean: s / count,
        sd: (ss / count - (s / count).powi(2)).sqrt(),
    }
}

#[test]
fn a_model_is_fitted_into_its_map_and_a_mirrored_map_is_found_out() {
    let x = helix(100);
    let pos = Positions::from_rows(&x);
    let s = seq(100);
    let strands = vec![(0..100).collect::<Vec<_>>()];
    let model = Model { pos: &pos, seq: &s, strands: &strands };
    let map = blob_map(&moved(&x));
    let c = compare(&Reference::Map(map.clone()), &model, ENCLOSE_DEFAULT).unwrap();
    assert_eq!(c.how, How::Map);
    assert!(c.mean_ang < 1.5, "{} A", c.mean_ang);
    assert!(c.inside.unwrap() > 0.95, "{:?}", c.inside);
    assert!(!c.mirrored);
    assert!(!c.overlay.points.is_empty() && c.overlay.joined.is_empty());
    // The same density, mirrored: the fit takes the mirror image and says so.
    let mirrored: Vec<Vec3> = moved(&x).iter().map(|p| [-p[0], p[1], p[2]]).collect();
    let c = compare(&Reference::Map(blob_map(&mirrored)), &model, ENCLOSE_DEFAULT).unwrap();
    assert!(c.mirrored, "mean {} A", c.mean_ang);
    assert!(c.mean_ang < 1.5, "{} A", c.mean_ang);
}

#[test]
fn an_mrc_file_reads_its_grid_axes_and_origin() {
    // 3 x 2 x 2, float32, origin set, axes in the usual order.
    let mut b = vec![0u8; 1024];
    let mut put_i = |k: usize, v: i32| b[4 * k..4 * k + 4].copy_from_slice(&v.to_le_bytes());
    for (k, v) in
        [(0, 3), (1, 2), (2, 2), (3, 2), (7, 3), (8, 2), (9, 2), (16, 1), (17, 2), (18, 3)]
    {
        put_i(k, v);
    }
    let mut put_f = |k: usize, v: f32| b[4 * k..4 * k + 4].copy_from_slice(&v.to_le_bytes());
    for (k, v) in [(10, 6.0), (11, 4.0), (12, 4.0), (49, 10.0), (50, 20.0), (51, 30.0)] {
        put_f(k, v);
    }
    b[212] = 0x44;
    b[213] = 0x41;
    for v in 0..12 {
        b.extend_from_slice(&(v as f32).to_le_bytes());
    }
    let m = DensityMap::parse(&b).unwrap();
    assert_eq!(m.n, [3, 2, 2]);
    assert_eq!(m.step_ang, [2.0, 2.0, 2.0]);
    assert_eq!(m.position_nm([1, 1, 1]), [1.2, 2.2, 3.2]);
    assert_eq!(m.data[1 + 3 * (1 + 2)], 10.0);
    assert!((m.value_at_nm([1.2, 2.2, 3.2]).unwrap() - 10.0).abs() < 1e-9);
    assert!(m.value_at_nm([0.0, 0.0, 0.0]).is_none(), "off the grid");
    // A big-endian stamp is refused rather than misread.
    let mut big = b.clone();
    big[212] = 0x11;
    assert!(DensityMap::parse(&big).is_err());
}

#[test]
fn a_tiles_strands_repeat_over_its_copies() {
    let tile = vec![vec![0, 1, 2], vec![3, 4]];
    assert_eq!(copies_of(&tile, 10), vec![vec![0, 1, 2], vec![3, 4], vec![5, 6, 7], vec![8, 9]]);
    assert_eq!(
        copies_of(&tile, 7),
        vec![(0..7).collect::<Vec<_>>()],
        "not whole copies: one strand"
    );
}

/// A run of `pos` with sequence `seq` and `strands`, as a reference: one tile.
fn run_of(pos: &[Vec3], seq: &[char], strands: &[Vec<usize>]) -> Reference {
    run_of_copies(pos, seq, strands, 1)
}

/// The same, in `copies` copies of one tile.
fn run_of_copies(pos: &[Vec3], seq: &[char], strands: &[Vec<usize>], copies: usize) -> Reference {
    Reference::Run(Run {
        label: "run #1".into(),
        design: "fixture".into(),
        pos: Positions::from_rows(pos),
        seq: seq.to_vec(),
        strands: strands.to_vec(),
        copies,
        assumed: false,
    })
}

/// `p` scaled by `s` about its centroid: a deformation no rigid motion absorbs, so the
/// superposition is the identity and each site's deviation is `|s - 1|` times its distance
/// from the centroid.
fn scaled(p: &[Vec3], s: f64) -> Vec<Vec3> {
    let c = mean(p);
    p.iter().map(|&x| add(c, sub(x, c).map(|v| s * v))).collect()
}

#[test]
fn a_run_of_the_same_design_is_matched_nucleotide_for_nucleotide() {
    let x = helix(120);
    let pos = Positions::from_rows(&x);
    let s = seq(120);
    let strands = vec![(0..50).collect::<Vec<_>>(), (50..120).collect()];
    let model = Model { pos: &pos, seq: &s, strands: &strands };
    // The same run: nothing to move, nothing off.
    let c = compare(&run_of(&x, &s, &strands), &model, ENCLOSE_DEFAULT).unwrap();
    assert_eq!((c.how, c.matched, c.n_reference, c.of_run), (How::ByIndex, 120, 120, true));
    assert!(c.relabel.is_none(), "one tile: no labelling to try");
    assert!(c.rmsd_ang.unwrap() < 1e-9, "{:?}", c.rmsd_ang);
    assert_eq!(c.overlay.points.len(), 120);
    let breaks: Vec<usize> = (0..120).filter(|&k| !c.overlay.joined[k]).collect();
    assert_eq!(breaks, vec![49, 119], "joined along each strand, not across");
    // Moved rigidly: the superposition takes the motion out.
    let c = compare(&run_of(&moved(&x), &s, &strands), &model, ENCLOSE_DEFAULT).unwrap();
    assert!(c.rmsd_ang.unwrap() < 1e-6, "{:?}", c.rmsd_ang);
    let p = c.overlay.points[7];
    assert!(dist([p[0].into(), p[1].into(), p[2].into()], x[7]) < 1e-5, "in the model's frame");
    // Swollen by 2% and moved: the RMSD is 2% of the radius of gyration.
    let c =
        compare(&run_of(&moved(&scaled(&x, 1.02)), &s, &strands), &model, ENCLOSE_DEFAULT).unwrap();
    let centre = mean(&x);
    let rg = (x.iter().map(|&p| dist(p, centre).powi(2)).sum::<f64>() / 120.0).sqrt();
    let want = 10.0 * 0.02 * rg;
    let rmsd = c.rmsd_ang.unwrap();
    assert!((rmsd - want).abs() < 1e-6 * want, "{rmsd} A, expected {want} A");
    for (k, &d) in c.per_nt_ang.iter().enumerate() {
        let want = 10.0 * 0.02 * dist(x[k], centre);
        assert!((f64::from(d) - want).abs() < 1e-4, "nt {k}: {d} A, expected {want} A");
    }
    // Run wording: nucleotide sites, not C1' atoms.
    let lines = c.lines().join("\n");
    assert!(lines.contains("nucleotide sites") && !lines.contains("C1'"), "{lines}");
}

/// `copies` copies of a two-strand tile of 60 nt, each 5 nm along x of the one before: the
/// sites, sequence and strands.
fn chain_of(copies: usize) -> (Vec<Vec3>, Vec<char>, Vec<Vec<usize>>) {
    let tile = helix(60);
    let x: Vec<Vec3> = (0..copies)
        .flat_map(|c| tile.iter().map(move |&p| add(p, [5.0 * c as f64, 0.0, 0.0])))
        .collect();
    let s: Vec<char> = seq(60).into_iter().cycle().take(60 * copies).collect();
    let strands = copies_of(&[(0..25).collect(), (25..60).collect()], 60 * copies);
    (x, s, strands)
}

#[test]
fn identical_copies_are_matched_under_the_labelling_that_fits_best() {
    let (x, s, strands) = chain_of(2);
    let pos = Positions::from_rows(&x);
    let model = Model { pos: &pos, seq: &s, strands: &strands };
    // One strand of the second copy pushed 0.3 nm along z: matched as numbered, and only that
    // strand's nucleotides stand out.
    let mut y = x.clone();
    for p in &mut y[85..120] {
        p[2] += 0.3;
    }
    let c = compare(&run_of_copies(&y, &s, &strands, 2), &model, ENCLOSE_DEFAULT).unwrap();
    assert_eq!(c.how, How::ByIndex);
    let r = c.relabel.as_ref().unwrap();
    assert!(r.is_identity() && r.tried == 2, "{r:?}");
    let lo = c.per_nt_ang[..85].iter().copied().fold(0.0, f32::max);
    let hi = c.per_nt_ang[85..].iter().copied().fold(f32::INFINITY, f32::min);
    assert!(hi > lo, "the pushed strand {hi} A against the rest's largest {lo} A");
    // The same structure with its copies numbered the other way round: found, and said.
    let swapped: Vec<Vec3> = (0..120).map(|i| x[(i + 60) % 120]).collect();
    let c = compare(&run_of_copies(&swapped, &s, &strands, 2), &model, ENCLOSE_DEFAULT).unwrap();
    assert!(c.rmsd_ang.unwrap() < 1e-6, "{:?}", c.rmsd_ang);
    let r = c.relabel.as_ref().unwrap();
    assert_eq!((r.to.clone(), r.tried), (vec![1, 0], 2));
    assert!(r.as_numbered_ang > 10.0, "as numbered {} A", r.as_numbered_ang);
    let lines = c.lines().join("\n");
    assert!(lines.contains("copies matched 1->2, 2->1 (model -> run)"), "{lines}");
    // Copies that differ in a base are not exchanged: only the numbering is tried.
    let mut t = s.clone();
    t[70] = if t[70] == 'A' { 'G' } else { 'A' };
    let model = Model { pos: &pos, seq: &t, strands: &strands };
    let c = compare(&run_of_copies(&swapped, &t, &strands, 2), &model, ENCLOSE_DEFAULT).unwrap();
    assert!(c.relabel.is_none() && c.rmsd_ang.unwrap() > 10.0, "{:?}", c.rmsd_ang);
}

#[test]
fn more_copies_than_are_permuted_are_tried_under_cyclic_shifts() {
    let (x, s, strands) = chain_of(6);
    let pos = Positions::from_rows(&x);
    let model = Model { pos: &pos, seq: &s, strands: &strands };
    // The run numbers each copy one on: its copy a + 1 is the model's copy a.
    let mut y = x.clone();
    for (i, &p) in x.iter().enumerate() {
        y[((i / 60 + 1) % 6) * 60 + i % 60] = p;
    }
    let c = compare(&run_of_copies(&y, &s, &strands, 6), &model, ENCLOSE_DEFAULT).unwrap();
    assert!(c.rmsd_ang.unwrap() < 1e-6, "{:?}", c.rmsd_ang);
    let r = c.relabel.as_ref().unwrap();
    assert_eq!((r.to.clone(), r.tried), (vec![1, 2, 3, 4, 5, 0], 12), "shifts and reverses");
    // Up to four copies, every labelling.
    assert_eq!(labellings(4, 240, |_| 'A').len(), 24);
    assert_eq!(labellings(4, 240, |_| 'A')[0], vec![0, 1, 2, 3], "the numbering first");
    // A count that is not whole copies, or none: the run as one block.
    for copies in [0, 7] {
        let c = compare(&run_of_copies(&y, &s, &strands, copies), &model, ENCLOSE_DEFAULT).unwrap();
        assert!(c.relabel.is_none() && c.rmsd_ang.unwrap() > 10.0, "{copies}: {:?}", c.rmsd_ang);
    }
}

#[test]
fn a_run_of_another_design_is_matched_by_sequence_or_fitted_by_shape() {
    let x = helix(120);
    let pos = Positions::from_rows(&x);
    let s = seq(120);
    let strands = vec![(0..120).collect::<Vec<_>>()];
    let model = Model { pos: &pos, seq: &s, strands: &strands };
    // Ten nucleotides shorter: not the same design, so matched by sequence.
    let c = compare(
        &run_of(&moved(&x)[10..], &s[10..], &[(0..110).collect()]),
        &model,
        ENCLOSE_DEFAULT,
    )
    .unwrap();
    assert_eq!((c.how, c.matched, c.of_run), (How::ByResidue, 110, true));
    assert!(c.rmsd_ang.unwrap() < 1e-6, "{:?}", c.rmsd_ang);
    assert_eq!(c.chains[0].chain, "1", "the run's strands are named by number");
    let lines = c.lines().join("\n");
    assert!(lines.contains("the run's strand 1") && !lines.contains("C1'"), "{lines}");
    // Another sequence altogether: fitted by shape.
    let other: Vec<char> = s.iter().map(|_| 'A').collect();
    let c = compare(&run_of(&moved(&x), &other, &strands), &model, ENCLOSE_DEFAULT).unwrap();
    assert_eq!((c.how, c.of_run), (How::ByShape, true));
    assert!(c.mean_ang < 1.5, "{} A", c.mean_ang);
    let lines = c.lines().join("\n");
    assert!(lines.contains("no strand of the run") && !lines.contains("C1'"), "{lines}");
}

#[test]
fn a_run_file_reads_back_as_a_run_reference() {
    let fx = rnatwine_fixture::two_loops("experiment-runfile", rnatwine_fixture::Declare::Both);
    let n = fx.n_nt;
    // A topology of two strands beside the fixture's files.
    let k = n / 2;
    let top = format!(
        "{n} 2 5->3\n{} type=RNA circular=false\n{} type=RNA circular=false\n",
        &fx.sequence[..k],
        &fx.sequence[k..]
    );
    std::fs::write(fx.dir.join("fixture.top"), top).unwrap();
    let x = helix(n);
    let pos = Positions::from_rows(&x);
    let summary = crate::runfile::Summary {
        n_nt: n,
        energy: 1.0,
        termination: "converged".into(),
        stalled: false,
        grad_ratio: 1e-6,
        grad_inf_pn: 1e-3,
        n_iter: 10,
        kl_formed: (2, 2),
        kl_detail: Vec::new(),
        n_clashes_045: 0,
        n_contacts_soft: 0,
        barriers: None,
        rmsd_nm: 0.0,
        stacks: (0, 0),
        winding_defects: None,
        solve_s: 0.1,
        ramp: Vec::new(),
    };
    // The design files named where they are, and named elsewhere (found beside the run file).
    for dat in [fx.dat.clone(), std::path::PathBuf::from("/moved/away/fixture.dat")] {
        let rf = crate::runfile::RunFile {
            design: "fixture".into(),
            dat: dat.clone(),
            forces: fx.forces.clone(),
            txt: fx.txt.clone(),
            reference: None,
            flags: rnatwine_core::config::Flags::adopted(),
            assembly: None,
            roles: None,
            phase_held: None,
            start_at_minimum: None,
            pos: pos.clone(),
            pos_built: pos.clone(),
            summary: summary.clone(),
        };
        let path = fx.dir.join("other.rtrun");
        rf.save(&path).unwrap();
        let r = Reference::read(&path).unwrap();
        let Reference::Run(run) = &r else { panic!("{} read as {}", path.display(), r.describe()) };
        assert_eq!(run.pos.as_slice(), pos.as_slice(), "{}: exact", dat.display());
        assert_eq!(run.seq.iter().collect::<String>(), fx.sequence);
        assert_eq!(run.strands, vec![(0..k).collect::<Vec<_>>(), (k..n).collect()]);
        assert_eq!(run.copies, 1);
        assert_eq!((run.label.as_str(), run.design.as_str()), ("other.rtrun", "fixture"));
        assert!(r.describe().starts_with(&format!("run of fixture, {n} nucleotides in 2")));
        let seq: Vec<char> = fx.sequence.chars().collect();
        let model = Model { pos: &pos, seq: &seq, strands: &run.strands };
        let c = compare(&r, &model, ENCLOSE_DEFAULT).unwrap();
        assert_eq!(c.how, How::ByIndex);
        assert!(c.rmsd_ang.unwrap() < 1e-9, "{:?}", c.rmsd_ang);
    }
    // Neither where it names nor beside it: no sequence, until the open design of the same
    // name lends its own; a design of another name lends nothing.
    let files = crate::session::DesignFiles::discover(&fx.dat).unwrap();
    let away = rnatwine_fixture::scratch("experiment-runfile-away").join("lost.rtrun");
    std::fs::copy(fx.dir.join("other.rtrun"), &away).unwrap();
    let r = Reference::read(&away).unwrap();
    assert!(r.describe().ends_with("sequence not found"), "{}", r.describe());
    let mut renamed = files.clone();
    renamed.name = "another".into();
    let Reference::Run(run) = r.clone().for_design(&renamed) else { panic!("not a run") };
    assert!(!run.assumed && run.seq.iter().all(|&c| c == 'N'));
    let r = r.for_design(&files);
    let Reference::Run(run) = &r else { panic!("not a run") };
    assert!(run.assumed && run.strands.len() == 2, "{}", r.describe());
    assert_eq!(run.seq.iter().collect::<String>(), fx.sequence);
    assert!(r.describe().contains("taken by name"), "{}", r.describe());
    // Two copies: the topology's strands repeat.
    let two = design_strands(&files, 2 * n);
    assert_eq!(two.len(), 4);
    assert_eq!(two[2], (n..n + k).collect::<Vec<_>>());
    assert_eq!((design_copies(&files, 2 * n), design_copies(&files, 2 * n + 1)), (2, 1));
}
