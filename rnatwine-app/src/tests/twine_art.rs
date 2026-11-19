use super::*;

/// A small render of frame `frame`, from `x0` over one pitch.
fn small(frame: usize, x0: f32) -> Vec<u8> {
    let g = bar_segments(frame, BAR_FRAMES);
    let p = bar_pitch();
    render_ortho(&g, &SHADER_TWINE, 64, 56, 2.0 * p + x0, p, 1)
}

/// Pixels of `a` and `b` that differ: in coverage by more than half, and, where both are
/// covered, in colour by more than `tol` in a channel.
fn differ(a: &[u8], b: &[u8], tol: u8) -> (usize, usize) {
    let px = a.chunks(4).zip(b.chunks(4));
    let cover = px.clone().filter(|(p, q)| p[3].abs_diff(q[3]) > 128).count();
    let colour = px
        .filter(|(p, q)| p[3] > 200 && q[3] > 200)
        .filter(|(p, q)| (0..3).any(|k| p[k].abs_diff(q[k]) > tol))
        .count();
    (cover, colour)
}

/// Which pixels of [`small`]'s picture the strands' tube covers, the twine's relief aside.
fn tube(frame: usize, x0: f32) -> Vec<bool> {
    let g = bar_segments(frame, BAR_FRAMES);
    let p = bar_pitch();
    let (w, h) = (64, 56);
    let px = p / w as f32;
    let (left, top) = (2.0 * p + x0, 0.5 * h as f32 * px);
    let mut out = Vec::with_capacity(w * h);
    for y in 0..h {
        for x in 0..w {
            let o = [left + (x as f32 + 0.5) * px, top - (y as f32 + 0.5) * px, 10.0];
            out.push(g.iter().any(|s| hit_capsule(o, [0.0, 0.0, -1.0], s.a, s.b, s.r).is_some()));
        }
    }
    out
}

#[test]
fn turning_the_duplex_slides_its_tube_but_turns_its_twine() {
    let n = 64 * 56;
    let a = small(0, 0.0);
    let covered = a.chunks(4).filter(|p| p[3] > 200).count();
    assert!(covered > n / 3, "the strands fill the picture: {covered} of {n}");
    // A quarter turn about the axis is the helix moved a quarter pitch along it, one way: the
    // tube the twine lies on (its plies' relief, tied to the strands, does not slide).
    let q = bar_pitch() / 4.0;
    let turned = tube(6, 0.0);
    let apart = |b: Vec<bool>| turned.iter().zip(&b).filter(|(p, q)| p != q).count();
    let (k, best) = [q, -q]
        .into_iter()
        .map(|x| apart(tube(0, x)))
        .enumerate()
        .min_by_key(|x| x.1)
        .expect("two");
    assert!(best <= n / 200, "the turned tube is no slid one: {best} of {n} pixels");
    // But the twine on it is not the slid twine: it turned with the strands.
    let slid = small(0, if k == 0 { q } else { -q });
    let (_, colour) = differ(&small(6, 0.0), &slid, 12);
    assert!(colour > covered / 10, "the twine slid: only {colour} of {covered} pixels differ");
}

#[test]
fn the_turn_comes_round_to_its_first_frame() {
    let (cover, colour) = differ(&small(0, 0.0), &small(BAR_FRAMES, 0.0), 4);
    assert!(cover + colour <= 64 * 56 / 200, "{cover} + {colour} pixels differ after a turn");
}

#[test]
fn the_bar_draws_the_model_s_duplex_with_its_grooves() {
    // The strands are not opposite: a minor and a major groove, as the ideal A-form has.
    let h = HelixParams::default();
    assert!((h.delta.to_degrees() - 180.0).abs() > 45.0, "{h:?}");
    let g = bar_segments(0, BAR_FRAMES);
    assert!(!g.is_empty());
    // Every segment is on the model's helix radius, within the smoothing.
    let r = h.r_bb as f32;
    for s in &g {
        let rad = s.a[1].hypot(s.a[2]);
        assert!((rad - r).abs() < 0.05, "{rad} against {r}");
    }
}
