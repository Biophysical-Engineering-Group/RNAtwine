use super::*;
use rnatwine_run::camera::{Bounds, Camera};

fn uniforms_for(cam: &Camera, r: f32, w: u32, h: u32) -> Uniforms {
    Uniforms::new(&cam.view(), &cam.projection(w as f32 / h as f32, r), w as f32, h as f32)
}

#[test]
fn a_single_sphere_renders_centred_and_round() {
    let data = DrawData {
        twines: Vec::new(),
        spheres: vec![SphereInstance {
            centre: [0.0, 0.0, 0.0],
            radius: 1.0,
            colour: [1.0, 1.0, 1.0],
            id: 0,
        }],
        cylinders: vec![],
    };
    let b = Bounds { min: [-1.0; 3], max: [1.0; 3] };
    let cam = Camera::framing(&b, 0.8);
    let img = render(&data, &uniforms_for(&cam, b.radius(), 128, 128), 128, 128, [0.0; 3]);
    let bounds = img.ink_bounds([0, 0, 0], 8).expect("nothing drawn");
    let (x0, y0, x1, y1) = bounds;
    // Round: the ink bounding box must be square to within a pixel.
    assert!(((x1 - x0) as i32 - (y1 - y0) as i32).abs() <= 2, "{bounds:?}");
    // Centred: its midpoint is the image centre.
    assert!((((x0 + x1) / 2) as i32 - 64).abs() <= 2, "{bounds:?}");
    assert!((((y0 + y1) / 2) as i32 - 64).abs() <= 2, "{bounds:?}");
}

#[test]
fn a_nearer_sphere_occludes_a_farther_one() {
    // Depth ordering is the property that makes the picture readable, and it
    // is independent of draw order — the far sphere is submitted second.
    let data = DrawData {
        twines: Vec::new(),
        spheres: vec![
            SphereInstance { centre: [0.0, 0.0, 2.0], radius: 1.0, colour: [1.0, 0.0, 0.0], id: 0 },
            SphereInstance {
                centre: [0.0, 0.0, -2.0],
                radius: 1.0,
                colour: [0.0, 1.0, 0.0],
                id: 1,
            },
        ],
        cylinders: vec![],
    };
    let b = Bounds { min: [-1.0, -1.0, -3.0], max: [1.0, 1.0, 3.0] };
    let cam = Camera::framing(&b, 0.8);
    let img = render(&data, &uniforms_for(&cam, b.radius(), 96, 96), 96, 96, [0.0; 3]);
    let centre = ((48 * 96 + 48) * 4) as usize;
    let px = &img.rgba[centre..centre + 3];
    assert!(px[0] > px[1], "the near (red) sphere did not occlude the far one: {px:?}");
}

#[test]
fn a_cylinder_renders_as_a_bar_along_its_axis() {
    let data = DrawData {
        twines: Vec::new(),
        spheres: vec![],
        cylinders: vec![CylinderInstance {
            a: [-3.0, 0.0, 0.0],
            radius: 0.2,
            b: [3.0, 0.0, 0.0],
            _pad: 0.0,
            colour_a: [1.0, 1.0, 1.0],
            id_a: 0,
            colour_b: [1.0, 1.0, 1.0],
            id_b: 1,
        }],
    };
    let b = Bounds { min: [-3.0, -0.2, -0.2], max: [3.0, 0.2, 0.2] };
    let cam = Camera::framing(&b, 0.8);
    let img = render(&data, &uniforms_for(&cam, b.radius(), 200, 200), 200, 200, [0.0; 3]);
    let (x0, y0, x1, y1) = img.ink_bounds([0, 0, 0], 8).expect("nothing drawn");
    // Much wider than tall: a 6 x 0.4 bar seen face-on.
    assert!((x1 - x0) > 5 * (y1 - y0), "not a bar: {:?}", (x0, y0, x1, y1));
}

#[test]
fn the_colour_gradient_runs_along_the_bond() {
    // Endpoint colours are interpolated along the bond; this asserts that
    // the gradient actually varies.
    let data = DrawData {
        twines: Vec::new(),
        spheres: vec![],
        cylinders: vec![CylinderInstance {
            a: [-3.0, 0.0, 0.0],
            radius: 0.4,
            b: [3.0, 0.0, 0.0],
            _pad: 0.0,
            colour_a: [1.0, 0.0, 0.0],
            id_a: 0,
            colour_b: [0.0, 0.0, 1.0],
            id_b: 1,
        }],
    };
    let b = Bounds { min: [-3.0, -0.4, -0.4], max: [3.0, 0.4, 0.4] };
    let cam = Camera::framing(&b, 0.8);
    let img = render(&data, &uniforms_for(&cam, b.radius(), 200, 200), 200, 200, [0.0; 3]);
    let at = |x: u32| {
        let i = ((100 * 200 + x) * 4) as usize;
        [img.rgba[i], img.rgba[i + 1], img.rgba[i + 2]]
    };
    let (l, r) = (at(60), at(140));
    assert!(l[0] > l[2], "left end should be red-dominant: {l:?}");
    assert!(r[2] > r[0], "right end should be blue-dominant: {r:?}");
}

#[test]
fn the_ground_is_written_as_given_as_the_window_stores_it() {
    let img = render(
        &DrawData::default(),
        &Uniforms::new(&Mat4::identity(), &Mat4::identity(), 8.0, 8.0),
        8,
        8,
        [0.5, 0.25, 1.0],
    );
    assert_eq!(&img.rgba[..4], &[128, 64, 255, 255]);
}

#[test]
fn an_empty_scene_renders_pure_background() {
    let img = render(
        &DrawData::default(),
        &Uniforms::new(&Mat4::identity(), &Mat4::identity(), 32.0, 32.0),
        32,
        32,
        [0.0; 3],
    );
    assert_eq!(img.ink_fraction([0, 0, 0], 2), 0.0);
}

#[test]
fn a_transparent_ground_is_clear_off_the_model_and_the_opaque_one_is_unchanged() {
    let data = DrawData {
        twines: Vec::new(),
        spheres: vec![SphereInstance {
            centre: [0.0; 3],
            radius: 1.0,
            colour: [0.8, 0.4, 0.2],
            id: 0,
        }],
        cylinders: vec![],
    };
    let b = Bounds { min: [-1.0; 3], max: [1.0; 3] };
    let cam = Camera::framing(&b, 0.8);
    let u = uniforms_for(&cam, b.radius(), 96, 64);
    let ground = [0.1, 0.2, 0.3];
    // The opaque ground through either entry point is the same picture.
    let opaque = render(&data, &u, 96, 64, ground);
    assert!(opaque.rgba == render_with(&data, &u, (96, 64), ground, SUPERSAMPLE, false).rgba);
    assert!(opaque.rgba.as_chunks::<4>().0.iter().all(|p| p[3] == 255));
    let clear = render_with(&data, &u, (96, 64), ground, 3, true);
    let px = |x: usize, y: usize| clear.rgba.as_chunks::<4>().0[y * 96 + x];
    assert_eq!(px(0, 0), [0, 0, 0, 0], "a corner is clear");
    let centre = px(48, 32);
    assert_eq!(centre[3], 255, "the model is opaque");
    // An edge pixel is partly covered, and its color is the model's, not mixed with the ground.
    let edge = clear.rgba.as_chunks::<4>().0.iter().find(|p| p[3] > 0 && p[3] < 255);
    let edge = edge.expect("no partly covered pixel at the edge");
    assert!(edge[0] > edge[2], "the edge took the ground's blue: {edge:?}");
}
