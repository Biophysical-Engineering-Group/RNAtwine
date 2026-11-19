//! How the twine pictures are turned and how much of the bar is drawn.

use super::*;

#[test]
fn the_ring_turns_from_the_logo_and_comes_to_rest_on_it() {
    assert!((turn_at(TURN_S * 7.25) - 0.25).abs() < 1e-6);
    assert!((turn_at(-TURN_S * 0.25) - 0.75).abs() < 1e-6);
    // Still wanted: it turns, from the logo's frame.
    assert_eq!(ring_turn(0.0, None), Some(0.0));
    assert!((ring_turn(RING_TURN_S * 3.5, None).unwrap() - 0.5).abs() < 1e-6);
    // Let go 2.3 turns in: it runs on to the end of the third turn and rests.
    let ended = Some(RING_TURN_S * 2.3);
    assert!((ring_turn(RING_TURN_S * 2.9, ended).unwrap() - 0.9).abs() < 1e-5);
    assert_eq!(ring_turn(RING_TURN_S * 3.0, ended), None);
    // Let go at once, it still makes one turn.
    assert!(ring_turn(RING_TURN_S * 0.5, Some(0.0)).is_some());
    assert_eq!(ring_turn(RING_TURN_S, Some(0.0)), None);
}

#[test]
fn the_frames_of_the_ring_cover_one_turn_and_tile_their_picture() {
    assert_eq!(ring_frame(0.0), 0);
    assert_eq!(ring_frame(0.5), RING_FRAMES / 2);
    assert_eq!(ring_frame(0.999_999), RING_FRAMES - 1);
    assert_eq!(ring_frame(1.0), 0);
    let img = decode(RING_PNG);
    let rows = RING_FRAMES.div_ceil(RING_COLS);
    assert_eq!(img.size[0] * rows, img.size[1] * RING_COLS, "square frames");
    let last = ring_uv(RING_FRAMES - 1);
    assert!((last.max.x - 1.0).abs() < 1e-6 && (last.max.y - 1.0).abs() < 1e-6);
    assert_eq!(ring_uv(RING_COLS).min, egui::pos2(0.0, 1.0 / rows as f32));
    // The first frame is the logo: the same picture but for the two renders' sizes.
    let logo = decode(LOGO_PNG);
    let frame = img.size[0] / RING_COLS;
    let mean = |px: &dyn Fn(usize, usize) -> egui::Color32, n: usize| {
        let mut sum = [0.0f64; 4];
        for y in 0..n {
            for x in 0..n {
                let c = px(x, y).to_array();
                for k in 0..4 {
                    sum[k] += f64::from(c[k]);
                }
            }
        }
        sum.map(|s| s / (n * n) as f64)
    };
    let a = mean(&|x, y| img.pixels[y * img.size[0] + x], frame);
    let b = mean(&|x, y| logo.pixels[y * logo.size[0] + x], logo.size[0]);
    for k in 0..4 {
        assert!((a[k] - b[k]).abs() < 2.0, "channel {k}: {} against {}", a[k], b[k]);
    }
}

#[test]
fn the_gauge_runs_from_the_first_gradient_to_the_stop_in_decades() {
    assert_eq!(gauge(100.0, 100.0, 1e-3), 0.0);
    assert!((gauge(100.0, 1e-3, 1e-3) - 1.0).abs() < 1e-6);
    // 100 to 0.1 is three of the five decades to 0.001.
    assert!((gauge(100.0, 0.1, 1e-3) - 0.6).abs() < 1e-6);
    // Past either end it stays within 0 and 1, and a start at or under the stop reads 0.
    assert_eq!(gauge(100.0, 500.0, 1e-3), 0.0);
    assert_eq!(gauge(100.0, 1e-9, 1e-3), 1.0);
    assert_eq!(gauge(1e-4, 1e-5, 1e-3), 0.0);
    assert_eq!(gauge(100.0, 0.0, 1e-3), 0.0);
}

#[test]
fn the_bars_tip_is_at_the_fraction_and_shows_from_the_start() {
    assert_eq!(bar_tip(400.0, 0.5), 200.0);
    assert_eq!(bar_tip(400.0, 0.0), BAR_STUB);
    assert_eq!(bar_tip(400.0, 1.0), 400.0);
    assert_eq!(bar_tip(400.0, 7.0), 400.0);
    // A bar shorter than the stub is all tip.
    assert_eq!(bar_tip(30.0, 0.2), 30.0);
}

#[test]
fn the_bar_steps_through_its_frames_once_a_turn() {
    use crate::twine_art::BAR_FRAMES;
    assert_eq!(bar_frame_at(0.0), 0);
    assert_eq!(bar_frame_at(0.999_999), BAR_FRAMES - 1);
    assert_eq!(bar_frame_at(1.0), 0);
    assert_eq!(bar_frame_at(0.5), BAR_FRAMES / 2);
    assert_eq!(bar_frame_at(-0.25), bar_frame_at(0.75));
}

#[test]
fn the_bars_frames_are_strips_one_under_another() {
    use crate::twine_art::{BAR_FRAMES, BAR_H_PX, BAR_W};
    let bar = decode(BAR_PNG);
    assert_eq!(bar.size, [BAR_W, BAR_H_PX * BAR_FRAMES]);
}

#[test]
fn the_pictures_built_in_sit_on_any_ground_and_the_tile_repeats() {
    let logo = decode(LOGO_PNG);
    assert_eq!(logo.size[0], logo.size[1]);
    assert_eq!(logo.pixels[0].a(), 0, "the logo's corner is clear");
    let tile = decode(TILE_PNG);
    let [w, h] = tile.size;
    // Top and bottom rows are clear; the left and right columns match, so the tile repeats.
    assert!((0..w).all(|x| tile.pixels[x].a() == 0 && tile.pixels[(h - 1) * w + x].a() == 0));
    let apart: u32 = (0..h)
        .map(|y| {
            let (a, b) = (tile.pixels[y * w], tile.pixels[y * w + w - 1]);
            u32::from(a.a().abs_diff(b.a()))
        })
        .sum();
    assert!(apart / (h as u32) < 40, "mean edge alpha difference {}", apart / h as u32);
}

#[test]
fn the_app_icon_is_square_with_clear_corners_and_whole_pixels() {
    let icon = app_icon();
    assert_eq!(icon.width, icon.height);
    assert_eq!(icon.width % 4, 0);
    assert_eq!(icon.rgba.len(), (icon.width * icon.height * 4) as usize);
    assert_eq!(icon.rgba[3], 0, "the corner is clear: the icon is a rounded square");
    let mid = ((icon.height / 2 * icon.width + icon.width / 2) * 4 + 3) as usize;
    assert_eq!(icon.rgba[mid], 255);
}
