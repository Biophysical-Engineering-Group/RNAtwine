use super::*;

#[test]
fn the_image_is_the_view_times_the_scale_drawn_finer_within_the_device() {
    assert_eq!(sizes(800.0, 500.0, 2, 8192), ((1600, 1000), SUPERSAMPLE));
    assert_eq!(sizes(800.4, 499.6, 1, 8192), ((800, 500), SUPERSAMPLE));
    // Too large to draw finer: drawn at its size.
    assert_eq!(sizes(1500.0, 950.0, 4, 8192), ((6000, 3800), 1));
    // Wider than the device allows: shrunk to it, the view's shape kept.
    let ((w, h), ss) = sizes(3000.0, 1500.0, 4, 8192);
    assert_eq!((w, ss), (8192, 1));
    assert!((w as f32 / h as f32 - 2.0).abs() < 1e-3, "{w} x {h}");
    assert_eq!(sizes(0.0, 0.0, 2, 8192).0, (1, 1));
}

#[test]
fn filtering_down_averages_in_linear_light_and_keeps_coverage() {
    // One output pixel from a 2 x 2 block: two white, two black, all opaque.
    let px = |v: u8, a: u8| [v, v, v, a];
    let block: Vec<u8> = [px(255, 255), px(0, 255), px(0, 255), px(255, 255)].concat();
    let out = downsample(&block, 1, 1, 2);
    // Half the light, not half the code: sRGB 188, not 128.
    assert_eq!(out, vec![188, 188, 188, 255]);
    // Half covered over a transparent ground: the colour drawn, at half coverage.
    let edge: Vec<u8> = [px(255, 255), px(0, 0), px(255, 255), px(0, 0)].concat();
    assert_eq!(downsample(&edge, 1, 1, 2), vec![255, 255, 255, 128]);
    // Nothing drawn at all stays clear.
    assert_eq!(downsample(&[0; 16], 1, 1, 2), vec![0, 0, 0, 0]);
    // No supersampling: the pixels as they are.
    assert_eq!(downsample(&[10, 20, 30, 255], 1, 1, 1), vec![10, 20, 30, 255]);
}
