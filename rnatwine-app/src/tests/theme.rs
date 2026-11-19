use super::*;

/// WCAG relative luminance of an sRGB colour.
fn luminance(c: Color32) -> f64 {
    let lin = |b: u8| {
        let x = f64::from(b) / 255.0;
        if x <= 0.040_45 {
            x / 12.92
        } else {
            ((x + 0.055) / 1.055).powf(2.4)
        }
    };
    0.2126 * lin(c.r()) + 0.7152 * lin(c.g()) + 0.0722 * lin(c.b())
}

fn contrast(a: Color32, b: Color32) -> f64 {
    let (la, lb) = (luminance(a), luminance(b));
    (la.max(lb) + 0.05) / (la.min(lb) + 0.05)
}

#[test]
fn every_text_colour_meets_aa_on_every_ground_it_is_drawn_on() {
    for (name, p) in [("dark", &DARK), ("light", &LIGHT)] {
        let grounds = [("window", p.window), ("panel", p.panel), ("raised", p.raised)];
        let texts = [
            ("text", p.text),
            ("text_strong", p.text_strong),
            ("text_dim", p.text_dim),
            ("accent_text", p.accent_text),
            ("gold_text", p.gold_text),
            ("alert_text", p.alert_text),
        ];
        for (t, tc) in texts {
            for (g, gc) in grounds {
                let c = contrast(tc, gc);
                assert!(c >= 4.5, "{name}: {t} on {g} is {c:.2} to 1");
            }
        }
        for (t, tc, g, gc) in [
            ("on_accent", p.on_accent, "accent_fill", p.accent_fill),
            ("on_wood", p.on_wood, "wood_fill", p.wood_fill),
            ("on_accent", p.on_accent, "alert_fill", p.alert_fill),
        ] {
            let c = contrast(tc, gc);
            assert!(c >= 4.5, "{name}: {t} on {g} is {c:.2} to 1");
        }
    }
}

#[test]
fn the_wood_stays_pine_and_the_blue_stays_blue() {
    // Hue of the two fills in each mode, degrees: pine between orange and yellow-orange
    // (neither orange nor the yellow of gold), sapphire well short of violet.
    let hue = |c: Color32| {
        let (r, g, b) = (f64::from(c.r()), f64::from(c.g()), f64::from(c.b()));
        let (max, min) = (r.max(g).max(b), r.min(g).min(b));
        let h = if max == r {
            (g - b) / (max - min) % 6.0
        } else if max == g {
            (b - r) / (max - min) + 2.0
        } else {
            (r - g) / (max - min) + 4.0
        };
        (h * 60.0).rem_euclid(360.0)
    };
    for p in [&DARK, &LIGHT] {
        assert!((30.0..=42.0).contains(&hue(p.wood_fill)), "wood hue {}", hue(p.wood_fill));
        assert!((200.0..=225.0).contains(&hue(p.accent_fill)), "blue hue {}", hue(p.accent_fill));
    }
}

#[test]
fn the_installed_styles_draw_every_kind_of_text_readably() {
    // The colours egui itself picks from a style: plain, emphasised, faint and link text.
    let ctx = egui::Context::default();
    install(&ctx);
    for (theme, p) in [(egui::Theme::Dark, &DARK), (egui::Theme::Light, &LIGHT)] {
        let v = &ctx.style_of(theme).visuals;
        let drawn = [
            ("plain", v.text_color()),
            ("emphasised", v.strong_text_color()),
            ("link", v.hyperlink_color),
            ("warning", v.warn_fg_color),
            ("error", v.error_fg_color),
        ];
        for (kind, c) in drawn {
            let on = contrast(c, p.panel);
            assert!(on >= 4.5, "{theme:?}: {kind} text on the panel is {on:.2} to 1");
        }
        assert_eq!(v.panel_fill, p.panel);
    }
}

#[test]
fn the_default_view_light_is_the_light_the_view_has_always_had() {
    use crate::render::{Uniforms, LIGHT_DIR};
    let u = Uniforms::new(
        &rnatwine_run::math::Mat4::identity(),
        &rnatwine_run::math::Mat4::identity(),
        8.0,
        8.0,
    );
    for dark in [true, false] {
        let lit = ViewLight::default().apply(u, dark);
        assert_eq!(lit.params, lit_old(u, dark).params);
        let n = LIGHT_DIR.iter().map(|v| v * v).sum::<f32>().sqrt();
        for k in 0..3 {
            assert!((lit.light_dir[k] - LIGHT_DIR[k] / n).abs() < 1e-6, "{k}");
        }
    }
    fn lit_old(u: Uniforms, dark: bool) -> Uniforms {
        lit(u, for_dark(dark))
    }
    // Overhead light: straight down the view's y axis.
    let top = ViewLight { azimuth_deg: 90.0, elevation_deg: 0.0, ..ViewLight::default() };
    let d = top.dir();
    assert!(d[0].abs() < 1e-6 && (d[1] - 1.0).abs() < 1e-6 && d[2].abs() < 1e-6);
}

#[test]
fn a_table_too_wide_for_its_room_wraps_its_widest_columns_and_fits() {
    // Fits as it is: no bound.
    assert_eq!(column_bound(200.0, 10.0, &[50.0, 60.0]), f32::INFINITY);
    // 380 points of room: the two narrow columns keep their width, the wide one wraps.
    let b = column_bound(400.0, 10.0, &[100.0, 50.0, 300.0]);
    assert!((b - 230.0).abs() < 1e-4, "{b}");
    // Two wide columns share what the narrow one leaves, and the table fills its room.
    let widths = [280.0, 90.0, 300.0, 40.0];
    let b = column_bound(446.0, 8.0, &widths);
    let used: f32 = widths.iter().map(|w| w.min(b)).sum::<f32>() + 3.0 * 8.0;
    assert!((used - 446.0).abs() < 1e-3 && b > 90.0, "{b}: {used}");
    // No room at all: a bound of nothing, never a negative one.
    assert_eq!(column_bound(5.0, 10.0, &[50.0, 60.0]), 0.0);
}
