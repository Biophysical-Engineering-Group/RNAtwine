//! `scripts/bundle_macos.sh`, the one way the macOS app is built, run with `--help` and
//! `--dry-run`: its options are documented, its argument errors stop it before anything runs,
//! and a dry run prints every signing, notarization and install command while writing nothing.
//! Building, signing and notarizing for real need a Mac, Xcode's tools and an Apple account,
//! so they are not run here.

use std::path::PathBuf;
use std::process::{Command, Output};

fn script() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../scripts/bundle_macos.sh")
}

fn bundle(args: &[&str]) -> (Output, String) {
    let out = Command::new("bash").arg(script()).args(args).output().expect("bash runs");
    let text =
        format!("{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
    (out, text)
}

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("rnatwine-bundle-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

#[test]
fn help_documents_every_option() {
    let (out, text) = bundle(&["--help"]);
    assert!(out.status.success(), "{text}");
    for opt in [
        "--no-build",
        "--out DIR",
        "--install",
        "--install-dir DIR",
        "--yes",
        "--open",
        "--sign IDENTITY",
        "--dmg",
        "--notarize PROFILE",
        "--dry-run",
        "--help",
    ] {
        assert!(text.contains(opt), "--help does not document {opt}:\n{text}");
    }
}

#[test]
fn a_wrong_argument_stops_before_anything_runs() {
    for (args, says) in [
        (&["--bogus"][..], "unknown option: --bogus"),
        (&["--sign"][..], "--sign needs a value"),
        (&["--out"][..], "--out needs a value"),
        (&["--notarize", "profile"][..], "--notarize needs --sign"),
    ] {
        let (out, text) = bundle(args);
        assert_eq!(out.status.code(), Some(2), "{args:?}: {text}");
        assert!(text.contains(says), "{args:?}: {text}");
        assert!(!text.contains("==>"), "{args:?} started work: {text}");
    }
}

#[cfg(target_os = "macos")]
#[test]
fn a_dry_run_prints_every_signing_and_notarization_command_and_writes_nothing() {
    let (out_dir, apps) = (scratch("out"), scratch("apps"));
    let id = "Developer ID Application: Test Person (TEAM123456)";
    let (out, text) = bundle(&[
        "--dry-run",
        "--sign",
        id,
        "--dmg",
        "--notarize",
        "rnatwine-notary",
        "--out",
        out_dir.to_str().unwrap(),
        "--install-dir",
        apps.to_str().unwrap(),
        "--open",
    ]);
    assert!(out.status.success(), "{text}");
    let app = out_dir.join("RNAtwine.app");
    let signed = format!("codesign --force --options runtime --timestamp --sign \"{id}\"");
    for want in [
        format!("{signed} {}/Contents/MacOS/RNAtwine", app.display()),
        format!("{signed} {}\n", app.display()),
        format!("{signed} --identifier org.rnatwine.cli {}/rnatwine", out_dir.display()),
        "rsync -a --exclude \".*\"".to_string(),
        "/Contents/Resources/library/designs/".to_string(),
        "--keychain-profile rnatwine-notary --wait".to_string(),
        format!("xcrun stapler staple {}", app.display()),
        format!("spctl -a -vv {}", app.display()),
        "ln -s /Applications".to_string(),
        format!("hdiutil create -volname \"RNAtwine {}\"", env!("CARGO_PKG_VERSION")),
        format!("codesign --force --timestamp --sign \"{id}\" {}", out_dir.display()),
        format!("ditto {} {}/.RNAtwine.app.installing", app.display(), apps.display()),
        format!("open -R {}/RNAtwine.app", apps.display()),
    ] {
        assert!(text.contains(&want), "the dry run does not print {want:?}:\n{text}");
    }
    assert_eq!(text.matches("xcrun notarytool submit").count(), 2, "the zip and the image");
    assert!(!text.contains("--deep"), "no --deep signing:\n{text}");
    assert!(text.contains(&format!("App         {}", app.display())), "{text}");
    assert!(!out_dir.exists() && !apps.exists(), "a dry run writes nothing");
}

#[cfg(target_os = "macos")]
#[test]
fn the_default_is_an_ad_hoc_signature_and_the_summary_says_what_to_do_next() {
    let out_dir = scratch("adhoc");
    let (out, text) = bundle(&["--dry-run", "--no-build", "--out", out_dir.to_str().unwrap()]);
    assert!(out.status.success(), "{text}");
    assert!(text.contains("codesign --force --sign - "), "{text}");
    assert!(!text.contains("--options runtime") && !text.contains("notarytool"), "{text}");
    assert!(!text.contains("cargo build --release"), "--no-build builds nothing:\n{text}");
    for want in ["Next steps", "--no-build --out", "--install", "ln -sf", "~/.local/bin/rnatwine"] {
        assert!(text.contains(want), "the summary does not say {want:?}:\n{text}");
    }
    assert!(!out_dir.exists());
}
