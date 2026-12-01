#!/bin/bash
#
# Build RNAtwine.app, a double-clickable macOS application, and the `rnatwine` command-line tool.
#
#   ./scripts/bundle_macos.sh              # build, then write bin/RNAtwine.app and bin/rnatwine
#   ./scripts/bundle_macos.sh --install    # ... and copy the app to /Applications
#   ./scripts/bundle_macos.sh --help       # every option
#
# The script checks the machine first (macOS, the Xcode command-line tools, Rust and its
# version) and says what to install when something is missing. At the end it prints the full
# paths of the app and the tool, their sizes, and what to do next.
#
# ---------------------------------------------------------------------------
# What a `.app` actually is, and why the bare binary is not one
# ---------------------------------------------------------------------------
#
# `cargo build --release` produces `target/release/rnatwine-app`, a Mach-O
# executable. Double-clicking that in Finder opens a Terminal window and runs
# it as a command — it gets no Dock icon, no application menu, and no
# activation policy, because those come from the BUNDLE, not the binary. macOS
# decides an executable is an application when it finds it at
# `Foo.app/Contents/MacOS/<CFBundleExecutable>` next to a valid
# `Contents/Info.plist`. This script builds exactly that layout:
#
#   RNAtwine.app/
#     Contents/
#       Info.plist              identity, version, minimum OS, high-DPI flag
#       PkgInfo                 the four-byte legacy type/creator record
#       MacOS/RNAtwine          the Mach-O binary, renamed from rnatwine-app
#       Resources/RNAtwine.icns the Dock and Finder icon
#       Resources/library/designs/
#                               the design library, so an installed copy has one
#
# An app copied to /Applications has no repository above it. On first launch it copies the
# library's designs to ~/Library/Application Support/RNAtwine/library/designs and opens
# there; the bundle itself is never written, since a signed bundle must stay as signed.
#
# ---------------------------------------------------------------------------
# Signing
# ---------------------------------------------------------------------------
#
# By default the bundle is ad-hoc signed (`codesign -s -`). That is NOT a Developer ID
# signature and it does not clear Gatekeeper for a downloaded app; it exists so that a
# LOCALLY built bundle launches without being killed for having an invalid signature, which
# is what happens on Apple silicon if a modified binary is left unsigned.
#
# `--sign "Developer ID Application: ..."` signs for distribution instead, with the hardened
# runtime and a secure timestamp, which notarization requires. Each executable inside the
# bundle is signed first and the bundle last, because the bundle's signature seals the
# signatures inside it. `codesign --deep` is not used: it signs nested code with the outer
# options whether they fit or not, and Apple advises against it. `--notarize` then sends the
# app and the tool to Apple's notary service and staples the ticket to the app, so Gatekeeper
# accepts it offline. The one-time setup (a Developer ID certificate and a notarytool
# keychain profile) is in docs/app.md, "Signing and notarizing"; no secret is kept here.

set -euo pipefail

APP_NAME="RNAtwine"
BUNDLE_ID="org.rnatwine.app"
CLI_ID="org.rnatwine.cli"
BIN_NAME="rnatwine-app"          # cargo's output name
MIN_MACOS="11.0"                 # arm64 floor; wgpu/Metal needs Big Sur or later

usage() {
  cat <<'USAGE'
Build RNAtwine.app and the rnatwine command-line tool on macOS.

usage: ./scripts/bundle_macos.sh [options]

With no options it builds in release mode and writes, at the repository root,
  bin/RNAtwine.app   the app, ad-hoc signed, with the design library inside
  bin/rnatwine       the command-line tool
then prints their full paths, their sizes and what to do next.

Building
  --no-build            assemble from the binaries cargo built last time
  --out DIR             write the app and the tool to DIR instead of bin/

Installing
  --install             copy the app to /Applications, or to ~/Applications when
                        /Applications is not writable; asks before replacing an
                        RNAtwine.app already there
  --install-dir DIR     install into DIR instead
  --yes                 replace an installed RNAtwine.app without asking
  --open                show the app (the installed copy, with --install) in Finder

Distributing (needs an Apple Developer account; see docs/app.md, "Signing and notarizing")
  --sign IDENTITY       sign with a Developer ID Application certificate, with the
                        hardened runtime and a secure timestamp, instead of ad hoc,
                        e.g. --sign "Developer ID Application: Jane Doe (AB12CD34EF)"
  --dmg                 also make RNAtwine-<version>.dmg with an Applications
                        shortcut, signed when --sign is given
  --notarize PROFILE    send the app, the tool and the disk image to Apple's notary
                        service with the notarytool keychain profile PROFILE, wait
                        for the verdict, staple the tickets and check them with
                        spctl; needs --sign
  --dry-run             print every command that would build, copy, sign, notarize
                        or install, without running any of them

  -h, --help            this text
USAGE
}

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
out_dir="$repo_root/bin"
# Cargo's output directory: `target/` unless CARGO_TARGET_DIR says otherwise.
target_dir="${CARGO_TARGET_DIR:-$repo_root/target}"
do_build=1
do_install=0
install_dir=""
assume_yes=0
do_open=0
identity=""
make_dmg=0
profile=""
dry_run=0
out_given=""

need_value() {
  if [ $# -lt 2 ] || [ -z "$2" ]; then
    echo "$1 needs a value (see --help)" >&2
    exit 2
  fi
}

while [ $# -gt 0 ]; do
  case "$1" in
    --no-build) do_build=0; shift ;;
    --out) need_value "$@"; out_dir="$2"; out_given="$2"; shift 2 ;;
    --install) do_install=1; shift ;;
    --install-dir) need_value "$@"; install_dir="$2"; do_install=1; shift 2 ;;
    --yes|-y) assume_yes=1; shift ;;
    --open) do_open=1; shift ;;
    --sign) need_value "$@"; identity="$2"; shift 2 ;;
    --dmg) make_dmg=1; shift ;;
    --notarize) need_value "$@"; profile="$2"; shift 2 ;;
    --dry-run) dry_run=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "unknown option: $1 (see --help)" >&2; exit 2 ;;
  esac
done

# Apple notarizes only code signed with a Developer ID, the hardened runtime and a timestamp.
if [ -n "$profile" ] && [ -z "$identity" ]; then
  echo "--notarize needs --sign \"Developer ID Application: ...\": Apple notarizes only" >&2
  echo "Developer ID signed code (see docs/app.md, \"Signing and notarizing\")." >&2
  exit 2
fi

# Absolute paths, so the summary can be pasted from anywhere.
abs() { case "$1" in /*) echo "$1" ;; *) echo "$PWD/$1" ;; esac; }
out_dir="$(abs "$out_dir")"
[ -z "$install_dir" ] || install_dir="$(abs "$install_dir")"

# ---------------------------------------------------------------------------
# Running, or with --dry-run printing, a command
# ---------------------------------------------------------------------------
# Every command that changes something goes through `run`, so --dry-run shows all of them.
show() {
  local line="" a
  for a in "$@"; do
    case "$a" in
      ""|*[!A-Za-z0-9_./:=@%+,~-]*) line="$line \"$a\"" ;;
      *) line="$line $a" ;;
    esac
  done
  echo "  +$line"
}
run() {
  if [ "$dry_run" -eq 1 ]; then show "$@"; else "$@"; fi
}
step() { echo "==> $*"; }

# The temporary folders below are removed however the script ends.
tmp_icon=""
stage=""
dstage=""
cleanup() {
  local d
  for d in "$tmp_icon" "$stage" "$dstage"; do
    if [ -n "$d" ] && [ -d "$d" ]; then rm -rf "$d"; fi
  done
}
trap cleanup EXIT

# ---------------------------------------------------------------------------
# 0. Preflight
# ---------------------------------------------------------------------------
# Each check names what is missing and the command that installs it. A dry run reports a
# failed check and carries on, so the rest of the plan is still shown.
stop() {
  echo >&2
  local l
  for l in "$@"; do echo "!! $l" >&2; done
  if [ "$dry_run" -eq 1 ]; then
    echo "!! (dry run: carrying on)" >&2
  else
    exit 1
  fi
}

step "checking this machine"
if [ "$(uname -s)" != "Darwin" ]; then
  stop "RNAtwine.app is a macOS application, and this machine runs $(uname -s)." \
       "Build the command-line tool alone with: cargo build --release -p rnatwine-cli"
fi
if ! xcode-select -p >/dev/null 2>&1; then
  stop "The Xcode command-line tools are not installed. They hold the linker cargo uses" \
       "and the signing tools. Install them with:" \
       "    xcode-select --install" \
       "then run this script again."
fi
if [ "$do_build" -eq 1 ]; then
  if ! command -v cargo >/dev/null 2>&1; then
    if [ -x "$HOME/.cargo/bin/cargo" ]; then
      stop "Rust is installed, but this Terminal window does not see it yet. Run:" \
           "    source \"\$HOME/.cargo/env\"" \
           "then run this script again (a new Terminal window works too)."
    else
      stop "Rust (cargo) is not installed. Install it with:" \
           "    curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh" \
           "then, in this Terminal window:" \
           "    source \"\$HOME/.cargo/env\"" \
           "and run this script again."
    fi
  else
    # The floor is the workspace's `rust-version`, read rather than copied here.
    need="$(sed -n 's/^rust-version = "\(.*\)"/\1/p' "$repo_root/Cargo.toml" | head -1)"
    have="$( (cd "$repo_root" && rustc --version) 2>/dev/null | awk '{print $2}')"
    vnum() { echo "$1" | awk -F. '{printf "%d%04d%04d\n", $1, $2, $3}'; }
    if [ -n "$need" ] && [ -n "$have" ] && [ "$(vnum "$have")" -lt "$(vnum "$need")" ]; then
      stop "Rust $have is older than the $need this code needs. Update it with:" \
           "    rustup update stable"
    fi
    echo "    rustc ${have:-unknown} (needs ${need:-any})"
  fi
fi

# The version is read from the workspace manifest rather than duplicated here,
# so `CFBundleShortVersionString` cannot drift from the crate version.
version="$(sed -n 's/^version = "\(.*\)"/\1/p' "$repo_root/Cargo.toml" | head -1)"
[ -n "$version" ] || { echo "could not read version from Cargo.toml" >&2; exit 1; }

app="$out_dir/$APP_NAME.app"
contents="$app/Contents"
cli_out="$out_dir/rnatwine"

if [ "$dry_run" -eq 1 ]; then
  step "dry run: nothing below is run; each command that would be is printed"
fi
step "$APP_NAME $version -> $app"

# ---------------------------------------------------------------------------
# 1. Build
# ---------------------------------------------------------------------------
# The commit a relax into a map names in the records it writes (`maprelax::program_line`), read
# from the checkout when it is one and not given.
export RNATWINE_COMMIT="${RNATWINE_COMMIT:-$(git -C "$repo_root" rev-parse --short=12 HEAD 2>/dev/null || true)}"

if [ "$do_build" -eq 1 ]; then
  step "cargo build --release -p rnatwine-app -p rnatwine-cli (a few minutes the first time)"
  ( cd "$repo_root" && run cargo build --release -p rnatwine-app -p rnatwine-cli )
fi

binary="$target_dir/release/$BIN_NAME"
cli="$target_dir/release/rnatwine"
if [ "$dry_run" -eq 0 ] && [ ! -f "$binary" ]; then
  echo "no binary at $binary — run without --no-build" >&2
  exit 1
fi

# ---------------------------------------------------------------------------
# 2. Layout
# ---------------------------------------------------------------------------
step "layout"
run rm -rf "$app"
run mkdir -p "$contents/MacOS" "$contents/Resources/library"
run cp "$binary" "$contents/MacOS/$APP_NAME"
run chmod +x "$contents/MacOS/$APP_NAME"

# The design library travels inside the bundle, read-only; the app copies it out on first
# launch. Hidden entries are left behind: they are scratch (an older build's Edit step kept
# its working copies in `.rnatwine-adjust/` beside a design) or Finder's `.DS_Store`.
step "design library"
run rsync -a --exclude '.*' "$repo_root/library/designs/" "$contents/Resources/library/designs/"

# ---------------------------------------------------------------------------
# 3. Icon
# ---------------------------------------------------------------------------
# Two paths, in preference order.
#
# 1. `iconutil -c icns` over an .iconset built with `sips`. Both ship with
#    macOS, so this needs nothing but the OS.
# 2. The pre-built `assets/RNAtwine.icns`, checked into the repo.
#
# The fallback is not belt-and-braces: `iconutil` FAILS on some machines,
# including the one this port was developed on, where it rejects any input —
# including a canonical ten-member iconset of solid-colour PNGs at exactly the
# required sizes — with "Invalid Iconset". That is the tool, not the iconset.
# `scripts/make_icns.py` writes the same container directly and its output is
# checked in, so a bundle built on such a machine still gets a real icon
# instead of the generic one. Regenerate with:
#
#     python3 scripts/make_icns.py        # after changing assets/icon_1024.png
master="$repo_root/assets/icon_1024.png"
prebuilt="$repo_root/assets/$APP_NAME.icns"
icon_dst="$contents/Resources/$APP_NAME.icns"
step "icon"
if [ "$dry_run" -eq 1 ]; then
  echo "  (from assets/icon_1024.png with sips and iconutil, else assets/$APP_NAME.icns)"
else
  icon_done=0
  if [ -f "$master" ]; then
    tmp_icon="$(mktemp -d "${TMPDIR:-/tmp}/rnatwine-icon.XXXXXX")"
    iconset="$tmp_icon/$APP_NAME.iconset"
    mkdir -p "$iconset"
    for sz in 16 32 128 256 512; do
      sips -z $sz $sz "$master" --out "$iconset/icon_${sz}x${sz}.png" >/dev/null 2>&1 || true
      sips -z $((sz*2)) $((sz*2)) "$master" --out "$iconset/icon_${sz}x${sz}@2x.png" >/dev/null 2>&1 || true
    done
    if iconutil -c icns "$iconset" -o "$icon_dst" 2>/dev/null; then
      echo "    built with iconutil"
      icon_done=1
    fi
    rm -rf "$tmp_icon"
  fi
  if [ "$icon_done" -eq 0 ] && [ -f "$prebuilt" ]; then
    cp "$prebuilt" "$icon_dst"
    echo "    iconutil unavailable or failed; used the checked-in assets/$APP_NAME.icns"
    icon_done=1
  fi
  if [ "$icon_done" -eq 0 ]; then
    echo "!! no icon produced — the bundle will show the generic application icon" >&2
  fi
fi

# ---------------------------------------------------------------------------
# 4. Info.plist
# ---------------------------------------------------------------------------
# NSHighResolutionCapable is load-bearing for this app specifically: without it
# macOS runs the window through the 2x magnifier and the wgpu surface renders
# at half resolution on a Retina display, which looks like a blurry viewer
# rather than a scaling flag.
#
# No CFBundleDocumentTypes: Finder would then offer RNAtwine for a `.rtrun`, but the windowing
# stack (winit 0.30 under eframe 0.36) gives the app no way to receive the file Finder hands
# over at launch, so the app would open and show nothing. Open... reads run files instead.
step "Info.plist"
write_plist() {
cat > "$contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
	<key>CFBundleDevelopmentRegion</key>
	<string>en</string>
	<key>CFBundleExecutable</key>
	<string>$APP_NAME</string>
	<key>CFBundleIconFile</key>
	<string>$APP_NAME</string>
	<key>CFBundleIdentifier</key>
	<string>$BUNDLE_ID</string>
	<key>CFBundleInfoDictionaryVersion</key>
	<string>6.0</string>
	<key>CFBundleName</key>
	<string>$APP_NAME</string>
	<key>CFBundleDisplayName</key>
	<string>$APP_NAME</string>
	<key>CFBundlePackageType</key>
	<string>APPL</string>
	<key>CFBundleShortVersionString</key>
	<string>$version</string>
	<key>CFBundleVersion</key>
	<string>$version</string>
	<key>CFBundleSignature</key>
	<string>????</string>
	<key>LSMinimumSystemVersion</key>
	<string>$MIN_MACOS</string>
	<key>LSApplicationCategoryType</key>
	<string>public.app-category.education</string>
	<key>NSHighResolutionCapable</key>
	<true/>
	<key>NSSupportsAutomaticGraphicsSwitching</key>
	<true/>
	<key>NSHumanReadableCopyright</key>
	<string>Elastic relaxation of RNA origami designs. MIT licensed.</string>
</dict>
</plist>
PLIST
# The legacy type/creator record. Four bytes plus four, no newline. Finder no
# longer requires it, but its absence is a common cause of a bundle being
# treated as a plain folder by older tooling.
printf 'APPL????' > "$contents/PkgInfo"
}
if [ "$dry_run" -eq 1 ]; then
  echo "  (write $contents/Info.plist and PkgInfo)"
else
  write_plist
fi

# The command-line tool beside the app.
if [ "$dry_run" -eq 1 ] || [ -f "$cli" ]; then
  run cp "$cli" "$cli_out"
  run chmod +x "$cli_out"
  have_cli=1
else
  echo "!! no CLI at $cli — run without --no-build to build it" >&2
  have_cli=0
fi

# ---------------------------------------------------------------------------
# 5. Sign
# ---------------------------------------------------------------------------
# sign [codesign options] PATH: with the Developer ID, the hardened runtime and a timestamp
# when --sign gave one, else ad hoc.
sign() {
  if [ -n "$identity" ]; then
    run codesign --force --options runtime --timestamp --sign "$identity" "$@"
  else
    run codesign --force --sign - "$@"
  fi
}

if [ -n "$identity" ]; then
  step "sign with $identity"
else
  step "ad-hoc codesign"
fi
# Extended attributes (Finder info, resource forks) left on any file make codesign refuse.
run xattr -cr "$app"
# Every Mach-O file inside the bundle first, then the bundle, whose signature seals them.
if [ "$dry_run" -eq 1 ]; then
  inner="$contents/MacOS/$APP_NAME"
else
  inner="$(find "$contents" -type f -perm -u+x -print | while IFS= read -r f; do
    if file -b "$f" | grep -q 'Mach-O'; then echo "$f"; fi
  done)"
fi
while IFS= read -r f; do
  if [ -n "$f" ]; then sign "$f"; fi
done <<EOF
$inner
EOF
sign "$app"
if [ "$have_cli" -eq 1 ]; then
  sign --identifier "$CLI_ID" "$cli_out"
fi

# ---------------------------------------------------------------------------
# 6. Verify the structure
# ---------------------------------------------------------------------------
# Every check below is mechanical and runs on every build, so a bundle that
# assembles wrongly fails here rather than at the user's double-click.
step "verify"
run plutil -lint "$contents/Info.plist"
run codesign --verify --strict --verbose=2 "$app"
if [ "$dry_run" -eq 0 ]; then
  codesign -dv "$app" 2>&1 | sed 's/^/    /'
  file "$contents/MacOS/$APP_NAME" | sed 's/^/    /'
  echo "    designs in the bundle: $(find "$contents/Resources/library/designs" -mindepth 1 -maxdepth 1 | wc -l | tr -d ' ')"
fi

# ---------------------------------------------------------------------------
# 7. Notarize the app and the tool
# ---------------------------------------------------------------------------
# notarytool takes a zip, a disk image or an installer package. The app and the tool go in
# one zip, so one submission covers both. The ticket is stapled to the app so Gatekeeper
# accepts it offline; a bare executable cannot carry a ticket, so Gatekeeper looks the tool's
# up online the first time it runs.
notarize() {
  local what="$1"
  if [ "$dry_run" -eq 1 ]; then
    show xcrun notarytool submit "$what" --keychain-profile "$profile" --wait
    return
  fi
  local log status id
  set +e
  log="$(xcrun notarytool submit "$what" --keychain-profile "$profile" --wait 2>&1)"
  status=$?
  set -e
  echo "$log" | sed 's/^/    /'
  if [ "$status" -ne 0 ] || ! echo "$log" | grep -q 'status: Accepted'; then
    id="$(echo "$log" | awk '/^ *id:/ {print $2; exit}')"
    echo "!! Apple did not accept $what. Its log says why:" >&2
    echo "    xcrun notarytool log ${id:-<submission id>} --keychain-profile \"$profile\"" >&2
    exit 1
  fi
}

if [ -n "$profile" ]; then
  step "notarize (Apple's service usually answers within minutes)"
  if [ "$dry_run" -eq 1 ]; then
    stage="${TMPDIR:-/tmp}/rnatwine-notarize.XXXXXX"
  else
    stage="$(mktemp -d "${TMPDIR:-/tmp}/rnatwine-notarize.XXXXXX")"
  fi
  zip="$out_dir/$APP_NAME-$version-notarize.zip"
  run ditto "$app" "$stage/$APP_NAME.app"
  if [ "$have_cli" -eq 1 ]; then
    run cp "$cli_out" "$stage/rnatwine"
  fi
  run ditto -c -k "$stage" "$zip"
  notarize "$zip"
  run xcrun stapler staple "$app"
  run xcrun stapler validate "$app"
  run spctl -a -vv "$app"
  if [ "$have_cli" -eq 1 ]; then
    run spctl -a -vv -t open --context context:primary-signature "$cli_out"
  fi
  run rm -rf "$stage" "$zip"
fi

# ---------------------------------------------------------------------------
# 8. Disk image
# ---------------------------------------------------------------------------
# The usual way a Mac app is handed out: a window holding the app and a shortcut to
# /Applications to drag it onto. Made after the app's ticket is stapled, so the copy inside
# carries it.
dmg=""
if [ "$make_dmg" -eq 1 ]; then
  step "disk image"
  dmg="$out_dir/$APP_NAME-$version.dmg"
  if [ "$dry_run" -eq 1 ]; then
    dstage="${TMPDIR:-/tmp}/rnatwine-dmg.XXXXXX"
  else
    dstage="$(mktemp -d "${TMPDIR:-/tmp}/rnatwine-dmg.XXXXXX")"
  fi
  run ditto "$app" "$dstage/$APP_NAME.app"
  run ln -s /Applications "$dstage/Applications"
  run rm -f "$dmg"
  if ! run hdiutil create -volname "$APP_NAME $version" -srcfolder "$dstage" -ov -format UDZO "$dmg"; then
    echo "!! hdiutil could not make the disk image; the app itself is built at $app" >&2
    exit 1
  fi
  run rm -rf "$dstage"
  if [ -n "$identity" ]; then
    run codesign --force --timestamp --sign "$identity" "$dmg"
  fi
  if [ -n "$profile" ]; then
    notarize "$dmg"
    run xcrun stapler staple "$dmg"
    run spctl -a -vv -t open --context context:primary-signature "$dmg"
  fi
fi

# ---------------------------------------------------------------------------
# 9. Install
# ---------------------------------------------------------------------------
# /Applications when this account may write there (an administrator's may), else the
# account's own ~/Applications, which Launchpad and Spotlight also search. An older
# RNAtwine.app there is replaced only when the user says so. The copy goes in under a
# temporary name first, so a failed copy leaves the old app as it was.
installed=""
if [ "$do_install" -eq 1 ]; then
  if [ -z "$install_dir" ]; then
    if [ -w /Applications ]; then install_dir="/Applications"; else install_dir="$HOME/Applications"; fi
  fi
  target="$install_dir/$APP_NAME.app"
  step "install -> $target"
  replace=1
  if [ -e "$target" ]; then
    old="$(/usr/libexec/PlistBuddy -c 'Print :CFBundleShortVersionString' "$target/Contents/Info.plist" 2>/dev/null || echo unknown)"
    if [ "$assume_yes" -eq 1 ]; then
      echo "    replacing $target (version $old)"
    elif [ "$dry_run" -eq 1 ]; then
      echo "  (would ask: replace $target, version $old, with version $version? --yes skips the question)"
    elif [ -t 0 ]; then
      printf 'Replace %s (version %s) with version %s? [y/N] ' "$target" "$old" "$version"
      read -r answer || answer=""
      case "$answer" in
        y|Y|yes|YES|Yes) ;;
        *) replace=0; echo "    left $target as it was" ;;
      esac
    else
      echo "!! $target exists (version $old); run again with --yes to replace it" >&2
      exit 1
    fi
  fi
  if [ "$replace" -eq 1 ]; then
    incoming="$install_dir/.$APP_NAME.app.installing"
    run mkdir -p "$install_dir"
    run rm -rf "$incoming"
    run ditto "$app" "$incoming"
    if [ -e "$target" ]; then
      run rm -rf "$target"
    fi
    run mv "$incoming" "$target"
    installed="$target"
  fi
fi

if [ "$do_open" -eq 1 ]; then
  run open -R "${installed:-$app}"
fi

# ---------------------------------------------------------------------------
# 10. Where everything is, and what to do next
# ---------------------------------------------------------------------------
size_of() {
  if [ -e "$1" ]; then du -sh "$1" | cut -f1 | tr -d ' '; else echo "not written"; fi
}
bar="=============================================================================="
echo
echo "$bar"
if [ "$dry_run" -eq 1 ]; then
  echo "  Dry run: nothing was built, signed or installed. A real run writes:"
else
  echo "  RNAtwine $version is built."
fi
echo
printf '  %-11s %s  (%s)\n' "App" "$app" "$(size_of "$app")"
if [ "$have_cli" -eq 1 ]; then
  printf '  %-11s %s  (%s)\n' "CLI" "$cli_out" "$(size_of "$cli_out")"
fi
if [ -n "$dmg" ]; then
  printf '  %-11s %s  (%s)\n' "Disk image" "$dmg" "$(size_of "$dmg")"
fi
if [ -n "$installed" ]; then
  printf '  %-11s %s\n' "Installed" "$installed"
fi
if [ -n "$identity" ]; then
  notarized=""
  if [ -n "$profile" ]; then notarized=", notarized"; fi
  printf '  %-11s %s%s\n' "Signed" "$identity" "$notarized"
else
  printf '  %-11s %s\n' "Signed" "ad hoc: opens on this Mac without a dialog, since nothing downloaded it"
fi
echo
echo "  Next steps"
echo "    Open the app:"
echo "        open \"${installed:-$app}\""
if [ -z "$installed" ]; then
  echo "    Install it in /Applications (or ~/Applications):"
  if [ -n "$out_given" ]; then
    echo "        ./scripts/bundle_macos.sh --no-build --out \"$out_dir\" --install"
  else
    echo "        ./scripts/bundle_macos.sh --no-build --install"
  fi
fi
if [ "$have_cli" -eq 1 ]; then
  echo "    Put the command-line tool on your PATH:"
  echo "        mkdir -p ~/.local/bin && ln -sf \"$cli_out\" ~/.local/bin/rnatwine"
  case ":$PATH:" in
    *":$HOME/.local/bin:"*) ;;
    *)
      echo "      ~/.local/bin is not on your PATH yet; add this line to ~/.zshrc, then open a new"
      echo "      Terminal window:"
      echo "        export PATH=\"\$HOME/.local/bin:\$PATH\""
      ;;
  esac
  echo "      then check with: rnatwine --version"
fi
echo "    The app keeps its library copy and preferences in"
echo "        ~/Library/Application Support/RNAtwine/"
echo "$bar"
