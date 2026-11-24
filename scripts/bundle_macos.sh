#!/bin/bash
#
# Build RNAtwine.app — a double-clickable macOS application bundle.
#
#   ./scripts/bundle_macos.sh              # build --release, then assemble
#   ./scripts/bundle_macos.sh --no-build   # assemble from existing binaries
#   ./scripts/bundle_macos.sh --out DIR    # put the bundle and CLI somewhere else
#
# The results are `bin/RNAtwine.app` and the command-line tool `bin/rnatwine`, at the
# repository root (cargo's own build output stays in `target/`). Double-click the app; it
# opens on the repository's `library/designs/`. A copy dragged to /Applications works too,
# but no longer finds the library by itself.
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
#
# ---------------------------------------------------------------------------
# Signing
# ---------------------------------------------------------------------------
#
# The bundle is ad-hoc signed (`codesign -s -`). That is NOT a Developer ID
# signature and it does not clear Gatekeeper for a downloaded app; it exists so
# that a LOCALLY built bundle launches without being killed for having an
# invalid signature, which is what happens on Apple silicon if a modified
# binary is left unsigned. See README.md, "Running it", for what the user sees
# on first open.

set -euo pipefail

APP_NAME="RNAtwine"
BUNDLE_ID="org.rnatwine.app"
BIN_NAME="rnatwine-app"          # cargo's output name
MIN_MACOS="11.0"                 # arm64 floor; wgpu/Metal needs Big Sur or later

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
out_dir="$repo_root/bin"
# Cargo's output directory: `target/` unless CARGO_TARGET_DIR says otherwise.
target_dir="${CARGO_TARGET_DIR:-$repo_root/target}"
do_build=1

while [ $# -gt 0 ]; do
  case "$1" in
    --no-build) do_build=0; shift ;;
    --out) out_dir="$2"; shift 2 ;;
    -h|--help) sed -n '2,12p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

# The version is read from the workspace manifest rather than duplicated here,
# so `CFBundleShortVersionString` cannot drift from the crate version.
version="$(sed -n 's/^version = "\(.*\)"/\1/p' "$repo_root/Cargo.toml" | head -1)"
[ -n "$version" ] || { echo "could not read version from Cargo.toml" >&2; exit 1; }

app="$out_dir/$APP_NAME.app"
contents="$app/Contents"

echo "==> $APP_NAME $version -> $app"

# ---------------------------------------------------------------------------
# 1. Build
# ---------------------------------------------------------------------------
# The commit a relax into a map names in the records it writes (`maprelax::program_line`), read
# from the checkout when it is one and not given.
export RNATWINE_COMMIT="${RNATWINE_COMMIT:-$(git -C "$repo_root" rev-parse --short=12 HEAD 2>/dev/null || true)}"

if [ "$do_build" -eq 1 ]; then
  echo "==> cargo build --release -p rnatwine-app -p rnatwine-cli"
  ( cd "$repo_root" && cargo build --release -p rnatwine-app -p rnatwine-cli )
fi

binary="$target_dir/release/$BIN_NAME"
if [ ! -f "$binary" ]; then
  echo "no binary at $binary — run without --no-build" >&2
  exit 1
fi

# ---------------------------------------------------------------------------
# 2. Layout
# ---------------------------------------------------------------------------
rm -rf "$app"
mkdir -p "$contents/MacOS" "$contents/Resources"
cp "$binary" "$contents/MacOS/$APP_NAME"
chmod +x "$contents/MacOS/$APP_NAME"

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
echo "==> icon"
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

# ---------------------------------------------------------------------------
# 4. Info.plist
# ---------------------------------------------------------------------------
# NSHighResolutionCapable is load-bearing for this app specifically: without it
# macOS runs the window through the 2x magnifier and the wgpu surface renders
# at half resolution on a Retina display, which looks like a blurry viewer
# rather than a scaling flag.
echo "==> Info.plist"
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

# ---------------------------------------------------------------------------
# 5. Sign
# ---------------------------------------------------------------------------
echo "==> ad-hoc codesign"
codesign --force --deep -s - "$app"

# ---------------------------------------------------------------------------
# 6. Verify the structure
# ---------------------------------------------------------------------------
# Every check below is mechanical and runs on every build, so a bundle that
# assembles wrongly fails here rather than at the user's double-click.
echo "==> verify"
plutil -lint "$contents/Info.plist"
codesign -dv "$app" 2>&1 | sed 's/^/    /'
file "$contents/MacOS/$APP_NAME" | sed 's/^/    /'
if [ -f "$contents/Resources/$APP_NAME.icns" ]; then
  echo "    icon: $(du -h "$contents/Resources/$APP_NAME.icns" | cut -f1)"
fi

cli="$target_dir/release/rnatwine"
if [ -f "$cli" ]; then
  cp "$cli" "$out_dir/rnatwine"
  chmod +x "$out_dir/rnatwine"
  echo "    command-line tool: $out_dir/rnatwine"
else
  echo "!! no CLI at $cli — run without --no-build to build it" >&2
fi

echo
echo "built $app"
echo
# You built this bundle locally, so Gatekeeper has nothing to say about it: the
# quarantine attribute is set by whatever DOWNLOADS a file, and nothing did.
# It opens from Finder with no dialog. Only a bundle fetched from the Releases
# page needs the System Settings > Privacy & Security > Security > "Open Anyway"
# route, which the release notes and README describe.
echo "This bundle was built here, not downloaded, so it is not quarantined:"
echo "it opens from Finder with no Gatekeeper dialog."
