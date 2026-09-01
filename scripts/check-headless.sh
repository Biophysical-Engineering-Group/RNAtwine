#!/bin/bash
#
# The CLI must not depend on any GUI crate: a `rnatwine-app` dependency on
# rnatwine-cli would make a headless Linux build pull in GTK, X11 and a Vulkan
# loader to produce a binary that never opens a window. The shared pipeline
# lives in `rnatwine-run` so both front ends can reach it without that.
#
# Local form of the `headless` job in `.github/workflows/ci.yml`. Run it before
# pushing a change that touches crate dependencies:
#
#     ./scripts/check-headless.sh

set -euo pipefail

cd "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# Not exhaustive by design: these are the direct GUI dependencies plus the two
# transitive ones (winit, naga) whose presence is unambiguous evidence of the
# GUI stack having been pulled in.
pattern='(^|[^a-z-])(eframe|wgpu|egui|rfd|winit|naga)([^a-z-]|$)'

fail=0
for crate in rnatwine-core rnatwine-pdb rnatwine-run rnatwine-cli; do
  tree=$(cargo tree -p "$crate")
  if hits=$(echo "$tree" | grep -Ei "$pattern"); then
    echo "FAIL: $crate's dependency graph contains a GUI crate:"
    echo "$hits" | sed 's/^/    /'
    fail=1
  else
    echo "ok:   $crate — no eframe/wgpu/egui/rfd/winit/naga"
  fi
done

# The positive control. A check that cannot fail is not a check: if the pattern
# stops matching the GUI crate itself, the four passes above are meaningless.
if cargo tree -p rnatwine-app | grep -Eiq "$pattern"; then
  echo "ok:   rnatwine-app DOES match the pattern (positive control)"
else
  echo "FAIL: the pattern no longer matches rnatwine-app, so it cannot detect"
  echo "      a GUI dependency anywhere. Fix the pattern."
  fail=1
fi

exit "$fail"
