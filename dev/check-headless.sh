#!/bin/bash
#
# The CLI must not depend on any GUI crate.
#
# This is the local form of the check `.github/workflows/ci.yml` runs in its
# `headless` job. Run it before pushing a change that touches crate
# dependencies:
#
#     ./dev/check-headless.sh
#
# WHY IT MATTERS
#
# `rnatwine-cli` and `rnatwine-app` are two front ends over ONE pipeline: the
# load/solve/save/export path lives in `rnatwine-run` and both call it, so a
# parity number measured through either describes the same code. Before Phase 10
# the shared path lived in `rnatwine-app` and the CLI depended on that crate to
# reach it — which made the CLI link eframe/wgpu/rfd and meant a headless Linux
# build pulled in GTK, X11 and a Vulkan loader to produce a binary that never
# opens a window.
#
# `rnatwine-run` exists to keep those two properties at once: one pipeline, and
# a CLI that links no GUI. If someone adds a `rnatwine-app` dependency back to
# the CLI, both are lost — silently on a developer's machine, and as a confusing
# missing-header error on a CI runner. Hence this check.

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
