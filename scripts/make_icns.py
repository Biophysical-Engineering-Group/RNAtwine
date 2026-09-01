#!/usr/bin/env python3
"""Write ``assets/RNAtwine.icns`` from ``assets/icon_1024.png``.

Why this exists when macOS ships ``iconutil``
---------------------------------------------

``iconutil -c icns`` is the normal way to build an ``.icns``, and
``scripts/bundle_macos.sh`` prefers it. It does **not work in every
environment**: on the machine this port was developed on it fails with

    <path>.iconset:Invalid Iconset.

for *any* input, including a canonical ten-member iconset of solid-colour PNGs
at exactly the required dimensions — so the failure is the tool, not the
iconset. (Same machine, same class of finding as the absent Metal device
seen on this machine: a system service the sandbox does not reach.)

Rather than ship a bundle with no icon, this script writes the container
directly. ICNS is a simple documented format: the 8-byte magic ``icns`` plus a
big-endian total length, then a flat sequence of chunks, each a 4-byte OSType,
a big-endian length **including the 8-byte chunk header**, and the payload.
Since OS X 10.7 the payload may be a PNG, which is what every chunk here is.

The output is checked into ``assets/`` so a normal build needs neither this
script nor Python — only the OS and cargo.

    python3 scripts/make_icns.py [master.png] [out.icns]
"""

import struct
import sys
from pathlib import Path

# OSType -> pixel size. The four ``ic0*``/``ic1*`` pairs are the retina ladder;
# ``icp4``/``icp5`` are the small non-retina entries Finder uses in list views.
CHUNKS = [
    ("icp4", 16),
    ("icp5", 32),
    ("ic11", 32),    # 16x16@2x
    ("ic12", 64),    # 32x32@2x
    ("ic07", 128),
    ("ic13", 256),   # 128x128@2x
    ("ic08", 256),
    ("ic14", 512),   # 256x256@2x
    ("ic09", 512),
    ("ic10", 1024),  # 512x512@2x
]


def build(master: Path, out: Path) -> None:
    try:
        from PIL import Image
    except ImportError:
        sys.exit(
            "Pillow is needed to regenerate the icon: pip install pillow\n"
            "(the built assets/RNAtwine.icns is checked in, so this is only "
            "needed when the master PNG changes)"
        )

    src = Image.open(master).convert("RGBA")
    if src.size != (1024, 1024):
        print(f"note: master is {src.size}, resizing to 1024x1024", file=sys.stderr)
        src = src.resize((1024, 1024), Image.LANCZOS)

    import io

    body = b""
    for ostype, size in CHUNKS:
        buf = io.BytesIO()
        img = src if size == 1024 else src.resize((size, size), Image.LANCZOS)
        img.save(buf, format="PNG")
        payload = buf.getvalue()
        # Length counts the 8-byte chunk header itself.
        body += ostype.encode("ascii") + struct.pack(">I", len(payload) + 8) + payload

    total = len(body) + 8
    out.write_bytes(b"icns" + struct.pack(">I", total) + body)
    print(f"wrote {out} ({total} bytes, {len(CHUNKS)} chunks)")


if __name__ == "__main__":
    here = Path(__file__).resolve().parent.parent
    master = Path(sys.argv[1]) if len(sys.argv) > 1 else here / "assets" / "icon_1024.png"
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else here / "assets" / "RNAtwine.icns"
    build(master, out)
