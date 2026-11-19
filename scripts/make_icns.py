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
From 64 px up every chunk here is a PNG. The 16 and 32 px non-retina entries,
which Finder's list and column views draw, are the classic ones: 24-bit RGB,
each channel run-length packed (``is32``, ``il32``), with an 8-bit mask
(``s8mk``, ``l8mk``). A PNG in the ``icp4``/``icp5`` slots, which this script
once wrote, is not read as PNG: ``iconutil -c iconset`` decodes it to noise,
and Finder shows the generic app icon in its place.

The output is checked into ``assets/`` so a normal build needs neither this
script nor Python — only the OS and cargo.

    python3 scripts/make_icns.py [master.png] [out.icns]
"""

import struct
import sys
from pathlib import Path

# OSType -> pixel size, for the PNG chunks: the ``ic0*``/``ic1*`` retina ladder.
CHUNKS = [
    ("ic11", 32),    # 16x16@2x
    ("ic12", 64),    # 32x32@2x
    ("ic07", 128),
    ("ic13", 256),   # 128x128@2x
    ("ic08", 256),
    ("ic14", 512),   # 256x256@2x
    ("ic09", 512),
    ("ic10", 1024),  # 512x512@2x
]

# Pixel size -> (RGB OSType, mask OSType): the classic non-retina entries.
CLASSIC = [(16, "is32", "s8mk"), (32, "il32", "l8mk")]


def packbits(channel: bytes) -> bytes:
    """One channel run-length packed as ICNS RGB data is: a control byte ``c < 0x80``
    is followed by ``c + 1`` literal bytes, one ``c >= 0x80`` by one byte repeated
    ``c - 0x80 + 3`` times."""
    out = bytearray()
    lit = bytearray()
    i, n = 0, len(channel)

    def flush():
        while lit:
            out.append(min(len(lit), 128) - 1)
            out.extend(lit[:128])
            del lit[:128]

    while i < n:
        run = 1
        while i + run < n and channel[i + run] == channel[i] and run < 130:
            run += 1
        if run >= 3:
            flush()
            out.append(0x80 + run - 3)
            out.append(channel[i])
            i += run
        else:
            lit.extend(channel[i:i + run])
            i += run
    flush()
    return bytes(out)


def literal_only(channel: bytes) -> bytes:
    """The same channel as literal runs only."""
    out = bytearray()
    for k in range(0, len(channel), 128):
        part = channel[k:k + 128]
        out.append(len(part) - 1)
        out.extend(part)
    return bytes(out)


def classic(img) -> tuple[bytes, bytes]:
    """The RGB payload and the mask payload of the classic entry for ``img`` (RGBA)."""
    w, h = img.size
    r, g, b, a = (bytes(img.getchannel(c).tobytes()) for c in "RGBA")
    rgb = b"".join(packbits(c) for c in (r, g, b))
    # A payload exactly w * h * 3 long reads as unpacked: never write one that length.
    if len(rgb) == w * h * 3:
        rgb = b"".join(literal_only(c) for c in (r, g, b))
    return rgb, a


def chunk(ostype: str, payload: bytes) -> bytes:
    # Length counts the 8-byte chunk header itself.
    return ostype.encode("ascii") + struct.pack(">I", len(payload) + 8) + payload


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
    for size, rgb_type, mask_type in CLASSIC:
        rgb, mask = classic(src.resize((size, size), Image.LANCZOS))
        body += chunk(rgb_type, rgb) + chunk(mask_type, mask)
    for ostype, size in CHUNKS:
        buf = io.BytesIO()
        img = src if size == 1024 else src.resize((size, size), Image.LANCZOS)
        img.save(buf, format="PNG")
        body += chunk(ostype, buf.getvalue())

    total = len(body) + 8
    out.write_bytes(b"icns" + struct.pack(">I", total) + body)
    print(f"wrote {out} ({total} bytes, {2 * len(CLASSIC) + len(CHUNKS)} chunks)")


if __name__ == "__main__":
    here = Path(__file__).resolve().parent.parent
    master = Path(sys.argv[1]) if len(sys.argv) > 1 else here / "assets" / "icon_1024.png"
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else here / "assets" / "RNAtwine.icns"
    build(master, out)
