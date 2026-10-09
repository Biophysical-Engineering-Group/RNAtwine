#!/usr/bin/env python3
"""A pyFuRNAce blueprint (`.json`) for a design RNAtwine imported, its kissing loops written as
pyFuRNAce kissing-loop cells.

    python pyfurnace_blueprint.py REQUEST.json OUT.json

REQUEST.json: {"sequence": "...&...", "structure": "...", "loops": [{"class": "180KL",
"fwd": [a, b], "rev": [c, d]}, ...], "dat": "design.dat", "stacks": {...}}, loop ranges
indexing the sequence without "&"; "dat" (optional) the design's oxDNA configuration, in the
sequence's order; "stacks" (optional) the design's coaxial stacks as RNAtwine found them
(`blueprint.rs`, `Stacks`); "own_json" (optional) a pyFuRNAce design's own `.json`.

With "own_json" the design keeps its own drawing: that file is read, every cell given the
coordinates of "dat" (a relax's configuration, say), and checked as below; "loops" are then
the kissing loops the file itself has.

With "stacks" and "dat", the design is first drawn one row per coaxial stack
(`pyfurnace_rows.py`, beside this file). Where that drawing cannot be made, fails the checks
below, or leaves out more loops than the other, the design is drawn as follows instead, and
the report says why ("layout", "layout_note").

The other layout is pyFuRNAce's own drawing of the stems (`Origami.from_structure`, given only the
`()` pairs), with the design's letters put back where that drawing rewrote them (it puts S
or K in short stems of undesigned N pairs). Each loop is then written into it: a hairpin
half (a 180KL's or 120KL's, or a bKL's hairpin half, whichever of its two halves that is)
as a `KissingLoop180` / `KissingLoop120` cell in place of its hairpin loop's cell and cap,
a bKL's strand half as the pairing carried by the layout's cell for that strand (as
pyFuRNAce designs draw a bKL's branch). A loop either half of which cannot be written is
left out whole, and reported.

With "dat", every cell carries its nucleotides' coordinates from it, each strand's dummy ends
(where pyFuRNAce joins the next piece) at the real neighbouring nucleotides, and the
coordinates locked (`ss_assembly` off): pyFuRNAce's 3D is then the design's, however the
blueprint is drawn.

The file is then read back with pyFuRNAce and must carry the same strands, the same stems and
exactly the loops written, and, with "dat", pyFuRNAce's own 3D export must be the design's;
only then is it written to OUT.json. One JSON report goes to stdout, pyFuRNAce's own output to stderr.
"""
import contextlib
import json
import sys
import tempfile
import time
from pathlib import Path

import pyfurnace as pf
from pyfurnace.design.core.motif import Motif
from pyfurnace.design.motifs import kissing_loops as kl
from pyfurnace.design.core.coordinates_3d import Coords
import numpy as np

CAP = "╮│╯"
HAIRPIN_CLASSES = ("180KL", "120KL")
OXU_NM = 0.8518
# pyFuRNAce's 3D export must match the design to within these (the join is exact).
MAX_RMSD_NM = 0.01
MIN_A1_DOT = 0.999


class BlueprintError(Exception):
    """A design this script cannot write, with the reason."""


def pairs_of(db):
    """Pairs `(i, j)` of the `()` brackets of `db` (no "&")."""
    st, out = [], []
    for i, c in enumerate(db):
        if c == "(":
            st.append(i)
        elif c == ")":
            if not st:
                raise BlueprintError(f"unbalanced ')' at {i}")
            out.append((st.pop(), i))
    if st:
        raise BlueprintError(f"unbalanced '(' at {st[-1]}")
    return sorted(out)


def same_strand(a, b, loose):
    """`b` is strand `a`, letter for letter, or (`loose`) where `a` is designed (A, C, G, U)."""
    if len(a) != len(b):
        return False
    return a == b or (loose and all(x == y or x not in "ACGU" for x, y in zip(a, b)))


def strand_map(seq, origami, loose=False):
    """Design index -> origami index. pyFuRNAce may order the strands its own way: each strand
    goes to the origami strand with its letters, in order among equal ones (`loose`: equal
    where the design's letters are designed, for a layout not yet given them back)."""
    mine = seq.split("&")
    theirs = str(origami.sequence).split("&")
    if len(mine) != len(theirs):
        raise BlueprintError("pyFuRNAce's layout does not keep the strands")
    start, a = [], 0
    for s in theirs:
        start.append(a)
        a += len(s)
    used, out = set(), []
    for s in mine:
        j = next((j for j, t in enumerate(theirs) if j not in used and same_strand(s, t, loose)), None)
        if j is None:
            raise BlueprintError("pyFuRNAce's layout does not keep the strands' sequences")
        used.add(j)
        out.extend(range(start[j], start[j] + len(s)))
    return out


def locate(origami, nt):
    """`(row, col, strand, offset)` of origami nucleotide `nt` (exported order)."""
    p = origami.assembled.seq_positions[nt]
    rc = origami.pos_index_map[p]
    shift = origami.index_shift_map[rc]
    local = (p[0] - shift[0], p[1] - shift[1])
    for si, s in enumerate(origami[rc]):
        sp = [tuple(q) for q in s.seq_positions]
        if local in sp:
            return rc[0], rc[1], si, sp.index(local)
    raise BlueprintError(f"nucleotide {nt} is on no strand of cell {rc}")


def is_cap(m):
    """A hairpin loop's cap cell as `from_structure` draws it."""
    return type(m) is Motif and len(m) == 1 and str(m[0]) in (CAP, CAP[::-1]) and not str(m[0].sequence)


def hairpin_loop(db, a, b, cls):
    """The hairpin loop `(lo, hi)` the kissing half `(a, b)` of class `cls` fills (a 180KL's
    or bKL's half is positions 3-8 of a 9-nt loop, a 120KL's the whole 7-nt loop)."""
    lo, hi = (a, b) if cls == "120KL" else (a - 2, b + 1)
    if lo < 1 or hi + 1 >= len(db) or any(c != "." for c in db[lo:hi + 1]):
        return None, "its loop is not unpaired"
    if db[lo - 1] != "(" or db[hi + 1] != ")":
        return None, "its loop is not a hairpin loop"
    return (lo, hi), None


def restore_letters(origami, perm, seq):
    """Give back the design's letters where the layout rewrote them: pyFuRNAce's drawing puts
    S or K in short stems of undesigned (N) pairs. Each such stem's two strands are set back,
    as an edited stem's are."""
    got = str(origami.sequence).replace("&", "")
    cells = {}
    for i, j in enumerate(perm):
        if got[j] != seq[i]:
            r, c, s, off = locate(origami, j)
            cells.setdefault((r, c), []).append((s, off, seq[i]))
    for (r, c), changes in cells.items():
        m = origami[r, c]
        letters = {k: list(str(x.sequence)) for k, x in enumerate(m)}
        for s, off, ch in changes:
            letters[s][off] = ch
        auto = m.autopairing
        for k, x in enumerate(m):
            if str(x.sequence) and "".join(letters[k]) != str(x.sequence):
                x.sequence = "".join(letters[k])
        m.autopairing = auto
    return len(cells)


def hairpin_side(db, l):
    """Which half of a bKL is its hairpin half: the one filling positions 3-8 of a 9-nt
    hairpin loop (the other is the strand between two helices)."""
    ok = [side for side in ("fwd", "rev") if hairpin_loop(db, l[side][0], l[side][1], "bKL")[1] is None]
    return ok[0] if len(ok) == 1 else None


def contiguous(perm, lo, hi):
    js = [perm[i] for i in range(lo, hi + 1)]
    return js if js == list(range(js[0], js[0] + len(js))) else None


def plan_hairpin(origami, perm, seq, db, cls, kiss, pk):
    """The kissing-loop cell for the hairpin half `kiss`, and the cells it replaces:
    `({row, col, cap, motif}, None)`, or `(None, why)`."""
    span, why = hairpin_loop(db, kiss[0], kiss[1], cls)
    if why:
        return None, why
    lo, hi = span
    loop = seq[lo:hi + 1]
    js = contiguous(perm, lo, hi)
    if js is None:
        return None, "its loop is split between strands of the layout"
    r, c, s, off = locate(origami, js[0])
    cell = origami[r, c]
    if type(cell) is not Motif or str(cell[s].sequence) != loop or off != 0:
        return None, f"the layout draws its loop across cells (row {r}, column {c})"
    caps = [k for k in (c + 1, c - 1) if 0 <= k < len(origami._matrix[r]) and is_cap(origami[r, k])]
    if not caps:
        return None, f"no loop cap beside its cell (row {r}, column {c})"
    make = kl.KissingLoop120 if cls == "120KL" else kl.KissingLoop180
    new = make(open_left=True, sequence=seq[kiss[0]:kiss[1] + 1], pk_index=pk)
    if tuple(cell[s].direction) != (1, 0):
        new = new.flip(True, True)
    if str(new[0].sequence) != loop:
        # Flank letters other than pyFuRNAce's (AA...A): kept as designed, and the cell's
        # autopairing off so pyFuRNAce does not pair them across the loop.
        new[0].sequence = loop
        new.autopairing = False
    return {"row": r, "col": c, "cap": caps[0], "motif": new}, None


def plan_strand(origami, perm, seq, kiss, pk):
    """A bKL's strand half: the layout's cell for its strand, to carry the pairing."""
    js = contiguous(perm, kiss[0], kiss[1])
    if js is None:
        return None, "it is split between strands of the layout"
    r, c, s, off = locate(origami, js[0])
    cell = origami[r, c]
    k = seq[kiss[0]:kiss[1] + 1]
    if type(cell) is not Motif or str(cell[s].sequence)[off:off + len(k)] != k:
        return None, f"the layout draws it across cells (row {r}, column {c})"
    if cell[s].pk_info:
        return None, f"its cell (row {r}, column {c}) already carries a pairing"
    return {"row": r, "col": c, "strand": s, "off": off, "len": len(k), "pk": pk}, None


def loops_of(origami, perm):
    """The origami's kissing pairs as design index ranges, `{((a, b), (c, d))}`."""
    back = {j: i for i, j in enumerate(perm)}
    out = set()
    for info in origami.pseudoknots.values():
        f, r = info["ind_fwd"], info["ind_rev"]
        if len(f) == 1 and len(r) == 1:
            a = tuple(sorted((back[f[0][0]], back[f[0][1]])))
            b = tuple(sorted((back[r[0][0]], back[r[0][1]])))
            out.add(tuple(sorted((a, b))))
    return out


def build(req):
    """The origami for `req`, and the loops written and left out."""
    seq, db = req["sequence"], req["structure"]
    plain = "".join(ch if ch in "().&" else "." for ch in db)
    flat_seq, flat_db = seq.replace("&", ""), plain.replace("&", "")
    if len(flat_seq) != len(flat_db):
        raise BlueprintError(f"sequence {len(flat_seq)} nt, structure {len(flat_db)}")
    pairs_of(flat_db)
    origami = pf.Origami.from_structure(plain, seq)
    perm = strand_map(seq, origami, loose=True)
    restored = restore_letters(origami, perm, flat_seq)
    perm = strand_map(seq, origami)
    hairpins, strands, written, left = [], [], [], []
    for n, l in enumerate(req["loops"]):
        pk = str(n + 1)
        halves = []
        bkl_hairpin = hairpin_side(flat_db, l) if l["class"] == "bKL" else None
        for side, idx in (("fwd", pk), ("rev", pk + "'")):
            kiss = tuple(l[side])
            if l["class"] == "bKL" and bkl_hairpin is None:
                halves.append((side, False, None, "neither half, or both, fills a 9-nt hairpin loop"))
            elif l["class"] in HAIRPIN_CLASSES or (l["class"] == "bKL" and side == bkl_hairpin):
                plan, why = plan_hairpin(origami, perm, flat_seq, flat_db, l["class"], kiss, idx)
                halves.append((side, True, plan, why))
            elif l["class"] == "bKL":
                plan, why = plan_strand(origami, perm, flat_seq, kiss, idx)
                halves.append((side, False, plan, why))
            else:
                halves.append((side, False, None, f"no pyFuRNAce cell is written for a {l['class']}"))
        whys = [f"{h[0]}: {h[3]}" for h in halves if h[3]]
        if whys:
            left.append({"loop": n, "class": l["class"], "fwd": l["fwd"], "rev": l["rev"], "why": "; ".join(whys)})
            continue
        written.append({"loop": n, "class": l["class"], "fwd": l["fwd"], "rev": l["rev"]})
        # A strand half carries its partner's energy, as pyFuRNAce computed it.
        e = next(h[2]["motif"][0].pk_info for h in halves if h[1])
        for _, hairpin, plan, _ in halves:
            if hairpin:
                hairpins.append(plan)
            else:
                plan["E"], plan["dE"] = e["E"][0], e["dE"][0]
                strands.append(plan)
    for p in strands:
        origami[p["row"], p["col"]][p["strand"]].pk_info = {
            "id": [p["pk"]], "ind_fwd": [(p["off"], p["off"] + p["len"] - 1)],
            "E": [p["E"]], "dE": [p["dE"]]}
    # From the right end of each row, so the columns still to change stay where they were.
    for p in sorted(hairpins, key=lambda p: (p["row"], max(p["col"], p["cap"])), reverse=True):
        r, c, cap = p["row"], p["col"], p["cap"]
        if cap > c:
            origami.pop((r, cap))
            origami[r, c] = p["motif"]
        else:
            origami[r, c] = p["motif"]
            origami.pop((r, cap))
    return origami, written, left, restored


def read_frames(dat, n):
    """`(n, 3, 3)`: position, a1, a3 of each nucleotide in an oxDNA configuration."""
    rows = [l.split() for l in Path(dat).read_text().splitlines()[3:] if l.strip()]
    if len(rows) != n:
        raise BlueprintError(f"{dat} has {len(rows)} nucleotides, the design {n}")
    d = np.array([[float(x) for x in r[:9]] for r in rows])
    return np.stack([d[:, 0:3], d[:, 3:6], d[:, 6:9]], axis=1)


def cell_ids(origami, seq):
    """`(row, col, strand) -> [design index of each nucleotide, in the strand's order]`."""
    perm = strand_map(seq, origami)
    back = {j: i for i, j in enumerate(perm)}
    slots = {}
    for j in range(len(perm)):
        r, c, s, off = locate(origami, j)
        slots.setdefault((r, c, s), {})[off] = back[j]
    out = {}
    for (r, c, s), at in slots.items():
        n = len(str(origami[r, c][s].sequence))
        if sorted(at) != list(range(n)):
            raise BlueprintError(f"cell (row {r}, column {c}) strand {s}: its nucleotides do not map")
        out[(r, c, s)] = [at[k] for k in range(n)]
    return out


TAG = "rnatwine"


def tag_cells(origami, req):
    """Every cell gets an `rnatwine` attribute: the import's name, each strand's nucleotides'
    design indices (\"nt\") and letters (\"seq\"), and for a locked nucleotide its lock
    (\"lock\", -1 when none), its position in the import's own configuration, nm (\"nm\", None
    when none), and the design indices it holds a lock contact with (\"with\"); \"sizes\" is
    every lock's site count, so a reader can tell what an edit removed.

    pyFuRNAce writes a motif's extra attributes into its `.json` and sets them back on reading,
    and keeps them through `copy()` and re-sequencing, so the locks travel with the cells
    whatever an edit does to the numbering: an inserted cell has no tag, a replaced cell loses
    its own, and a resized one keeps a tag its strands no longer match, which a reader can
    tell by the lengths."""
    seq = req["sequence"]
    n = len(seq.replace("&", ""))
    frames = read_frames(req["lock_dat"], n)
    flat = seq.replace("&", "")
    locks = req.get("locks", [])
    lock_of, partners = {}, {}
    for k, lk in enumerate(locks):
        for g in lk["sites"]:
            lock_of.setdefault(g, k)
        for u, v in lk["contacts"]:
            partners.setdefault(u, []).append(v)
            partners.setdefault(v, []).append(u)
    sizes = [len(lk["sites"]) for lk in locks]
    ids = cell_ids(origami, seq)
    name = Path(req["lock_dat"]).stem
    for r, row in enumerate(origami._matrix):
        for c, m in enumerate(row):
            nt = [ids.get((r, c, s), []) for s in range(len(m))]
            setattr(m, TAG, {
                "import": name,
                "nt": nt,
                "seq": ["".join(flat[g] for g in s) for s in nt],
                "lock": [[lock_of.get(g, -1) for g in s] for s in nt],
                "nm": [[[round(float(x) * OXU_NM, 6) for x in frames[g, 0]] if g in lock_of else None
                        for g in s] for s in nt],
                "with": [[sorted(partners.get(g, [])) for g in s] for s in nt],
                "sizes": sizes,
            })


def carry_coords(origami, seq, frames):
    """Every cell strand gets its nucleotides' frames from the design, its dummy ends the
    frames of the nucleotides before and after it on the design's strand; the coordinates are
    locked and the 3D assembled with them (`ss_assembly` off).

    Each frame is made orthonormal first (a1 kept, a3 made normal to it): pyFuRNAce's joins
    take a frame's rotation to be orthonormal, and a configuration's a1 and a3 as written may
    be off by 1e-3, which would add up over hundreds of joins. Positions are kept as given.

    A strand with no nucleotides (a Dovetail's crossover in a pyFuRNAce design) loses the join
    frames pyFuRNAce's own build gave it: kept, they move the carried pieces after it (8.7 nm
    RMSD on a 720-nt design's own `.json` carrying its own configuration; 0.000 without)."""
    a1 = frames[:, 1] / np.linalg.norm(frames[:, 1], axis=1, keepdims=True)
    a3 = frames[:, 2] - np.einsum("ij,ij->i", frames[:, 2], a1)[:, None] * a1
    a3 /= np.linalg.norm(a3, axis=1, keepdims=True)
    frames = np.stack([frames[:, 0], a1, a3], axis=1)
    strand_of = []
    for k, st in enumerate(seq.split("&")):
        strand_of += [k] * len(st)
    for (r, c, s), ids in cell_ids(origami, seq).items():
        st = origami[r, c][s]
        n = len(ids)
        step = (ids[1] - ids[0]) if n > 1 else (1 if st.directionality == "53" else -1)

        def neighbour(i, first=ids[0]):
            ok = 0 <= i < len(frames) and strand_of[i] == strand_of[first]
            return frames[i].copy() if ok else np.array([])

        st.coords = Coords(frames[ids].copy(), dummy_ends=(neighbour(ids[0] - step), neighbour(ids[-1] + step)))
    for row in origami._matrix:
        for m in row:
            for st in m:
                if len(str(st.sequence)) == 0:
                    st.coords = Coords(np.empty((0, 3, 3)), dummy_ends=(np.array([]), np.array([])))
            m.lock_coords = True
    origami.ss_assembly = False


def check_3d(back, seq, frames, tmp):
    """RMSD (nm, after superposition) and the least a1 agreement between pyFuRNAce's own 3D
    export of `back` and the design's frames."""
    perm = strand_map(seq, back)
    base = str(Path(tmp) / "model")
    back.save_3d_model(base, forces=False)
    got = read_frames(base + ".dat", len(perm))
    inv = [0] * len(perm)
    for i, j in enumerate(perm):
        inv[j] = i
    want = frames[inv]
    P, Q = got[:, 0] - got[:, 0].mean(0), want[:, 0] - want[:, 0].mean(0)
    U, _, Vt = np.linalg.svd(P.T @ Q)
    R = U @ np.diag([1.0, 1.0, np.sign(np.linalg.det(U @ Vt))]) @ Vt
    rmsd = float(np.sqrt(((P @ R - Q) ** 2).sum(1).mean())) * OXU_NM
    a1 = float(np.einsum("ij,ij->i", got[:, 1] @ R, want[:, 1]).min())
    return rmsd, a1


def check(path, req, written):
    """What differs between the file at `path`, as pyFuRNAce reads it, and the design."""
    seq = req["sequence"]
    flat_db = "".join(ch if ch in "().&" else "." for ch in req["structure"]).replace("&", "")
    back = pf.Origami.from_json(json.loads(Path(path).read_text(encoding="utf-8")))
    if sorted(str(back.sequence).split("&")) != sorted(seq.split("&")):
        return back, ["the strands' sequences changed"]
    perm = strand_map(seq, back)
    problems = []
    want = {tuple(sorted((perm[i], perm[j]))) for i, j in pairs_of(flat_db)}
    got = set(pairs_of("".join(c if c in "()" else "." for c in back.structure.replace("&", ""))))
    if got != want:
        problems.append(f"the stems changed ({len(want - got)} pairs missing, {len(got - want)} extra)")
    want_l = {tuple(sorted((tuple(p["fwd"]), tuple(p["rev"])))) for p in written}
    got_l = loops_of(back, perm)
    if got_l != want_l:
        problems.append(f"the kissing pairs changed ({len(want_l - got_l)} missing, {len(got_l - want_l)} extra)")
    return back, problems


def finish(origami, req, written, frames):
    """Carry the 3D, save, read back and check one drawing: (read back, problems, 3D check,
    the file's bytes)."""
    if frames is not None:
        carry_coords(origami, req["sequence"], frames)
    if req.get("lock_dat"):
        tag_cells(origami, req)
    coordinates = None
    with tempfile.TemporaryDirectory() as tmp:
        base = str(Path(tmp) / "blueprint")
        origami.save_json(base)
        back, problems = check(base + ".json", req, written)
        if req.get("lock_dat") and not problems:
            want = [getattr(m, TAG, None) for row in origami._matrix for m in row]
            got = [getattr(m, TAG, None) for row in back._matrix for m in row]
            if got != want:
                problems.append("pyFuRNAce did not read back the cells' RNAtwine tags")
        if frames is not None and not problems:
            rmsd, a1 = check_3d(back, req["sequence"], frames, tmp)
            coordinates = {"rmsd_nm": rmsd, "a1_min": a1}
            if rmsd > MAX_RMSD_NM or a1 < MIN_A1_DOT:
                problems.append(f"pyFuRNAce's 3D is not the design's (RMSD {rmsd:.3f} nm, least a1 agreement {a1:.3f})")
        data = Path(base + ".json").read_bytes()
    return back, problems, coordinates, data


def drawn_as_rows(req, frames):
    """The rows drawing, checked: a dict as `drawn_as_tree` gives, or (None, why not)."""
    # beside this file; named explicitly, since Python may leave a script's folder off its
    # path (PYTHONSAFEPATH)
    here = str(Path(__file__).resolve().parent)
    if here not in sys.path:
        sys.path.insert(0, here)
    import pyfurnace_rows as rows

    try:
        origami, info = rows.layout(req["stacks"], req["sequence"], req["structure"], req["loops"],
                                    frames[:, 0] * OXU_NM, tall=bool(req.get("tall_rows")))
    except rows.LayoutError as e:
        return None, f"the rows drawing could not be made: {e}"
    except Exception as e:  # a bug in the rows drawing must not cost the user the blueprint
        return None, f"the rows drawing failed ({type(e).__name__}: {e})"
    left = [{"loop": l["loop"], "class": l["class"], "fwd": l["fwd"], "rev": l["rev"],
             "why": "no cell for its " + " and ".join(sorted({"fwd", "rev"} - set(l["sides"]))) + " half in the rows drawing"}
            for l in info["loops_left"]]
    back, problems, coordinates, data = finish(origami, req, info["written"], frames)
    if problems:
        return None, "the rows drawing did not check: " + "; ".join(problems)
    return {"layout": "rows", "back": back, "written": info["written"], "left": left, "restored": 0,
            "coordinates": coordinates, "data": data, "routing_rows": info["routing_rows"],
            "tall_rows": info["tall_rows"]}, None


# A loop's class by the cell holding its first half; a half in a plain Motif (a design's own
# drawn cell, as a pyFuRNAce design may draw a bKL) is reported as that.
LOOP_CELLS = {"KissingLoop180": "180KL", "KissingDimer": "180KL", "KissingLoop120": "120KL",
              "BranchedKissingLoop": "bKL", "BranchedDimer": "bKL", "AlphaKissingLoop": "aKL",
              "AlphaKissingDimer": "aKL", "Motif": "in drawn cells"}


def drawn_as_own(req, frames):
    """A pyFuRNAce design's own drawing, carrying `frames`, checked."""
    origami = pf.Origami.from_json(json.loads(Path(req["own_json"]).read_text(encoding="utf-8")))
    if sorted(str(origami.sequence).split("&")) != sorted(req["sequence"].split("&")):
        raise BlueprintError(f"{req['own_json']} does not have the design's strands")
    perm = strand_map(req["sequence"], origami)
    written = []
    for a, b in sorted(loops_of(origami, perm)):
        r, c, _, _ = locate(origami, perm[a[0]])
        written.append({"class": LOOP_CELLS.get(type(origami[r, c]).__name__, type(origami[r, c]).__name__),
                        "fwd": list(a), "rev": list(b)})
    back, problems, coordinates, data = finish(origami, req, written, frames)
    return {"layout": "own", "back": back, "written": written, "left": [], "restored": 0,
            "coordinates": coordinates, "data": data, "routing_rows": 0, "problems": problems}


def drawn_as_tree(req, frames):
    """pyFuRNAce's own drawing with the loops written into it, checked."""
    origami, written, left, restored = build(req)
    back, problems, coordinates, data = finish(origami, req, written, frames)
    return {"layout": "tree", "back": back, "written": written, "left": left, "restored": restored,
            "coordinates": coordinates, "data": data, "routing_rows": 0, "problems": problems}


def main(req_path, out_path):
    t0 = time.perf_counter()
    req = json.loads(Path(req_path).read_text(encoding="utf-8"))
    with contextlib.redirect_stdout(sys.stderr):
        frames = read_frames(req["dat"], len(req["sequence"].replace("&", ""))) if req.get("dat") else None
        chosen, note = None, req.get("stacks_note")
        if req.get("own_json"):
            if frames is None:
                raise BlueprintError("a design's own drawing is carried only with a configuration")
            chosen = drawn_as_own(req, frames)
        elif req.get("stacks") and frames is not None:
            chosen, note = drawn_as_rows(req, frames)
        elif frames is None:
            note = "no configuration to find the stacks in"
        if chosen is None or (chosen["left"] and chosen["layout"] == "rows"):
            tree = drawn_as_tree(req, frames)
            if chosen is None or (not tree["problems"] and len(tree["left"]) < len(chosen["left"])):
                if chosen is not None:
                    note = f"the rows drawing left out {len(chosen['left'])} loop(s), this {len(tree['left'])}"
                chosen = tree
    problems = chosen.get("problems", [])
    if not problems:
        Path(out_path).write_bytes(chosen["data"])
    back = chosen["back"]
    cells = {}
    for row in back._matrix:
        for m in row:
            cells[type(m).__name__] = cells.get(type(m).__name__, 0) + 1
    print(json.dumps({
        "ok": not problems, "problems": problems, "pyfurnace": getattr(pf, "__version__", ""),
        "n_nt": len(req["sequence"].replace("&", "")), "rows": len(back._matrix), "cells": cells,
        "loops_written": chosen["written"], "loops_left": chosen["left"],
        "letters_restored_cells": chosen["restored"], "coordinates": chosen["coordinates"],
        "layout": chosen["layout"], "layout_note": note if chosen["layout"] == "tree" else None,
        "routing_rows": chosen["routing_rows"], "tall_rows": chosen.get("tall_rows", False),
        "seconds": round(time.perf_counter() - t0, 2),
    }))
    return 0 if not problems else 1


if __name__ == "__main__":
    # the rows drawing imports this module by name: let it find this one
    sys.modules.setdefault("pyfurnace_blueprint", sys.modules[__name__])
    try:
        sys.exit(main(sys.argv[1], sys.argv[2]))
    except BlueprintError as e:
        print(json.dumps({"ok": False, "problems": [str(e)]}))
        sys.exit(1)
