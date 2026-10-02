#!/usr/bin/env python3
"""Change the lengths of a pyFuRNAce design for RNAtwine: add or remove a base pair in a stem
or dovetail, or an unpaired nucleotide in a linker, then write the design's files again.

    python pyfurnace_edit.py serve
    python pyfurnace_edit.py apply DESIGN.json EDITS.json OUTDIR [--name NAME]

`serve` answers one JSON request per stdin line with one JSON reply per stdout line (all other
output goes to stderr). `apply` replays an edits file written by RNAtwine. Every change is
made through pyFuRNAce's own calls, so the files are the ones pyFuRNAce itself writes.
A nucleotide is addressed by its index in the exported sequence (`.top` order).
"""
import argparse
import json
import sys
from pathlib import Path

import pyfurnace as pf
from pyfurnace.design.core.motif import Motif
from pyfurnace.design.core.position import Direction
from pyfurnace.design.core.strand import Strand
from pyfurnace.design.motifs.dovetail import Dovetail
from pyfurnace.design.motifs.stem import Stem

PAIR = {"A": "U", "U": "A", "G": "C", "C": "G"}


class EditError(Exception):
    """An edit pyFuRNAce refused, or one that did not change the design as asked."""


def load(path):
    """The origami in `path`, with each cell's autopairing flag as the file has it.

    `Motif.from_json` turns autopairing off on every cell whose saved pair map is non-empty,
    which freezes the pairs; the file's flags are put back so an edited stem re-pairs.
    """
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    flags = [[bool(m.get("autopairing", True)) for m in line] for line in data.get("matrix", [])]
    origami = pf.Origami.from_json(data)
    for r, line in enumerate(origami._matrix):
        for c, motif in enumerate(line):
            if flags[r][c] and not motif.autopairing:
                motif.autopairing = True
    return origami


def export(origami, outdir, name):
    """Write `.dat`, `.top`, `.txt` and `.json` (and `_forces.txt` where pyFuRNAce can)."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    base = str(outdir / name)
    try:
        import oxDNA_analysis_tools  # noqa: F401

        forces = True
    except ImportError:
        forces = False
    origami.save_3d_model(base, forces=forces)
    origami.save_text(base)
    origami.save_json(base)
    return n_nt(origami)


def n_nt(origami):
    return len(str(origami.sequence).replace("&", ""))


def n_strands(origami):
    return str(origami.sequence).count("&") + 1


def locate(origami, nt):
    """`(row, col, strand, offset)` of nucleotide `nt`: its cell, the cell strand holding it
    and its index in that strand's sequence."""
    positions = origami.assembled.seq_positions
    if not 0 <= nt < len(positions):
        raise EditError(f"nucleotide {nt} is outside the design (0..{len(positions) - 1})")
    p = positions[nt]
    rc = origami.pos_index_map[p]
    shift = origami.index_shift_map[rc]
    local = (p[0] - shift[0], p[1] - shift[1])
    for si, s in enumerate(origami[rc]):
        sp = [tuple(q) for q in s.seq_positions]
        if local in sp:
            return rc[0], rc[1], si, sp.index(local)
    raise EditError(f"nucleotide {nt} is in cell {rc} but on none of its strands")


def pair_strands(motif):
    """`(top, bottom)`: indices of a stem's two base-carrying strands, the top one on the
    upper grid line. A dovetail's crossover strands carry no bases and are skipped, so for
    one with both crossovers these are strands 1 and 2. `None` unless there are exactly two
    of equal length."""
    with_bases = [i for i, x in enumerate(motif) if str(x.sequence)]
    if len(with_bases) != 2:
        return None
    a, b = sorted(with_bases, key=lambda i: min(q[1] for q in motif[i].seq_positions))
    if len(str(motif[a].sequence)) != len(str(motif[b].sequence)):
        return None
    return a, b


def keys(origami):
    """Every nucleotide's identity, in exported order: `(row, col, role, offset)`, where role
    is 'T' or 'B' for a stem's top or bottom strand and the strand index otherwise."""
    asm = origami.assembled
    pim, ism = origami.pos_index_map, origami.index_shift_map
    local = {}
    out = []
    for p in asm.seq_positions:
        rc = pim[p]
        if rc not in local:
            motif = origami[rc]
            ps = pair_strands(motif) if isinstance(motif, Stem) else None
            table = {}
            for si, st in enumerate(motif):
                role = si if ps is None or si not in ps else ("T" if si == ps[0] else "B")
                for k, q in enumerate(st.seq_positions):
                    table[tuple(q)] = (role, k)
            local[rc] = table
        sh = ism[rc]
        role, k = local[rc][(p[0] - sh[0], p[1] - sh[1])]
        out.append((rc[0], rc[1], role, k))
    return out


def step_map(before, after, cell, change):
    """Old index -> new index (-1 for a removed nucleotide) across one step. `change` is
    `(role, at, delta)` per strand of the edited cell: offsets from `at` on move by `delta`,
    and with a removal the one at `at` goes."""
    where = {k: j for j, k in enumerate(after)}
    shift = {role: (at, d) for role, at, d in change}
    out = []
    for (r, c, role, k) in before:
        if (r, c) == cell and role in shift:
            at, d = shift[role]
            if d < 0 and k == at:
                out.append(-1)
                continue
            if k >= at + (1 if d < 0 else 0):
                k += d
        out.append(where.get((r, c, role, k), -1))
    return out


def compose(first, second):
    return [-1 if j < 0 else second[j] for j in first]


def kind_of(motif, strand):
    """What can change at a nucleotide of `motif[strand]`: 'pair', 'nt', or None and why."""
    if isinstance(motif, Stem):
        ps = pair_strands(motif)
        if ps is None or strand not in ps:
            return None, f"this {type(motif).__name__} does not have two paired strands"
        return "pair", ""
    if type(motif) is not Motif:
        return None, f"a {type(motif).__name__} is a fixed motif"
    if motif._lock_coords:
        return None, "this motif's geometry is locked"
    paired = set(motif.basepair.keys()) | set(motif.basepair.values()) if motif.basepair else set()
    if any(tuple(q) in paired for q in motif[strand].seq_positions):
        return None, "this strand is paired inside its motif"
    return "nt", ""


def helix_between_crossovers(origami, row, col):
    """The row's cells between the nearest dovetails either side of `col`, and their pairs."""
    line = origami._matrix[row]
    lo = next((c for c in range(col - 1, -1, -1) if isinstance(line[c], Dovetail)), None)
    hi = next((c for c in range(col + 1, len(line)) if isinstance(line[c], Dovetail)), None)
    a = 0 if lo is None else lo + 1
    b = len(line) if hi is None else hi
    pairs = sum(str(line[c].structure).count("(") for c in range(a, b))
    return {"from": None if lo is None else [row, lo], "to": None if hi is None else [row, hi], "pairs": pairs}


def describe(origami, nt):
    return describe_at(origami, nt, *locate(origami, nt))


def describe_at(origami, nt, row, col, strand, offset):
    motif = origami[row, col]
    kind, why = kind_of(motif, strand)
    seq = str(motif[strand].sequence)
    out = {
        "nt": nt,
        "row": row,
        "col": col,
        "motif": type(motif).__name__,
        "strand": strand,
        "offset": offset,
        "base": seq[offset],
        "kind": kind,
        "why": why,
    }
    if kind == "pair":
        out["length"] = len(str(motif[pair_strands(motif)[0]].sequence))
        out["signed_length"] = motif.length
        out["helix"] = helix_between_crossovers(origami, row, col)
    elif kind == "nt":
        out["length"] = len(seq)
    return out


def _pair_step(motif, top_index, delta, bases):
    """Returns the offset change per strand role, for [`step_map`]."""
    # One base pair added at top position `top_index` (after `top_index - 1`), or the pair at
    # `top_index` removed. The other bases are kept; the stem's own setter rebuilds it.
    ti, bi = pair_strands(motif)
    top, bot = str(motif[ti].sequence), str(motif[bi].sequence)
    n = len(top)
    sign = getattr(motif, "_sign", 1) if isinstance(motif, Dovetail) else 1
    if delta > 0:
        t, b = bases
        new_top = top[:top_index] + t + top[top_index:]
        new_bot = bot[: n - top_index] + b + bot[n - top_index :]
    else:
        if n <= 1:
            raise EditError(f"the {type(motif).__name__}'s last pair cannot be removed")
        new_top = top[:top_index] + top[top_index + 1 :]
        new_bot = bot[: n - 1 - top_index] + bot[n - top_index :]
    motif.length = sign * len(new_top)
    # The setter rebuilds the strands, with placeholder bases; the designed ones go back.
    ti, bi = pair_strands(motif)
    motif[ti].sequence = new_top
    motif[bi].sequence = new_bot
    motif.autopairing = True
    if delta > 0:
        return [("T", top_index, 1), ("B", n - top_index, 1)]
    return [("T", top_index, -1), ("B", n - 1 - top_index, -1)]


def _nt_step(motif, strand, offset, delta, base):
    """One unpaired nucleotide added after `offset`, or the one at `offset` removed, by
    rewriting the strand's picture; the row pads its other side itself. A strand drawn right
    to left starts at its right end, so its start moves with its length and its left end
    stays where it was."""
    s = motif[strand]
    pic = s.strand
    at = [i for i, ch in enumerate(pic) if ch.isalpha()]
    if delta < 0 and len(at) <= 1:
        raise EditError("a linker's last nucleotide cannot be removed")
    i = at[offset]
    leftward = tuple(s.direction) == (-1, 0)
    start = tuple(s.start)
    s.strand = pic[: i + 1] + base + pic[i + 1 :] if delta > 0 else pic[:i] + pic[i + 1 :]
    if leftward:
        s.start = (start[0] + delta, start[1])
    return [(strand, offset + 1, 1)] if delta > 0 else [(strand, offset, -1)]


def _flat(origami):
    return str(origami.sequence).replace("&", "")


def _cut(stem, a, b):
    """The stem's pairs `a..b` (top strand order) as a Stem of its own, its bases kept."""
    ti, bi = pair_strands(stem)
    top, bot = str(stem[ti].sequence), str(stem[bi].sequence)
    n = len(top)
    s = stem.copy()
    s.length = b - a
    ti, bi = pair_strands(s)
    s[ti].sequence = top[a:b]
    s[bi].sequence = bot[n - b:n - a]
    s.autopairing = True
    return s


def _one_nt(base, on_top):
    """A one-column cell carrying `base` on the top line (5'->3' left to right) or on the
    bottom line (right to left), the other line a bare backbone: how a linker is drawn by
    hand in pyFuRNAce."""
    right, left = Direction.RIGHT, Direction.LEFT
    if on_top:
        strands = (Strand(base, start=(0, 0), direction=right), Strand("─", start=(0, 2), direction=left))
    else:
        strands = (Strand("─", start=(0, 0), direction=right), Strand(base, start=(0, 2), direction=left))
    return Motif(*strands, lock_coords=False)


def _letters(motif):
    return sum(ch.isalpha() for st in motif for ch in str(st.sequence))


def bulge(origami, nt, delta, bases=None):
    """`delta` unpaired nucleotides after the paired `nt` along its strand: the Stem is split
    there and a one-nucleotide cell goes between the halves, lengthened as a linker for the
    rest. The design's sequence gains the base right after `nt`, as RNAtwine's own edit."""
    row, col, strand, offset = locate(origami, nt)
    motif = origami[row, col]
    if isinstance(motif, Dovetail) or not isinstance(motif, Stem) or pair_strands(motif) is None:
        raise EditError(f"cell ({row},{col}): a bulge is written into a Stem cell, not a {type(motif).__name__}")
    ti, _ = pair_strands(motif)
    on_top = strand == ti
    n = len(str(motif[ti].sequence))
    top_at = offset if on_top else n - 1 - offset
    k = top_at + 1 if on_top else top_at  # the stem is split before its top index k
    base = bases[0] if bases else str(motif[strand].sequence)[offset]
    before, n_str = _flat(origami), n_strands(origami)
    cells = ([_cut(motif, 0, k)] if k > 0 else []) + [_one_nt(base, on_top)] + ([_cut(motif, k, n)] if k < n else [])
    origami.pop((row, col))
    origami.insert((row, col), cells)
    if _flat(origami) != before[: nt + 1] + base + before[nt + 1 :] or n_strands(origami) != n_str:
        raise EditError(f"cell ({row},{col}): pyFuRNAce's sequence after the bulge is not the design's")
    total = [i if i <= nt else i + 1 for i in range(len(before))]
    applied, stopped, new = 1, None, nt + 1
    if delta > 1:
        try:
            origami, more = edit(origami, new, delta - 1, bases)
            total, applied, stopped, new = compose(total, more["map"]), 1 + more["applied"], more["stopped"], more["nt_after"]
        except EditError as e:
            stopped = str(e)
    info = {"row": row, "col": col + (1 if k > 0 else 0), "kind": "nt", "motif": "Motif",
            "applied": applied, "stopped": stopped, "map": total, "nt_after": new,
            "length_before": 0, "length_after": applied, "helix": None}
    return origami, info


def unbulge(origami, nt):
    """The one-nucleotide cell holding `nt` removed, and the Stems either side joined again."""
    row, col, _, _ = locate(origami, nt)
    before = _flat(origami)
    line = origami._matrix[row]
    left = line[col - 1] if col > 0 else None
    right = line[col + 1] if col + 1 < len(line) else None
    origami.pop((row, col))
    plain = lambda m: isinstance(m, Stem) and not isinstance(m, Dovetail) and pair_strands(m) is not None
    if plain(left) and plain(right):
        (lt, lb), (rt, rb) = pair_strands(left), pair_strands(right)
        top = str(left[lt].sequence) + str(right[rt].sequence)
        bot = str(right[rb].sequence) + str(left[lb].sequence)
        joined = left.copy()
        joined.length = len(top)
        jt, jb = pair_strands(joined)
        joined[jt].sequence, joined[jb].sequence = top, bot
        joined.autopairing = True
        origami.pop((row, col))
        origami.pop((row, col - 1))
        origami.insert((row, col - 1), joined)
    if _flat(origami) != before[:nt] + before[nt + 1 :]:
        raise EditError(f"cell ({row},{col}): pyFuRNAce's sequence after removing the bulge is not the design's")
    total = [i if i < nt else (-1 if i == nt else i - 1) for i in range(len(before))]
    info = {"row": row, "col": col, "kind": "nt", "motif": "Stem", "applied": 1, "stopped": None,
            "map": total, "nt_after": None, "length_before": 1, "length_after": 0, "helix": None}
    return origami, info


def _is_bulge_cell(motif, strand):
    """A plain one-strand cell: letters on `strand` only, the others a bare backbone."""
    return (type(motif) is Motif and not motif._lock_coords and not motif.basepair
            and all(not str(st.sequence) for i, st in enumerate(motif) if i != strand))


def _structural_bulge(origami, nt):
    """Whether the unpaired run holding `nt` is a bulge: the nucleotides either side of it, on
    its strand, pair with consecutive nucleotides of one strand (RNAtwine's own test)."""
    seq, db = str(origami.sequence), origami.structure
    strand_of, k = [], 0
    for ch in seq:
        if ch == "&":
            k += 1
        else:
            strand_of.append(k)
    flat = db.replace("&", "")
    p, st = {}, []
    for i, ch in enumerate(flat):
        if ch == "(":
            st.append(i)
        elif ch == ")":
            j = st.pop(); p[i] = j; p[j] = i
    lo = hi = nt
    while lo - 1 >= 0 and lo - 1 not in p and strand_of[lo - 1] == strand_of[nt]:
        lo -= 1
    while hi + 1 < len(flat) and hi + 1 not in p and strand_of[hi + 1] == strand_of[nt]:
        hi += 1
    a, b = lo - 1, hi + 1
    if a < 0 or b >= len(flat) or a not in p or b not in p or strand_of[a] != strand_of[nt] or strand_of[b] != strand_of[nt]:
        return False
    return p[a] == p[b] + 1 and strand_of[p[a]] == strand_of[p[b]]


def edit(origami, nt, delta, bases=None, unit=None):
    """Apply `delta` steps (+ adds, - removes) at nucleotide `nt`, each checked. Returns the
    origami and what was done: `map` (old index -> new, -1 removed), `nt_after` (where the
    clicked nucleotide, or its nearest survivor on its strand, is now), and `applied` steps.
    A step that fails is rolled back; the steps before it stand and `stopped` says why. A
    first step that fails raises [`EditError`]. `unit="nt"` at a paired nucleotide adds
    unpaired nucleotides after it ([`bulge`]); removing a one-strand cell's last nucleotide
    removes the cell ([`unbulge`])."""
    if delta == 0:
        raise EditError("nothing to do: delta is 0")
    row, col, strand, offset = locate(origami, nt)
    motif = origami[row, col]
    kind, why = kind_of(motif, strand)
    if kind is None:
        raise EditError(f"cell ({row},{col}): {why}")
    if unit == "nt" and kind == "pair":
        if delta < 0:
            raise EditError("a paired nucleotide: -1 nt removes an unpaired one")
        return bulge(origami, nt, delta, bases)
    if (kind == "nt" and delta < 0 and _is_bulge_cell(motif, strand) and _letters(motif) + delta <= 0
            and _structural_bulge(origami, nt)):
        left = _letters(motif)
        total, applied = list(range(n_nt(origami))), 0
        if left > 1:
            origami, info = edit(origami, nt, -(left - 1), bases)
            total, applied, nt = info["map"], info["applied"], info["nt_after"]
        origami, last = unbulge(origami, nt)
        last["map"], last["applied"] = compose(total, last["map"]), applied + 1
        return origami, last
    seq = str(motif[strand].sequence)
    step = 1 if delta > 0 else -1
    # A stem's strand list is rebuilt by each length change: follow the clicked strand as
    # top or bottom, not by index.
    on_top = kind == "pair" and strand == pair_strands(motif)[0]
    before_keys = keys(origami)
    total = list(range(len(before_keys)))
    applied, stopped = 0, None
    for _ in range(abs(delta)):
        before_nt, before_strands = n_nt(origami), n_strands(origami)
        snapshot = json.dumps(origami.to_json())
        try:
            if kind == "pair":
                ti, bi = pair_strands(motif)
                strand = ti if on_top else bi
                top_seq, bot_seq = str(motif[ti].sequence), str(motif[bi].sequence)
                n = len(top_seq)
                top_at = offset if on_top else n - 1 - offset
                if step > 0:
                    here = (top_seq[top_at], bot_seq[n - 1 - top_at])
                    if bases:
                        mine, partner = bases[0], bases[1] if len(bases) > 1 else PAIR.get(bases[0], "N")
                        here = (mine, partner) if on_top else (partner, mine)
                    # After the clicked pair along the clicked strand, 5' to 3'.
                    # Either way the new base follows the clicked one 5' to 3' on its strand, so
                    # the clicked base keeps its offset.
                    change = _pair_step(motif, top_at + 1 if on_top else top_at, 1, here)
                else:
                    change = _pair_step(motif, min(top_at, n - 1), -1, None)
                want = 2 * step
            else:
                cur = str(motif[strand].sequence)
                offset = min(offset, len(cur) - 1)
                b = bases[0] if bases else cur[offset]
                change = _nt_step(motif, strand, offset, step, b)
                want = step
            got = n_nt(origami) - before_nt
            if got != want or n_strands(origami) != before_strands:
                raise EditError(
                    f"pyFuRNAce changed the design by {got:+d} nt and "
                    f"{n_strands(origami) - before_strands:+d} strands instead of {want:+d} nt"
                )
            after_keys = keys(origami)
            m = step_map(before_keys, after_keys, (row, col), change)
            # An insert keeps every nucleotide; a removal loses exactly the removed ones.
            lost = 0 if step > 0 else -want
            kept = [j for j in m if j >= 0]
            if len(kept) != len(before_keys) - lost or len(set(kept)) != len(kept):
                raise EditError("the nucleotides before and after the step could not be matched")
        except Exception as e:
            origami = pf.Origami.from_json(json.loads(snapshot))
            msg = f"cell ({row},{col}): {e}"
            if applied == 0:
                raise EditError(msg) from e
            stopped = msg
            break
        total = compose(total, m)
        before_keys = after_keys
        applied += 1
        motif = origami[row, col]
    if kind == "pair":
        strand = pair_strands(motif)[0 if on_top else 1]
    # A removal can leave the clicked offset past the strand's end.
    left = len(str(motif[strand].sequence))
    offset = min(offset, max(left - 1, 0))
    role = ("T" if on_top else "B") if kind == "pair" else strand
    nt_after = {k: j for j, k in enumerate(before_keys)}.get((row, col, role, offset))
    now = describe_at(origami, nt_after, row, col, strand, offset)
    info = {"row": row, "col": col, "kind": kind, "motif": type(motif).__name__,
            "applied": applied, "stopped": stopped, "map": total, "nt_after": nt_after,
            "length_before": len(seq), "length_after": now.get("length"), "helix": now.get("helix")}
    return origami, info


class Session:
    """One design held in memory between requests, with an undo stack of snapshots."""

    def __init__(self):
        self.origami = None
        self.undo = []  # (snapshot, edits log) before each request that changed the design
        self.log = []
        self.out = None
        self.name = None
        self.source = None

    def handle(self, req):
        op = req.get("op")
        if op == "hello":
            return {"pyfurnace": getattr(pf, "__version__", "?"), "python": sys.version.split()[0]}
        if op == "open":
            self.origami = load(req["json"])
            self.undo, self.log = [], []
            self.out, self.name, self.source = req["out"], req["name"], req["json"]
            return {"n_nt": export(self.origami, self.out, self.name)}
        if self.origami is None:
            raise EditError("no design is open")
        if op == "describe":
            return describe(self.origami, int(req["nt"]))
        if op == "edit":
            snap = json.dumps(self.origami.to_json())
            nt, delta, bases = int(req["nt"]), int(req["delta"]), req.get("bases")
            self.origami, info = edit(self.origami, nt, delta, bases, req.get("unit"))
            self.undo.append((snap, list(self.log)))
            step = 1 if delta > 0 else -1
            self.log.append({"nt": nt, "delta": step * info["applied"], "bases": bases})
            info["n_nt"] = export(self.origami, self.out, self.name)
            info["undo_depth"] = len(self.undo)
            return info
        if op == "undo":
            if not self.undo:
                raise EditError("nothing to undo")
            steps = max(1, int(req.get("steps", 1)))
            for _ in range(min(steps, len(self.undo))):
                snap, self.log = self.undo.pop()
            self.origami = pf.Origami.from_json(json.loads(snap))
            return {"n_nt": export(self.origami, self.out, self.name), "undo_depth": len(self.undo)}
        if op == "save":
            n = export(self.origami, req["out"], req["name"])
            log = {"source": self.source, "pyfurnace": getattr(pf, "__version__", "?"), "edits": self.log}
            (Path(req["out"]) / f"{req['name']}.edits.json").write_text(json.dumps(log, indent=1) + "\n")
            return {"n_nt": n, "edits": len(self.log)}
        raise EditError(f"unknown request {op!r}")


def serve():
    reply_to = sys.stdout
    sys.stdout = sys.stderr  # pyFuRNAce's own prints must not reach the reply stream
    session = Session()
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            req = json.loads(line)
            if req.get("op") == "quit":
                reply_to.write(json.dumps({"ok": True}) + "\n")
                reply_to.flush()
                break
            reply = {"ok": True, **session.handle(req)}
        except EditError as e:
            reply = {"ok": False, "error": str(e)}
        except Exception as e:  # reported, and the session carries on
            reply = {"ok": False, "error": f"{type(e).__name__}: {e}"}
        reply_to.write(json.dumps(reply) + "\n")
        reply_to.flush()


def apply(json_path, edits_path, outdir, name, expect=None):
    """Replay an edits log; with `expect` (the `.txt` RNAtwine wrote for the edited design),
    refuse a result whose sequence is not that design's."""
    edits = json.loads(Path(edits_path).read_text(encoding="utf-8"))
    origami = load(json_path)
    for e in edits.get("edits", []):
        origami, info = edit(origami, int(e["nt"]), int(e["delta"]), e.get("bases"), e.get("unit"))
        if info["stopped"]:
            raise EditError(f"edit {e}: {info['stopped']}")
    if expect:
        lines = Path(expect).read_text(encoding="utf-8").splitlines()
        want = lines[lines.index("Sequence:") + 1].replace("&", "") if "Sequence:" in lines else None
        if want is not None and want != _flat(origami):
            raise EditError("the replayed design's sequence is not the edited design's")
    return export(origami, outdir, name)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("serve")
    a = sub.add_parser("apply")
    a.add_argument("json")
    a.add_argument("edits")
    a.add_argument("outdir")
    a.add_argument("--name")
    a.add_argument("--expect", help="the edited design's .txt: its sequence must come back")
    args = ap.parse_args(argv)
    if args.cmd == "serve":
        serve()
        return 0
    n = apply(args.json, args.edits, args.outdir, args.name or Path(args.json).stem, args.expect)
    print(f"{n} nt written to {args.outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
