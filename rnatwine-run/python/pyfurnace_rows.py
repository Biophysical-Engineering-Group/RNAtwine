"""A design drawn as pyFuRNAce rows, one per coaxial stack, for `pyfurnace_blueprint.py`.

RNAtwine sends the design's stacks: its helix segments, the segments stacked end to end, and
the kissing loops joining segments, each marked formed or not in the input. A stack is a
connected component of those links and of the bridges through formed loops (a loop that is
open in the input does not join two stacks, whatever its role); each stack that is a simple
path is a row, split where one of its segments cannot continue the next.

A row's stems are `Stem` cells, oriented so the top line runs 5'->3' left to right. Every
junction and row end is a drawn cell giving what each line does there: continue (with its
unpaired letters), turn onto the other line (a hairpin loop, a kissing-loop cell when the
loop is one, a `KissingDimer` when both halves of a formed 180KL meet in the row), end, or
leave the row for another. Rows are left-aligned, so every exit's column is known. Between
two consecutive rows pyFuRNAce joins strand ends in left-to-right order; where the order
differs, or a strand turns back to its own row, a routing row of crossing strands is put
between them, and a strand between rows that are not consecutive passes down a bus of
vertical cells at the right end of each row between.

Long-form notes: docs/pdb_import.md
"""
import math
from collections import defaultdict
from dataclasses import dataclass, field

import numpy as np
import pyfurnace as pf
from pyfurnace.design.core.motif import Motif
from pyfurnace.design.core.position import Direction
from pyfurnace.design.core.strand import Strand
from pyfurnace.design.motifs import kissing_loops as kl

import pyfurnace_blueprint as pb


# ---------------- Stacks: ordering and orienting a stack's segments

class Seg:
    """A helix segment as a row draws it: pairs `(i, j)` with `i` running 5'->3' along the
    list. Placed forward, `i` is the top strand and pair 0 is on the left; reversed, `j` is on
    top and the last pair is on the left."""

    def __init__(self, k, pairs):
        ps = sorted((min(a, b), max(a, b)) for a, b in pairs)
        # i ascending along the list; its partner descends
        self.k, self.pairs = k, ps
        self.rev = False

    def ends(self):
        return {"start": self.pairs[0], "end": self.pairs[-1]}

    def left_end(self):
        return "end" if self.rev else "start"

    def right_end(self):
        return "start" if self.rev else "end"

    def top(self):
        """Top-line nucleotides, left to right."""
        return [j for _, j in reversed(self.pairs)] if self.rev else [i for i, _ in self.pairs]

    def bottom(self):
        """Bottom-line nucleotides, left to right (partners of the top ones)."""
        return [i for i, _ in reversed(self.pairs)] if self.rev else [j for _, j in self.pairs]


def mid(pos, pair):
    return 0.5 * (pos[pair[0]] + pos[pair[1]])


def facing_ends(pos, a, b):
    """The ends of segments `a` and `b` that face each other (nearest end-pair midpoints)."""
    best = None
    for ea, qa in a.ends().items():
        for eb, qb in b.ends().items():
            d = float(np.linalg.norm(mid(pos, qa) - mid(pos, qb)))
            if best is None or d < best[0]:
                best = (d, ea, eb)
    return best[1], best[2], best[0]


def stack_components(n_seg_pairs, links, bridges):
    """Connected components of the stacking graph, and the graph."""
    adj = defaultdict(set)
    for a, b in list(links) + [(x[0], x[1]) for x in bridges]:
        if a != b:
            adj[a].add(b)
            adj[b].add(a)
    seen, comps = set(), []
    for s in range(n_seg_pairs):
        if s in seen:
            continue
        comp, todo = [], [s]
        while todo:
            u = todo.pop()
            if u in seen:
                continue
            seen.add(u)
            comp.append(u)
            todo.extend(adj[u] - seen)
        comps.append(sorted(comp))
    return comps, adj


def seg_axis(pos, seg):
    """Unit helix axis of a segment from its first to its last pair midpoint; None for one pair."""
    if len(seg.pairs) < 2:
        return None
    v = mid(pos, seg.pairs[-1]) - mid(pos, seg.pairs[0])
    n = float(np.linalg.norm(v))
    return v / n if n > 0 else None


def prune_to_paths(comp, adj, segs, pos):
    """Cut a stacking component that is not a simple path into paths, in place on `adj`.

    A segment stacked on three or more others (a short segment at a four-way junction, which
    the geometry finds stacked on its own helix and across the crossover) keeps the two
    neighbours that continue one another best: on different ends of it, their helix axes the
    most parallel. A ring is opened at its longest link (end midpoints furthest apart).
    Returns the cuts made, as `(segment, neighbour)`."""
    cuts = []
    members = set(comp)
    while True:
        deg = {u: len(adj[u] & members) for u in comp}
        hub = next((u for u in sorted(comp, key=lambda u: -deg[u]) if deg[u] > 2), None)
        if hub is None:
            break
        nb = sorted(adj[hub] & members)
        best = None
        for i in range(len(nb)):
            for j in range(i + 1, len(nb)):
                a, b = nb[i], nb[j]
                ea = facing_ends(pos, segs[hub], segs[a])[0]
                eb = facing_ends(pos, segs[hub], segs[b])[0]
                if ea == eb and len(segs[hub].pairs) > 1:
                    continue  # both on one end of the hub: not a continuation through it
                xa, xb = seg_axis(pos, segs[a]), seg_axis(pos, segs[b])
                score = abs(float(xa @ xb)) if xa is not None and xb is not None else 0.0
                if best is None or score > best[0]:
                    best = (score, a, b)
        keep = {best[1], best[2]} if best else set(nb[:2])
        for v in nb:
            if v not in keep:
                adj[hub].discard(v)
                adj[v].discard(hub)
                cuts.append((hub, v))
    # rings: open each at its longest link
    for sub in _components(comp, adj):
        deg = {u: len(adj[u] & set(sub)) for u in sub}
        if len(sub) > 2 and all(d == 2 for d in deg.values()):
            links = {(min(u, v), max(u, v)) for u in sub for v in adj[u] & set(sub)}
            u, v = max(links, key=lambda e: facing_ends(pos, segs[e[0]], segs[e[1]])[2])
            adj[u].discard(v)
            adj[v].discard(u)
            cuts.append((u, v))
    return cuts


def _components(nodes, adj):
    nodes = set(nodes)
    seen, out = set(), []
    for s in sorted(nodes):
        if s in seen:
            continue
        comp, todo = [], [s]
        while todo:
            u = todo.pop()
            if u in seen:
                continue
            seen.add(u)
            comp.append(u)
            todo.extend((adj[u] & nodes) - seen)
        out.append(sorted(comp))
    return out


def order_path(comp, adj):
    """The component's segments in path order, or None when it is not a simple path."""
    if len(comp) == 1:
        return list(comp)
    deg = {u: len(adj[u] & set(comp)) for u in comp}
    if max(deg.values()) > 2:
        return None
    ends = [u for u in comp if deg[u] == 1]
    if len(ends) != 2:
        return None  # a ring
    path, prev, u = [ends[0]], None, ends[0]
    while len(path) < len(comp):
        nxt = [v for v in adj[u] if v in comp and v != prev]
        prev, u = u, nxt[0]
        path.append(u)
    return path


class Discontinuous(ValueError):
    """The path's segment at `at` cannot be continued by the next one (both of its
    neighbours face the same end of it)."""

    def __init__(self, at, msg):
        super().__init__(msg)
        self.at = at


def _walk3(i, seq_next, paired, limit=60):
    """From nucleotide `i`, 3'-ward over unpaired nucleotides: the next paired one (None past
    `limit` unpaired ones: a linker that long says nothing about how two stems stack)."""
    k, n = seq_next(i), 0
    while k is not None and k not in paired and n < limit:
        k, n = seq_next(k), n + 1
    return k if k in paired else None


def orient(pos, path, segs, seq_next=None, paired=None):
    """Orient each segment along the path so each continues the previous one's top strand;
    returns the gaps between facing ends (nm). With `seq_next` (nucleotide -> its 3'
    neighbour or None) and `paired`, the strand decides where it can (a one-pair segment's
    two ends are the same pair, so geometry cannot); geometry decides the rest."""
    gaps = []
    if len(path) == 1:
        return gaps

    def by_strand(a, b):
        """b's orientation after an oriented a, from the strand leaving a's top line or
        arriving at a's bottom line; None when neither reaches b."""
        if seq_next is None:
            return None
        k = _walk3(a.top()[-1], seq_next, paired)
        if k is not None:
            if k == b.pairs[0][0]:
                return False
            if k == b.pairs[-1][1]:
                return True
        for i, j in (b.pairs[0], b.pairs[-1]):
            for start, rev in ((j, False), (i, True)):
                if (start == b.pairs[0][1] and not rev) or (start == b.pairs[-1][0] and rev):
                    if _walk3(start, seq_next, paired) == a.bottom()[-1]:
                        return rev
        return None

    a, b = segs[path[0]], segs[path[1]]
    first = None
    for rev in (False, True):
        a.rev = rev
        if by_strand(a, b) is not None:
            first = rev
            break
    if first is None:
        ea, _, _ = facing_ends(pos, a, b)
        first = ea == "start"  # a's facing end must be on its right
    a.rev = first
    for at, (x, y) in enumerate(zip(path, path[1:])):
        a, b = segs[x], segs[y]
        rev = by_strand(a, b)
        ea, eb, d = facing_ends(pos, a, b)
        if rev is None:
            if ea != a.right_end() and len(a.pairs) > 1:
                raise Discontinuous(at, f"segment {x}: the next segment faces its left end")
            rev = eb == "end"  # b's facing end on its left
        b.rev = rev
        gaps.append(d)
    return gaps


# ---------------- What each strand does along a row

@dataclass
class Line:
    """One line's event at a junction or end."""
    kind: str                      # "cont" | "cap" | "depart" | "end" | "start" | "arrive"
    letters: list = field(default_factory=list)   # unpaired nucleotides drawn here (5'->3')
    to: int = None                 # the paired nucleotide reached (depart)
    frm: int = None                # the paired nucleotide arrived from (arrive)


class Design:
    """The design's sequence (no `&`), strands and pairs."""

    def __init__(self, seq, pairs):
        self.seq = seq.replace("&", "")
        self.n = len(self.seq)
        self.strand = []
        for k, s in enumerate(seq.split("&")):
            self.strand += [k] * len(s)
        self.partner = {}
        for i, j in pairs:
            self.partner[i] = j
            self.partner[j] = i

    def nxt(self, i):
        return i + 1 if i + 1 < self.n and self.strand[i + 1] == self.strand[i] else None

    def prv(self, i):
        return i - 1 if i > 0 and self.strand[i - 1] == self.strand[i] else None

    def walk(self, i, paired):
        """From paired nucleotide `i` 3'-ward: the unpaired letters and the next nucleotide in
        `paired` (None at the strand's 3' end)."""
        out, k = [], self.nxt(i)
        while k is not None and k not in paired:
            out.append(k)
            k = self.nxt(k)
        return out, k

    def walk_back(self, i, paired):
        out, k = [], self.prv(i)
        while k is not None and k not in paired:
            out.append(k)
            k = self.prv(k)
        return out[::-1], k


@dataclass
class Row:
    segs: list
    left: dict = None     # {"top": Line, "bottom": Line}
    right: dict = None
    joins: list = None    # per junction between segs[i] and segs[i+1]: {"top": .., "bottom": ..}

    def top(self):
        return [n for s in self.segs for n in s.top()]

    def bottom(self):
        return [n for s in self.segs for n in s.bottom()]


def line_out(d, a, b, paired, own_cap):
    """The line leaving paired nucleotide `a` 3'-ward, expected to reach `b` to continue, or
    `own_cap` to cap."""
    letters, k = d.walk(a, paired)
    if k == b:
        return Line("cont", letters)
    if k is not None and k == own_cap:
        return Line("cap", letters)
    if k is None:
        return Line("end", letters)
    return Line("depart", letters, to=k)


def line_in(d, b, paired):
    """What arrives at paired nucleotide `b` from 5'-ward (when it isn't a continuation)."""
    letters, k = d.walk_back(b, paired)
    if k is None:
        return Line("start", letters)
    return Line("arrive", [], frm=k)


def classify(d, row, paired):
    """Fill `row.left`, `row.right`, `row.joins`."""
    segs = row.segs
    joins = []
    for A, B in zip(segs, segs[1:]):
        tA, tB = A.top()[-1], B.top()[0]
        bA, bB = A.bottom()[-1], B.bottom()[0]
        top = line_out(d, tA, tB, paired, own_cap=bA)
        bot = line_out(d, bB, bA, paired, own_cap=tB)
        j = {"top": top, "bottom": bot}
        # B's top line starts here unless it continues A's, or B's own bottom caps onto it;
        # A's bottom line starts here unless it continues B's, or A's own top caps onto it.
        if top.kind != "cont" and bot.kind != "cap":
            j["top_in"] = line_in(d, tB, paired)
        if bot.kind != "cont" and top.kind != "cap":
            j["bottom_in"] = line_in(d, bA, paired)
        joins.append(j)
    row.joins = joins
    t0, b0 = segs[0].top()[0], segs[0].bottom()[0]
    tN, bN = segs[-1].top()[-1], segs[-1].bottom()[-1]
    lb = line_out(d, b0, t0, paired, own_cap=None)       # bottom line, left end
    row.left = {"bottom": lb}
    if lb.kind != "cont":
        row.left["top_in"] = line_in(d, t0, paired)
    rt = line_out(d, tN, bN, paired, own_cap=None)       # top line, right end
    row.right = {"top": rt}
    if rt.kind != "cont":
        row.right["bottom_in"] = line_in(d, bN, paired)
    return row


def interior_loop_links(d, segs, links):
    """Segments joined by an interior loop or bulge, added to `links` where the join extends a
    stack at an end that is free: one segment's inner pair (i, j) and the next one's outer pair
    (p, q), i < p < q < j, with only unpaired nucleotides of one strand between i and p and
    between q and j. The secondary structure makes them one stem with a loop in it, which a
    row draws inline, whether or not the two helices stack in the design's geometry."""
    paired = set(d.partner)
    outer = {s.pairs[0]: s.k for s in segs}
    deg = defaultdict(int)
    comp = list(range(len(segs)))

    def root(u):
        while comp[u] != u:
            comp[u] = comp[comp[u]]
            u = comp[u]
        return u

    for a, b in links:
        if a != b:
            deg[a] += 1
            deg[b] += 1
            comp[root(a)] = root(b)
    added = []
    for s in segs:
        i, j = s.pairs[-1]
        _, p = d.walk(i, paired)
        _, q = d.walk_back(j, paired)
        t = outer.get((p, q)) if p is not None and q is not None else None
        if t is None or t == s.k or (s.k, t) in links or (t, s.k) in links:
            continue
        if deg[s.k] >= 2 or deg[t] >= 2 or root(s.k) == root(t):
            continue
        deg[s.k] += 1
        deg[t] += 1
        comp[root(s.k)] = root(t)
        added.append((s.k, t))
    return added


def rows_of(st, seq, pairs, pos, bkl_keys=()):
    """Rows from RNAtwine's stacks: each simple-path stack (bKL bridges left out, interior
    loops joined) a row."""
    d = Design(seq, pairs)
    segs = [Seg(k, p) for k, p in enumerate(st["segments"])]
    br = [(b["a"], b["b"], b["key"]) for b in st["bridges"] if b["key"] not in bkl_keys]
    links = [tuple(l) for l in st["links"]] + [(a, b) for a, b, _ in br]
    comps, adj = stack_components(len(segs), list(st["links"]) + interior_loop_links(d, segs, links), br)
    rows, notes = [], []
    paths = []
    for c in comps:
        if order_path(c, adj) is None:
            cuts = prune_to_paths(c, adj, segs, pos)
            notes.append(("cut to paths", cuts))
            paths += _components(c, adj)
        else:
            paths.append(c)
    for c in paths:
        p = order_path(c, adj)
        if p is None:
            notes.append(("not a path", c))
            continue
        # A stack whose segments cannot all continue one another (both neighbours of one
        # facing the same end) is drawn as more than one row, split there.
        todo = [p]
        while todo:
            q = todo.pop(0)
            try:
                orient(pos, q, segs, d.nxt, set(d.partner))
            except Discontinuous as e:
                notes.append(("split", str(e)))
                # the segment at `at` faces back: it starts a new row
                cut = max(e.at, 1)
                todo[:0] = [q[:cut], q[cut:]]
                continue
            rows.append(Row([segs[k] for k in q]))
    paired = set(d.partner)
    for r in rows:
        classify(d, r, paired)
    return d, rows, notes


# ---------------- Custom cells from strand paths

DIRS = {(1, 0): Direction.RIGHT, (-1, 0): Direction.LEFT, (0, 1): Direction.DOWN, (0, -1): Direction.UP}
# (incoming move, outgoing move) -> corner
CORNER = {
    ((1, 0), (0, -1)): "╯", ((1, 0), (0, 1)): "╮",
    ((-1, 0), (0, -1)): "╰", ((-1, 0), (0, 1)): "╭",
    ((0, -1), (1, 0)): "╭", ((0, -1), (-1, 0)): "╮",
    ((0, 1), (1, 0)): "╰", ((0, 1), (-1, 0)): "╯",
}


def path_text(cells, letters, crossings, first_move, last_move):
    """The strand text for a path through `cells` (list of (x, y)), `letters` {index: letter};
    `first_move` is the move into the first cell, `last_move` the move out of the last."""
    out = []
    for k, c in enumerate(cells):
        if k in letters:
            out.append(letters[k])
            continue
        if c in crossings:
            out.append("┼")
            continue
        m_in = (c[0] - cells[k - 1][0], c[1] - cells[k - 1][1]) if k else first_move
        m_out = (cells[k + 1][0] - c[0], cells[k + 1][1] - c[1]) if k + 1 < len(cells) else last_move
        if m_in == m_out:
            out.append("─" if m_in[1] == 0 else "│")
        else:
            out.append(CORNER[(m_in, m_out)])
    return "".join(out)


def pad_paths(paths, pad):
    """Paths of a 3-line cell (backbones at y 0 and 2) drawn `pad` lines lower, with every
    exit through the top or bottom edge carried on to the taller cell's edge: in a row with
    a taller cell (a KissingDimer is 5 lines), pyFuRNAce carries a corner on to the row's
    edge but not a strand that ends crossing a backbone."""
    if pad == 0:
        return paths
    out = []
    H = 2 + 2 * pad
    for cells, letters, first, last, dirn, marks in paths:
        cells = [(x, y + pad) for x, y in cells]
        (x0, y0), (x1, y1) = cells[0], cells[-1]
        head = []
        if first == (0, 1) and y0 == pad:            # enters from above
            head = [(x0, y) for y in range(0, pad)]
        elif first == (0, -1) and y0 == 2 + pad:     # enters from below
            head = [(x0, y) for y in range(H, 2 + pad, -1)]
        tail = []
        if last == (0, 1) and y1 == 2 + pad:         # leaves downward
            tail = [(x1, y) for y in range(3 + pad, H + 1)]
        elif last == (0, -1) and y1 == pad:          # leaves upward
            tail = [(x1, y) for y in range(pad - 1, -1, -1)]
        letters = {k + len(head): v for k, v in letters.items()}
        out.append((head + cells + tail, letters, first, last, dirn, marks))
    return out


def cell(paths, pad=0, seq=None):
    """A Motif from paths: each (cells, letters, first_move, last_move, directionality,
    end_marks), where end_marks is (start_mark, end_mark), '5' / '3' / None. Letters given as
    nucleotide indices take their letters from `seq`, and the cell keeps each strand's
    nucleotides as `_nts` (a bKL's strand half is found by them)."""
    paths = pad_paths(paths, pad)
    count = {}
    for cells, *_ in paths:
        for c in cells:
            count[c] = count.get(c, 0) + 1
    crossings = {c for c, k in count.items() if k > 1}
    strands, nts_of = [], []
    for cells, letters, first_move, last_move, directionality, marks in paths:
        cells = list(cells)
        letters = dict(letters)
        as_index = bool(letters) and all(isinstance(v, int) for v in letters.values())
        nts_of.append([letters[k] for k in sorted(letters)] if as_index else [])
        if as_index:
            letters = {k: seq[v] for k, v in letters.items()}
        text = path_text(cells, letters, crossings, first_move, last_move)
        start_mark, end_mark = marks
        if start_mark:
            text = start_mark + text[1:] if 0 not in letters else start_mark + text
        if end_mark:
            text = text[:-1] + end_mark if (len(cells) - 1) not in letters else text + end_mark
        strands.append(Strand(text, directionality=directionality, start=cells[0], direction=DIRS[first_move]))
    # nothing in a drawn cell is paired by facing letters: its pairs are the Stems'
    m = Motif(*strands, join=False, autopairing=False)
    m._nts = [list(nts) for nts in nts_of]
    return m


# ---------------- The layout

R, L, U, DN = (1, 0), (-1, 0), (0, -1), (0, 1)


class LayoutError(Exception):
    pass


# ---------------------------------------------------------------- stacks to rows

def drop_kiss_segments(st, loops):
    """Segments made of a kissing loop's pairs are taken out, their neighbours joined
    through the loop instead (a closed loop's pairs, stacked between its two stems)."""
    kiss = set()
    for l in loops:
        f = set(range(l["fwd"][0], l["fwd"][1] + 1))
        r = set(range(l["rev"][0], l["rev"][1] + 1))
        kiss |= {(min(a, b), max(a, b)) for a in f for b in r}
    drop = {k for k, s in enumerate(st["segments"]) if all(tuple(sorted(p)) in kiss for p in s)}
    if not drop:
        return st, drop
    adj = defaultdict(set)
    for a, b in st["links"]:
        adj[a].add(b)
        adj[b].add(a)
    links = [(a, b) for a, b in st["links"] if a not in drop and b not in drop]
    for k in drop:
        nb = sorted(v for v in adj[k] if v not in drop)
        links += [(nb[i], nb[j]) for i in range(len(nb)) for j in range(i + 1, len(nb))]
    keep = [k for k in range(len(st["segments"])) if k not in drop]
    remap = {k: n for n, k in enumerate(keep)}
    out = dict(st)
    out["segments"] = [st["segments"][k] for k in keep]
    out["links"] = sorted({(remap[a], remap[b]) for a, b in links})
    out["bridges"] = [dict(b, a=remap[b["a"]], b=remap[b["b"]]) for b in st["bridges"]
                      if b["a"] in remap and b["b"] in remap]
    return out, drop


def flip(row):
    row.segs = row.segs[::-1]
    for s in row.segs:
        s.rev = not s.rev


# ---------------------------------------------------------------- connections

def row_events(row):
    """(line, where, departing/arriving nucleotide, Line) for every depart / arrive."""
    ev = []
    for k, j in enumerate(row.joins):
        A, B = row.segs[k], row.segs[k + 1]
        if j["top"].kind == "depart":
            ev.append(("top", ("join", k), A.top()[-1], j["top"]))
        if j.get("top_in") and j["top_in"].kind == "arrive":
            ev.append(("top", ("join", k), B.top()[0], j["top_in"]))
        if j["bottom"].kind == "depart":
            ev.append(("bottom", ("join", k), B.bottom()[0], j["bottom"]))
        if j.get("bottom_in") and j["bottom_in"].kind == "arrive":
            ev.append(("bottom", ("join", k), A.bottom()[-1], j["bottom_in"]))
    if row.left["bottom"].kind == "depart":
        ev.append(("bottom", ("left",), row.segs[0].bottom()[0], row.left["bottom"]))
    if row.left.get("top_in") and row.left["top_in"].kind == "arrive":
        ev.append(("top", ("left",), row.segs[0].top()[0], row.left["top_in"]))
    if row.right["top"].kind == "depart":
        ev.append(("top", ("right",), row.segs[-1].top()[-1], row.right["top"]))
    if row.right.get("bottom_in") and row.right["bottom_in"].kind == "arrive":
        ev.append(("bottom", ("right",), row.segs[-1].bottom()[-1], row.right["bottom_in"]))
    return ev


def connections(rows):
    """Every strand leaving one row for another: {conn id (a, b): (row of a, row of b)}."""
    row_of = {}
    for r, row in enumerate(rows):
        for s in row.segs:
            for i, j in s.pairs:
                row_of[i] = r
                row_of[j] = r
    conns = {}
    for r, row in enumerate(rows):
        for line, where, nt, ev in row_events(row):
            if ev.kind == "depart":
                conns[(nt, ev.to)] = (r, row_of[ev.to])
    return conns, row_of


# ---------------------------------------------------------------- order and flips

def order_rows(n, conns):
    """Row order minimising the total span of the connections (spectral start, then
    adjacent swaps)."""
    if n <= 2:
        return list(range(n))
    Wm = np.zeros((n, n))
    for (a, b), (r, s) in conns.items():
        if r != s:
            Wm[r, s] += 1
            Wm[s, r] += 1
    Lp = np.diag(Wm.sum(1)) - Wm
    vals, vecs = np.linalg.eigh(Lp + 1e-9 * np.eye(n))
    order = list(np.argsort(vecs[:, 1]))

    def cost(o):
        p = {r: k for k, r in enumerate(o)}
        return sum(Wm[r, s] * abs(p[r] - p[s]) for r in range(n) for s in range(r + 1, n))

    best = cost(order)
    improved = True
    while improved:
        improved = False
        for k in range(n - 1):
            o = order[:]
            o[k], o[k + 1] = o[k + 1], o[k]
            c = cost(o)
            if c < best - 1e-9:
                order, best, improved = o, c, True
    return [int(r) for r in order]


def choose_flips(rows, conns, P):
    """Each row the way round that puts most of its departures and arrivals on the line
    facing the row they join."""
    for r, row in enumerate(rows):
        score = 0
        for line, where, nt, ev in row_events(row):
            if ev.kind == "depart":
                other = conns[(nt, ev.to)][1]
            else:
                other = conns[(ev.frm, nt)][0]
            if other == r:
                continue
            up = P[other] < P[r]
            score += 1 if (line == "top") == up else -1
        if score < 0:
            flip(row)


# ---------------------------------------------------------------- cells

def split_cap(letters):
    """A hairpin loop's letters: the part on the line it leaves and the part on the line it
    returns to."""
    t = math.ceil(len(letters) / 2)
    return letters[:t], letters[t:]


def cap_width(letters):
    lt, lb = split_cap(letters)
    return max(len(lt), len(lb)) + 1


def stem_cell(d, seg):
    top = "".join(d.seq[i] for i in seg.top())
    bot = "".join(d.seq[j] for j in seg.bottom())
    m = pf.Stem(sequence=top)
    # the top strand runs left to right; the other is the bottom, read 5'->3' right to left
    ti = 0 if tuple(m[0].direction) == (1, 0) else 1
    m[ti].sequence = top
    m[1 - ti].sequence = bot[::-1]
    return m


class CellBuilder:
    """Builds row `r`'s cells: each piece is (motif, exits, width), an exit being
    (x, edge, conn) with x counted in the piece. Letters in the paths are nucleotide indices.
    `pad` is the lines above and below a drawn cell: 1 in a row with a KissingDimer."""

    def __init__(self, d, conns, P, r, kls, pad):
        self.d, self.conns, self.P, self.r = d, conns, P, r
        self.kls = kls
        self.pad = pad

    def cell(self, paths):
        return cell(paths, pad=self.pad, seq=self.d.seq)

    def edge_for(self, conn, departing):
        a_row, b_row = self.conns[conn]
        other = b_row if departing else a_row
        if other == self.r:
            return "top"          # a strand back to its own row: turned in the routing row above
        return "top" if self.P[other] < self.P[self.r] else "bottom"

    def junction(self, A, B, j):
        """The cell between segments A and B (A left)."""
        top, bot = j["top"], j["bottom"]
        if top.kind == "cap" and bot.kind == "cap":
            # A capped on its right, B on its left (two hairpin loops end to end)
            if self.kls is not None:
                m = self.kls.dimer(top.letters, bot.letters)
                if m is not None:
                    return [(m, [], m.num_char)]
            return [self._cap_piece(top.letters, right_end=True), self._cap_piece(bot.letters, right_end=False)]
        if top.kind == "cap":
            # A ends in a hairpin loop, stacked on B's open left end
            return [self._cap_piece(top.letters, right_end=True)] + self._open_left(B, bot, j["top_in"])
        if bot.kind == "cap":
            return self._open_right(A, top, j["bottom_in"]) + [self._cap_piece(bot.letters, right_end=False)]
        return [self._through(A, B, j)]

    def _cap_piece(self, letters, right_end):
        """A hairpin loop at a helix's right end (`right_end`) or left end: a kissing-loop
        half's cell when the loop is one, otherwise drawn."""
        if self.kls is not None:
            m = self.kls.half(letters, open_left=right_end)
            if m is not None:
                return (m, [], m.num_char)
        p = self._cap_right(letters, 0) if right_end else self._cap_left(letters, 0)
        return (self.cell([p]), [], cap_width(letters))

    def _cap_right(self, letters, x0):
        """A hairpin loop at a helix's right end, drawn in [x0, x0 + w): top letters, down,
        bottom letters back."""
        lt, lb = split_cap(letters)
        wa = cap_width(letters)
        cells = [(x0 + x, 0) for x in range(wa)] + [(x0 + wa - 1, 1)] + [(x0 + x, 2) for x in range(wa - 1, -1, -1)]
        let = {k: i for k, i in enumerate(lt)}
        for k, i in enumerate(lb):
            let[wa + 2 + k] = i
        return (cells, let, R, L, "53", (None, None))

    def _cap_left(self, letters, x0):
        """A hairpin loop at a helix's left end: bottom letters leftward, up, top letters."""
        lb, lt = split_cap(letters)
        w = cap_width(letters)
        cells = [(x0 + x, 2) for x in range(w - 1, -1, -1)] + [(x0, 1)] + [(x0 + x, 0) for x in range(w)]
        let = {k: i for k, i in enumerate(lb)}
        for k, i in enumerate(lt):
            let[w + 2 + k] = i
        return (cells, let, L, R, "53", (None, None))

    # ---- one line's pieces, each drawn in its own columns
    def _top_out(self, ev, nt, x0):
        """The top line leaving at x0 (moving right from the helix on the left): letters, then
        a turn out of the row, or a 3' end. Returns (path, exit or None, next free column)."""
        let_idx = ev.letters
        n = len(let_idx)
        cells = [(x0 + x, 0) for x in range(n + 1)]
        let = {k: i for k, i in enumerate(let_idx)}
        if ev.kind == "end":
            cells.append((x0 + n + 1, 0))
            return (cells, let, R, R, "53", (None, "3")), None, x0 + n + 3
        conn = (nt, ev.to)
        edge = self.edge_for(conn, True)
        if edge == "bottom":
            cells += [(x0 + n, 1), (x0 + n, 2)]
        return (cells, let, R, U if edge == "top" else DN, "53", (None, None)), (x0 + n, edge, conn), x0 + n + 1

    def _top_in(self, ev, nt, x0, w):
        """The top line arriving at x0 and running right to the cell's edge (w)."""
        if ev.kind == "start":
            n = len(ev.letters)
            cells = [(x, 0) for x in range(x0, w)]
            let = {len(cells) - n + k: i for k, i in enumerate(ev.letters)}
            return (cells, let, R, R, "53", ("5", None)), None
        conn = (ev.frm, nt)
        edge = self.edge_for(conn, False)
        cells = ([(x0, 2), (x0, 1)] if edge == "bottom" else []) + [(x, 0) for x in range(x0, w)]
        return (cells, {}, U if edge == "bottom" else DN, R, "53", (None, None)), (x0, edge, conn)

    def _bot_out(self, ev, nt, x0):
        """The bottom line leaving at x0 (moving left from the helix on the right)."""
        n = len(ev.letters)
        cells = [(x0 - x, 2) for x in range(n + 1)]
        let = {k: i for k, i in enumerate(ev.letters)}
        if ev.kind == "end":
            cells.append((x0 - n - 1, 2))
            return (cells, let, L, L, "53", (None, "3")), None, x0 - n - 3
        conn = (nt, ev.to)
        edge = self.edge_for(conn, True)
        if edge == "top":
            cells += [(x0 - n, 1), (x0 - n, 0)]
        return (cells, let, L, DN if edge == "bottom" else U, "53", (None, None)), (x0 - n, edge, conn), x0 - n - 1

    def _bot_in(self, ev, nt, x0):
        """The bottom line arriving at x0 and running left to column 0."""
        if ev.kind == "start":
            n = len(ev.letters)
            cells = [(x, 2) for x in range(x0, -1, -1)]
            let = {len(cells) - n + k: i for k, i in enumerate(ev.letters)}
            return (cells, let, L, L, "53", ("5", None)), None
        conn = (ev.frm, nt)
        edge = self.edge_for(conn, False)
        cells = ([(x0, 0), (x0, 1)] if edge == "top" else []) + [(x, 2) for x in range(x0, -1, -1)]
        return (cells, {}, DN if edge == "top" else U, L, "53", (None, None)), (x0, edge, conn)

    @staticmethod
    def _need_out(ev):
        return len(ev.letters) + (3 if ev.kind == "end" else 1)

    @staticmethod
    def _need_in(ev):
        return len(ev.letters) + 3 if ev.kind == "start" else 2

    def _through(self, A, B, j):
        """A junction the lines pass: each continues, or leaves and another strand arrives."""
        top, bot = j["top"], j["bottom"]
        wt = len(top.letters) + 1 if top.kind == "cont" else self._need_out(top) + self._need_in(j["top_in"])
        wb = len(bot.letters) + 1 if bot.kind == "cont" else self._need_out(bot) + self._need_in(j["bottom_in"])
        # top-line turns in the left columns, bottom-line turns in the right ones
        w = wt + wb if (top.kind != "cont" and bot.kind != "cont") else max(wt, wb)
        paths, exits = [], []
        if top.kind == "cont":
            let = {k: i for k, i in enumerate(top.letters)}
            paths.append(([(x, 0) for x in range(w)], let, R, R, "53", (None, None)))
        else:
            p, e, nxt = self._top_out(top, A.top()[-1], 0)
            paths.append(p)
            exits += [e] if e else []
            p, e = self._top_in(j["top_in"], B.top()[0], nxt, w)
            paths.append(p)
            exits += [e] if e else []
        if bot.kind == "cont":
            let = {k: i for k, i in enumerate(bot.letters)}
            paths.append(([(x, 2) for x in range(w - 1, -1, -1)], let, L, L, "53", (None, None)))
        else:
            p, e, nxt = self._bot_out(bot, B.bottom()[0], w - 1)
            paths.append(p)
            exits += [e] if e else []
            p, e = self._bot_in(j["bottom_in"], A.bottom()[-1], nxt)
            paths.append(p)
            exits += [e] if e else []
        return self.cell(paths), exits, w

    def left_end(self, row):
        """The cell before the row's first helix: a hairpin loop, or the bottom line leaving /
        ending and the top line arriving / starting."""
        ev = row.left["bottom"]
        if ev.kind == "cont":
            return [self._cap_piece(ev.letters, right_end=False)]
        return self._open_left(row.segs[0], ev, row.left["top_in"])

    def _open_left(self, seg, ev, tin):
        """Before `seg`: its bottom line leaving or ending (`ev`), its top line arriving or
        starting (`tin`)."""
        w = self._need_out(ev) + self._need_in(tin)
        paths, exits = [], []
        p, e, nxt = self._bot_out(ev, seg.bottom()[0], w - 1)
        paths.append(p)
        exits += [e] if e else []
        p, e = self._top_in(tin, seg.top()[0], 0, w)
        paths.append(p)
        exits += [e] if e else []
        return [(self.cell(paths), exits, w)]

    def right_end(self, row):
        """The cell after the row's last helix."""
        ev = row.right["top"]
        if ev.kind == "cont":
            return [self._cap_piece(ev.letters, right_end=True)]
        return self._open_right(row.segs[-1], ev, row.right["bottom_in"])

    def _open_right(self, seg, ev, bin_):
        """After `seg`: its top line leaving or ending (`ev`), its bottom line arriving or
        starting (`bin_`)."""
        w = self._need_out(ev) + self._need_in(bin_)
        paths, exits = [], []
        p, e, nxt = self._top_out(ev, seg.top()[-1], 0)
        paths.append(p)
        exits += [e] if e else []
        p, e = self._bot_in(bin_, seg.bottom()[-1], w - 1)
        paths.append(p)
        exits += [e] if e else []
        return [(self.cell(paths), exits, w)]


# ---------------------------------------------------------------- kissing loops

class KissingLoops:
    """The design's loops as pyFuRNAce cells. A hairpin half (a 180KL's or 120KL's, or a
    bKL's hairpin half) is a kissing-loop cell at its helix end; both halves of a formed
    180KL between two stems of one row are one KissingDimer; a bKL's strand half carries
    its pairing on the drawn strand holding it."""

    def __init__(self, d, flat_db, loops, formed_keys):
        self.d, self.db = d, flat_db
        self.loops = []
        for n, l in enumerate(loops):
            e = dict(l, pk=str(n + 1), n=n, formed=(tuple(l["fwd"]), tuple(l["rev"])) in formed_keys)
            e["hairpin_side"] = pb.hairpin_side(flat_db, l) if l["class"] == "bKL" else None
            self.loops.append(e)
        self.placed = {}      # loop n -> set of sides written

    def _hairpin_half(self, letters):
        """(loop, side, kiss range) when `letters` is a hairpin loop holding a loop's half."""
        L = set(letters)
        for l in self.loops:
            for side in ("fwd", "rev"):
                a, b = l[side]
                if not set(range(a, b + 1)) <= L:
                    continue
                if l["class"] in pb.HAIRPIN_CLASSES or (l["class"] == "bKL" and side == l["hairpin_side"]):
                    span, why = pb.hairpin_loop(self.db, a, b, l["class"])
                    if why is None and list(range(span[0], span[1] + 1)) == list(letters):
                        return l, side
        return None, None

    def _loop_letters(self, m, k, letters):
        want = "".join(self.d.seq[i] for i in letters)
        if str(m[k].sequence) != want:
            m[k].sequence = want
            m.autopairing = False

    def half(self, letters, open_left):
        l, side = self._hairpin_half(letters)
        if l is None:
            return None
        a, b = l[side]
        make = kl.KissingLoop120 if l["class"] == "120KL" else kl.KissingLoop180
        m = make(open_left=open_left, sequence=self.d.seq[a:b + 1], pk_index=l["pk"] + ("" if side == "fwd" else "'"))
        self._loop_letters(m, 0, letters)
        self.placed.setdefault(l["n"], set()).add(side)
        return m

    def dimer(self, left, right):
        la, sa = self._hairpin_half(left)
        lb, sb = self._hairpin_half(right)
        if la is None or la is not lb or sa == sb or not la["formed"] or la["class"] != "180KL":
            return None
        a, b = la[sa]
        m = kl.KissingDimer(sequence=self.d.seq[a:b + 1], pk_index=la["pk"])
        self._loop_letters(m, 0, left)
        self._loop_letters(m, 1, right)
        self.placed.setdefault(la["n"], set()).update({sa, sb})
        return m

    def strand_halves(self, origami):
        """Put each bKL's strand half's pairing on the drawn strand holding it."""
        for l in self.loops:
            if l["class"] != "bKL" or l["hairpin_side"] is None:
                continue
            side = "rev" if l["hairpin_side"] == "fwd" else "fwd"
            if l["hairpin_side"] not in self.placed.get(l["n"], set()):
                continue
            a, b = l[side]
            k = self.d.seq[a:b + 1]
            hp = kl.KissingLoop180(sequence=self.d.seq[l[l["hairpin_side"]][0]:l[l["hairpin_side"]][1] + 1], pk_index="0")
            e = hp[0].pk_info
            for row in origami._matrix:
                for m in row:
                    if getattr(m, "_nts", None) is None:
                        continue
                    for s, nts in enumerate(m._nts):
                        if a in nts and nts[nts.index(a):nts.index(a) + len(k)] == list(range(a, b + 1)):
                            off = nts.index(a)
                            m[s].pk_info = {"id": [l["pk"] + ("" if side == "fwd" else "'")], "ind_fwd": [(off, off + len(k) - 1)],
                                            "E": e["E"], "dE": e["dE"]}
                            self.placed[l["n"]].add(side)

    def report(self):
        written, left = [], []
        for l in self.loops:
            got = self.placed.get(l["n"], set())
            row = {"loop": l["n"], "class": l["class"], "fwd": l["fwd"], "rev": l["rev"], "formed": l["formed"]}
            (written if got == {"fwd", "rev"} else left).append(row if got == {"fwd", "rev"} else dict(row, sides=sorted(got)))
        return written, left


# ---------------------------------------------------------------- the whole layout

def build_rows(d, rows, conns, P, kls, tall=False):
    """Every row's cells, its exits in row coordinates, its width and pad: a row with a cell
    taller than three lines (a KissingDimer) is built again with its drawn cells padded.
    `tall` pads every row so: a row drawn at three lines breaks in pyFuRNAce when a four-line
    cell (a kissing-loop half) is put in it, as pyFuRNAce carries a corner on to the taller
    row's edge but not a strand crossing it there."""
    out = []
    for r, row in enumerate(rows):
        for pad in ((1,) if tall else (0, 1)):
            b = _build_row(d, row, r, conns, P, kls, pad)
            if max(m.num_lines for m in b["cells"]) <= 3 + 2 * pad:
                break
        out.append(b)
    return out


def _build_row(d, row, r, conns, P, kls, pad):
    cb = CellBuilder(d, conns, P, r, kls, pad)
    cells, exits, x = [], [], 0

    def add(m, ex, w):
        nonlocal x
        cells.append(m)
        exits.extend((x + e[0], e[1], e[2]) for e in ex)
        x += w

    for piece in cb.left_end(row):
        add(*piece)
    for k, seg in enumerate(row.segs):
        m = stem_cell(d, seg)
        add(m, [], m.num_char)
        if k + 1 < len(row.segs):
            for piece in cb.junction(seg, row.segs[k + 1], row.joins[k]):
                add(*piece)
    for piece in cb.right_end(row):
        add(*piece)
    return {"cells": cells, "exits": exits, "width": x, "pad": pad}


def bus_cell(lanes, pad=0):
    """Vertical pass-throughs, one per (conn, downward): drawn in the strand's direction,
    through the whole height of the row."""
    paths = []
    H = 3 + 2 * pad
    for x, (conn, down) in enumerate(lanes):
        cells = [(x, y) for y in range(H)] if down else [(x, y) for y in range(H - 1, -1, -1)]
        paths.append((cells, {}, DN if down else U, DN if down else U, "53", (None, None)))
    return cell(paths)


def routing_cell(top, bottom, arcs, flow_down):
    """A routing row: `top` {conn: x} on its top edge, `bottom` {conn: x} on its bottom edge,
    `arcs` {conn: (x_from, x_to)} both on the bottom edge (a strand back to the row below).
    `flow_down[conn]`: the strand runs from the top edge to the bottom."""
    straight = [c for c in top if c in bottom and top[c] == bottom[c]]
    bent = [c for c in top if c in bottom and top[c] != bottom[c]]
    # lane order: c's top vertical ends above any lane whose bottom vertical shares its column
    x_top = {c: top[c] for c in bent}
    x_bot = {c: bottom[c] for c in bent}
    for c, (x1, x2) in arcs.items():
        x_bot[c] = (x1, x2)
    items = bent + list(arcs)
    before = defaultdict(set)   # c must have a lower (higher on screen) lane than each in before[c]
    bot_cols = defaultdict(list)
    for c in items:
        xs = x_bot[c] if isinstance(x_bot[c], tuple) else (x_bot[c],)
        for x in xs:
            bot_cols[x].append(c)
    for c in bent:
        for other in bot_cols.get(x_top[c], []):
            if other != c:
                before[c].add(other)
    # topological order (Kahn)
    indeg = {c: 0 for c in items}
    for c in items:
        for o in before[c]:
            indeg[o] += 1
    ready = [c for c in items if indeg[c] == 0]
    lanes = []
    while ready:
        c = ready.pop(0)
        lanes.append(c)
        for o in before[c]:
            indeg[o] -= 1
            if indeg[o] == 0:
                ready.append(o)
    # A cycle (two strands swapping columns exactly): the strands left in it take a dogleg,
    # down to a lane above all others, across to a spare column past the rows' ends, down to a
    # lane below all others, and across to their column.
    dog = [c for c in items if c not in lanes]
    for c in dog:
        if c in arcs:
            raise LayoutError("routing: a strand back to its own row caught in a cycle")
    width = max([x for x in top.values()] + [x for x in bottom.values()] + [0]) + 1
    H = len(lanes) + 2 * len(dog) + 2
    y_of = {c: k + 1 + len(dog) for k, c in enumerate(lanes)}
    paths = []
    for k, c in enumerate(dog):
        x1, x2, xf = x_top[c], x_bot[c], width + k
        ya, yb = 1 + k, H - 2 - k
        cells = ([(x1, t) for t in range(0, ya + 1)] + [(x, ya) for x in range(x1 + 1, xf)]
                 + [(xf, t) for t in range(ya, yb + 1)] + [(x, yb) for x in range(xf - 1, x2, -1)]
                 + [(x2, t) for t in range(yb, H)])
        first, last = DN, DN
        if not flow_down[c]:
            cells, first, last = cells[::-1], U, U
        paths.append((cells, {}, first, last, "53", (None, None)))
    bent = [c for c in bent if c not in dog]
    for c in straight:
        x = top[c]
        cells = [(x, y) for y in range(H)]
        if not flow_down[c]:
            cells = cells[::-1]
        mv = DN if flow_down[c] else U
        paths.append((cells, {}, mv, mv, "53", (None, None)))
    for c in bent:
        x1, x2, y = x_top[c], x_bot[c], y_of[c]
        sx = 1 if x2 > x1 else -1
        cells = [(x1, t) for t in range(0, y + 1)] + [(x, y) for x in range(x1 + sx, x2, sx)] + [(x2, t) for t in range(y, H)]
        first, last = DN, DN
        if not flow_down[c]:
            cells, first, last = cells[::-1], U, U
        paths.append((cells, {}, first, last, "53", (None, None)))
    for c, (x1, x2) in arcs.items():
        y = y_of[c]
        sx = 1 if x2 > x1 else -1
        cells = [(x1, t) for t in range(H - 1, y - 1, -1)] + [(x, y) for x in range(x1 + sx, x2, sx)] + [(x2, t) for t in range(y, H)]
        paths.append((cells, {}, U, DN, "53", (None, None)))
    return cell(paths), H


def assemble(d, rows, conns, order, kls, tall=False):
    """The origami: rows in `order` with bus pass-throughs and routing rows between; `tall`
    as in `build_rows`."""
    P = {r: k for k, r in enumerate(order)}
    built = build_rows(d, rows, conns, P, kls, tall)
    # bus lanes: a connection passes every row strictly between its two rows
    passing = defaultdict(list)
    for conn, (ra, rb) in sorted(conns.items()):
        if ra == rb:
            continue
        lo, hi = sorted((P[ra], P[rb]))
        down = P[ra] < P[rb]
        for p in range(lo + 1, hi):
            passing[order[p]].append((conn, down))
    for r, lanes in passing.items():
        b = built[r]
        x0 = b["width"]
        b["cells"].append(bus_cell(lanes, b["pad"]))
        for k, (conn, down) in enumerate(lanes):
            b["exits"].append((x0 + k, "top", conn))
            b["exits"].append((x0 + k, "bottom", conn))
        b["width"] += len(lanes)
    matrix, routing = [], 0
    for p, r in enumerate(order):
        if p > 0:
            u = order[p - 1]
            up_bot = {c: x for x, e, c in built[u]["exits"] if e == "bottom"}
            lo_top_all = [(x, c) for x, e, c in built[r]["exits"] if e == "top"]
            arcs, lo_top = {}, {}
            for x, c in lo_top_all:
                if conns[c][0] == conns[c][1] == r:
                    arcs.setdefault(c, []).append(x)
                else:
                    lo_top[c] = x
            arcs = {c: tuple(xs) for c, xs in arcs.items()}
            flow = {c: P[conns[c][0]] < P[conns[c][1]] for c in up_bot}
            same = sorted(up_bot, key=up_bot.get) == sorted(lo_top, key=lo_top.get)
            if set(up_bot) != set(lo_top):
                raise LayoutError(f"gap above row {r}: strands on one side only")
            if not same or arcs:
                cellm, _ = routing_cell(up_bot, lo_top, arcs, flow)
                matrix.append([cellm])
                routing += 1
        elif any(e == "top" for _, e, _ in built[r]["exits"]):
            # strands back to the first row: a routing row above it
            top_all = [(x, c) for x, e, c in built[r]["exits"] if e == "top"]
            arcs = defaultdict(list)
            for x, c in top_all:
                arcs[c].append(x)
            cellm, _ = routing_cell({}, {}, {c: tuple(xs) for c, xs in arcs.items()}, {})
            matrix.append([cellm])
            routing += 1
        matrix.append(built[r]["cells"])
    o = pf.Origami(matrix, align="left")
    return o, routing, built


def layout(st, seq, db, loops, pos, tall=False):
    """The origami drawn as rows, and what the drawing did: `st` RNAtwine's stacks, `loops`
    the request's loops, `pos` the design's positions (nm); `tall` draws every row at
    kissing-loop height (`build_rows`).

    Raises LayoutError where a routing row cannot be drawn."""
    formed_keys = {(tuple(k["fwd"]), tuple(k["rev"])) for k in st["kissing_loops"] if k["formed"]}
    loops_formed = [l for l in loops if (tuple(l["fwd"]), tuple(l["rev"])) in formed_keys]
    st, dropped = drop_kiss_segments(st, loops_formed)
    stem_pairs = [p for s in st["segments"] for p in s]
    bkl = set()
    for k in st["kissing_loops"]:
        for l in loops:
            if l["class"] == "bKL" and list(k["fwd"]) == list(l["fwd"]):
                bkl.add(k["key"])
    # only a loop formed in the input joins two stacks; its role does not matter
    joined = {k["key"] for k in st["kissing_loops"] if k["formed"]}
    st = dict(st, bridges=[b for b in st["bridges"] if b["key"] in joined])
    d, rows, notes = rows_of(st, seq, stem_pairs, pos, bkl_keys=bkl)
    conns, _ = connections(rows)
    order = order_rows(len(rows), conns)
    P = {r: k for k, r in enumerate(order)}
    choose_flips(rows, conns, P)
    paired = set(d.partner)
    for row in rows:
        classify(d, row, paired)
    conns, _ = connections(rows)
    plain = "".join(c if c in "()" else "." for c in db.replace("&", ""))
    kls = KissingLoops(d, plain, loops, formed_keys)
    o, routing, _ = assemble(d, rows, conns, order, kls, tall)
    kls.strand_halves(o)
    written, left = kls.report()
    return o, {"rows": len(rows), "routing_rows": routing, "connections": len(conns), "not_drawn": notes,
               "dropped_kiss_segments": len(dropped), "loops_written": len(written), "loops_left": left,
               "written": written, "tall_rows": tall}
