#!/usr/bin/env python3
"""Helpers for driving the `rnatwine` CLI: run relaxes and batches, read reports, check
configs against the adopted flags, and compare structures by C1' RMSD.

Standard library only, except `c1_rmsd` (numpy). As a command:

    rnatwine_tools.py report LOG [LOG ...]       the four metrics of each relax log
    rnatwine_tools.py pinned CONFIG [ADOPTED]    [flags] a config sets away from configs/adopted.toml
    rnatwine_tools.py rmsd A B                   superposed C1' RMSD (nm) of two PDB/mmCIF files
    rnatwine_tools.py batch JOBS OUTDIR [-j N]   one relax per line of JOBS: tag<TAB>arguments

The binary is `$RNATWINE_BIN`, else `rnatwine` on PATH, else this repository's
`bin/rnatwine` (from scripts/bundle_macos.sh), else `target/release/rnatwine`.
"""
import os
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

# solve::elastic::STALL_GRAD_RATIO: below this the relax is converged, whatever its label.
CONVERGED_GRAD_RATIO = 6.0e-5
REPO = Path(__file__).resolve().parents[3]  # skills/rnatwine/scripts/ -> the repository


def find_binary():
    """The `rnatwine` binary to run, or raise FileNotFoundError."""
    for cand in (os.environ.get("RNATWINE_BIN"), shutil.which("rnatwine"),
                 str(REPO / "bin" / "rnatwine"), str(REPO / "target" / "release" / "rnatwine")):
        if cand and Path(cand).is_file() and os.access(cand, os.X_OK):
            return cand
    raise FileNotFoundError(
        "no rnatwine binary: set RNATWINE_BIN, put rnatwine on PATH, or "
        "`cargo build --release -p rnatwine-cli` in the repository")


def default_parallel():
    """A conservative number of relaxes to run at once: a third of the cores, at least one.
    Large relaxes and conformer searches use extra threads of their own."""
    return max(1, (os.cpu_count() or 1) // 3)


def parse_report(text):
    """The four metrics and a few useful lines from a `relax` report (stdout + stderr)."""
    def grab(pat, cast=str):
        m = re.search(pat, text, re.M)
        return cast(m.group(1)) if m else None
    out = {
        "energy": grab(r"^energy\s+(\S+)", float),
        "grad_ratio": grab(r"^grad ratio\s+(\S+)", float),
        "termination": grab(r"^termination\s+(\S+)"),
        "iterations": grab(r"^iterations\s+(\d+)", int),
        "hard_clashes": grab(r"^hard clashes\s+(\d+)", int),
        "kl_formed": grab(r"^KL formed\s+(\S+)"),
        "final_stage": grab(r"^final stage\s+(.*)$"),
        "error": grab(r"^Error:?\s*(.*)$"),
    }
    g = out["grad_ratio"]
    out["converged"] = g is not None and g < CONVERGED_GRAD_RATIO
    out["junction_solved"] = grab(r"junction states:\s+(\d+) solved", int)
    out["junction_kept"] = grab(r"^\s+(\S.*?)\s+E\s+\S+\s+grad ratio\s+\S+\s+<- kept")
    out["junction_unsearched"] = re.findall(r"junction (\[[\d, ]+\]) kept as drawn", text)
    out["facing_offsets"] = grab(r"facing offsets relaxed: ([^;]*; kept [\d.]+ nm)")
    out["ring_start_kept"] = grab(r"ring starts relaxed: .*?; kept the (.*?), the lowest")
    out["symmetry"] = grab(r"^symmetry\s+(solved as a C\d+ ring|not solved as a ring)")
    out["gradient_asymmetry"] = grab(r"^symmetry\s+solved as.*?gradient asymmetry (\S+)", float)
    out["copies_alike"] = None if out["symmetry"] is None else "COPIES NOT MODELLED ALIKE" not in text
    return out


def relax_argv(design, args=(), binary=None):
    """`rnatwine relax ARGS DESIGN` as an argv list; `args` a string or a sequence."""
    if isinstance(args, str):
        args = shlex.split(args)
    return [binary or find_binary(), "relax", *args, str(design)]


def run_relax(design, log, args=(), binary=None):
    """Run one relax, write its report to `log`, return `parse_report` plus `exit` and `log`."""
    r = subprocess.run(relax_argv(design, args, binary), capture_output=True, text=True)
    text = r.stdout + r.stderr
    Path(log).write_text(text)
    res = parse_report(text)
    res.update(exit=r.returncode, log=str(log))
    return res


def run_batch(jobs, outdir, max_parallel=None, binary=None):
    """Run `jobs` = [(tag, design, args), ...], at most `max_parallel` at once (default
    `default_parallel()`), each report in OUTDIR/<tag>.log; one result dict per job, in order.
    Tell the user how many runs and how long before starting a batch."""
    from concurrent.futures import ThreadPoolExecutor
    Path(outdir).mkdir(parents=True, exist_ok=True)
    b = binary or find_binary()

    def one(job):
        tag, design, args = job
        res = run_relax(design, Path(outdir) / f"{tag}.log", args, b)
        res["tag"] = tag
        return res

    with ThreadPoolExecutor(max_workers=max_parallel or default_parallel()) as ex:
        return list(ex.map(one, jobs))


def _flags_table(path):
    try:
        import tomllib
    except ImportError:  # Python < 3.11
        import tomli as tomllib
    with open(path, "rb") as fh:
        return tomllib.load(fh).get("flags", {})


def pinned_flags(config, adopted=None):
    """{flag: (config's value, adopted value)} for every [flags] key the config sets to
    something other than configs/adopted.toml. A config should name only what it changes; a
    full dump freezes the defaults of the day it was written."""
    adopted = adopted or REPO / "configs" / "adopted.toml"
    a, c = _flags_table(adopted), _flags_table(config)
    return {k: (v, a.get(k)) for k, v in c.items() if a.get(k) != v}


# One mmCIF token: a quoted value (a quote closes only before whitespace, so C1' is one bare
# token) or a run of non-space characters.
_CIF_TOKEN = re.compile(r"""'(?:[^']|'(?!\s))*'(?=\s|$)|"(?:[^"]|"(?!\s))*"(?=\s|$)|\S+""")


def _cif_fields(line):
    out = []
    for t in _CIF_TOKEN.findall(line):
        out.append(t[1:-1] if len(t) > 1 and t[0] in "'\"" and t[-1] == t[0] else t)
    return out


def _is_c1(name):
    """Whether an atom name is C1' in any convention: `C1'`, or the older `C1*`."""
    return name.strip().replace("*", "'") == "C1'"


def _c1_atoms(path):
    """[(chain, residue number, x, y, z)] of the C1' atoms of a PDB or mmCIF file, in file
    order, Angstrom. Reads `C1*` as `C1'`, the first model only, and one alternate location
    per residue (blank or the first seen), as the Rust reader does."""
    text = Path(path).read_text()
    out, seen = [], set()

    def keep(chain, resnum, icode, alt, xyz):
        key = (chain, resnum, icode)
        if key in seen:
            return
        seen.add(key)
        out.append((chain, resnum, *xyz))

    if str(path).lower().endswith((".cif", ".mmcif")):
        cols, rows, in_loop, model = [], False, False, None
        for line in text.splitlines():
            if line.startswith("loop_"):
                cols, in_loop, rows = [], True, False
                continue
            if in_loop and line.startswith("_atom_site."):
                cols.append(line.split(".", 1)[1].strip())
                continue
            if in_loop and cols and cols[0] and line.startswith(("ATOM", "HETATM")):
                rows = True
                f = _cif_fields(line)
                d = dict(zip(cols, f))
                m = d.get("pdbx_PDB_model_num", "1")
                model = m if model is None else model
                if m != model:
                    continue
                name = d.get("label_atom_id", d.get("auth_atom_id", ""))
                if _is_c1(name):
                    icode = d.get("pdbx_PDB_ins_code", "?")
                    keep(d.get("auth_asym_id", d.get("label_asym_id")),
                         int(d.get("auth_seq_id", d.get("label_seq_id", "0"))),
                         "" if icode in ("?", ".") else icode,
                         d.get("label_alt_id", "."),
                         (float(d["Cartn_x"]), float(d["Cartn_y"]), float(d["Cartn_z"])))
            elif in_loop and rows and not line.startswith(("ATOM", "HETATM")):
                in_loop = False
    else:
        for line in text.splitlines():
            if line.startswith("ENDMDL"):
                break
            if line.startswith(("ATOM", "HETATM")) and _is_c1(line[12:16]):
                keep(line[21], int(line[22:26]), line[26:27].strip(), line[16:17],
                     (float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return out


def c1_rmsd(a, b):
    """Superposed C1' RMSD, nm, of two structures with the same residues in the same order
    (as for a model and the experimental structure it was imported from)."""
    import numpy as np
    A = np.array([r[2:] for r in _c1_atoms(a)])
    B = np.array([r[2:] for r in _c1_atoms(b)])
    if len(A) != len(B) or len(A) < 3:
        raise ValueError(f"C1' counts differ or too few: {len(A)} against {len(B)}")
    A0, B0 = A - A.mean(0), B - B.mean(0)
    U, _, Vt = np.linalg.svd(A0.T @ B0)
    d = np.sign(np.linalg.det(U @ Vt))
    R = U @ np.diag([1.0, 1.0, d]) @ Vt
    return float(np.sqrt((((A0 @ R) - B0) ** 2).sum(1).mean())) / 10.0


def _main(argv):
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    cmd, rest = argv[0], argv[1:]
    if cmd == "report":
        print("log\tenergy\tgrad_ratio\tconverged\thard_clashes\tkl_formed\ttermination")
        for log in rest:
            r = parse_report(Path(log).read_text())
            print("\t".join(str(x) for x in (log, r["energy"], r["grad_ratio"], r["converged"],
                                             r["hard_clashes"], r["kl_formed"], r["termination"])))
        return 0
    if cmd == "pinned":
        diff = pinned_flags(*rest[:2])
        for k, (v, a) in sorted(diff.items()):
            print(f"{k} = {v!r}  (adopted: {a!r})")
        return 0
    if cmd == "rmsd":
        print(f"{c1_rmsd(rest[0], rest[1]):.3f}")
        return 0
    if cmd == "batch":
        n = int(rest[rest.index("-j") + 1]) if "-j" in rest else None
        jobs = []
        for line in Path(rest[0]).read_text().splitlines():
            if line.strip() and not line.startswith("#"):
                tag, args = line.split("\t", 1)
                parts = shlex.split(args)
                jobs.append((tag, parts[-1], parts[:-1]))
        for r in run_batch(jobs, rest[1], n):
            print(f"{r['tag']}\texit {r['exit']}\tE {r['energy']}\tgrad {r['grad_ratio']}\t"
                  f"clashes {r['hard_clashes']}\tKL {r['kl_formed']}")
        return 0
    print(f"unknown command {cmd!r}\n{__doc__}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(_main(sys.argv[1:]))
