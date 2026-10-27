#!/usr/bin/env python3
"""Download the reference structures and maps named in references.csv (RCSB mmCIF, EMDB maps).

The library ships no deposit files; this fetches them into ./reference/ (or --out DIR):
<PDB>.cif from RCSB and emd_<N>.map.gz from EMDB. An EMDB column left empty is looked up from the RCSB
entry's related EMDB IDs. Existing files are kept. Usage: python fetch_references.py [--out DIR] [--dry-run]
"""
import argparse, csv, json, os, sys, urllib.request

RCSB_CIF = "https://files.rcsb.org/download/{pdb}.cif"
RCSB_ENTRY = "https://data.rcsb.org/rest/v1/core/entry/{pdb}"
EMDB_MAP = "https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-{n}/map/emd_{n}.map.gz"


def related_emdb(pdb):
    with urllib.request.urlopen(RCSB_ENTRY.format(pdb=pdb), timeout=60) as r:
        entry = json.load(r)
    ids = entry.get("rcsb_entry_container_identifiers", {}).get("emdb_ids", []) or []
    return [i for i in ids if i.startswith("EMD-")]


def fetch(url, dest, dry):
    if os.path.exists(dest):
        print("kept   ", dest); return
    print("fetch  ", url, "->", dest)
    if not dry:
        tmp = dest + ".part"
        urllib.request.urlretrieve(url, tmp)
        os.replace(tmp, dest)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default="reference")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, a.out) if not os.path.isabs(a.out) else a.out
    os.makedirs(out, exist_ok=True)
    pdbs, emdbs = set(), set()
    for r in csv.DictReader(open(os.path.join(here, "references.csv"))):
        if r["pdb"]:
            pdbs.add(r["pdb"].upper())
        if r["emdb"]:
            emdbs.add(r["emdb"])
        elif r["pdb"] and not a.dry_run:
            emdbs.update(related_emdb(r["pdb"].upper()))
    for p in sorted(pdbs):
        fetch(RCSB_CIF.format(pdb=p), os.path.join(out, f"{p}.cif"), a.dry_run)
    for e in sorted(emdbs):
        n = e.split("-")[1]
        fetch(EMDB_MAP.format(n=n), os.path.join(out, f"emd_{n}.map.gz"), a.dry_run)
    return 0


if __name__ == "__main__":
    sys.exit(main())
