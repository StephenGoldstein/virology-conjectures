#!/usr/bin/env python3
"""Fetch the 5 public PDB/BFVD structure files required by scripts/pymol/view_*.pml.

Downloads directly from RCSB PDB and the Big Fantastic Virus Database (BFVD,
Kim et al. 2025, PMID:39574394) into the gitignored local cache directories:
  - cache/pdb/{1UBQ,4II3,5V1Y,9WG9}.pdb
  - cache/alphafold/BFVD_V9SDB1.pdb

Usage:
  python3 conjecture-01-viral-ubiquitin-decoy/scripts/pymol/fetch_pymol_structures.py
"""
import urllib.request
from pathlib import Path

CONJ_DIR = Path(__file__).resolve().parents[2]
TARGETS = [
    ("https://files.rcsb.org/download/1UBQ.pdb", CONJ_DIR / "cache/pdb/1UBQ.pdb"),
    ("https://files.rcsb.org/download/4II3.pdb", CONJ_DIR / "cache/pdb/4II3.pdb"),
    ("https://files.rcsb.org/download/5V1Y.pdb", CONJ_DIR / "cache/pdb/5V1Y.pdb"),
    ("https://files.rcsb.org/download/9WG9.pdb", CONJ_DIR / "cache/pdb/9WG9.pdb"),
    ("https://bfvd.steineggerlab.workers.dev/pdb/V9SDB1.pdb", CONJ_DIR / "cache/alphafold/BFVD_V9SDB1.pdb"),
]


def main():
    for url, dst in TARGETS:
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.exists() and dst.stat().st_size > 1000:
            print(f"[cached] {dst.relative_to(CONJ_DIR)} ({dst.stat().st_size:,} B)")
            continue
        req = urllib.request.Request(url, headers={"User-Agent": "virology-conjectures/1.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = resp.read()
        assert len(data) > 1000, f"Unexpectedly small download from {url}"
        dst.write_bytes(data)
        print(f"[saved]  {dst.relative_to(CONJ_DIR)} ({len(data):,} B)")
    print("All 5 PyMOL input structures ready.")


if __name__ == "__main__":
    main()
