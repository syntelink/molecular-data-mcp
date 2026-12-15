#!/usr/bin/env python3
"""Rebuild fixtures/ from the pinned RCSB PDB snapshot and write fixtures/MANIFEST.json.

Files are copied byte for byte. Chemical components are cut out of the snapshot's
components.cif.gz one data block at a time (the full dictionary is ~110 MB); the
manifest records the SHA-256 of the full dictionary they came from.

    uv run python scripts/build_fixtures.py
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from molecular_data_mcp.moldata import sources  # noqa: E402

FIX = ROOT / "fixtures"
SNAP = sources.SNAPSHOT

ENTRIES = ["4HHB", "1HSG", "1IEP", "3ERT", "1M17", "6LU7", "2RH1", "1STP", "4EIY", "3PBL", "7KHI", "6IG1"]
OBSOLETE = ["6WRD", "5YV4"]
COMPONENTS = ["HEM", "MK1", "STI", "OHT", "AQ4", "CAU", "BTN", "ZMA", "ETQ"]
# Public NCBI RefSeq/GenBank records, copied from syntelink-assaywatch/tests/reference (NCBI efetch, unchanged).
SEQUENCES = {"NC_003310.1": "Monkeypox virus Zaire-96-I-16 (clade I), complete genome",
             "NC_063383.1": "Monkeypox virus MPXV-M5312_HM12_Rivers (clade IIb), complete genome",
             "KT992094.1": "Human respiratory syncytial virus strain A2, complete genome",
             "AF013254.1": "Human respiratory syncytial virus wildtype strain B1, complete genome"}


def fetch(url: str) -> bytes:
    with urllib.request.urlopen(url, timeout=600) as r:
        return r.read()


def main(seq_dir: str | None = None) -> None:
    files = {}

    def put(rel: str, data: bytes, url: str, **extra):
        p = FIX / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)
        files[rel] = {"url": url, "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data), **extra}

    rel = "data/status/obsolete.dat"
    put(rel, fetch(sources.snapshot_url(rel)), sources.snapshot_url(rel))
    for pid in ENTRIES:
        rel = sources.pdb_rel(pid)
        put(rel, fetch(sources.snapshot_url(rel)), sources.snapshot_url(rel))
    for pid in OBSOLETE:
        rel = sources.pdb_rel(pid, obsolete=True)
        put(rel, fetch(sources.snapshot_url(rel)), sources.snapshot_url(rel))

    ccd_url = sources.snapshot_url("data/monomers/components.cif.gz")
    print("downloading", ccd_url, file=sys.stderr)
    ccd = fetch(ccd_url)
    ccd_sha = hashlib.sha256(ccd).hexdigest()
    want = {c: [] for c in COMPONENTS}
    cur = None
    for line in gzip.decompress(ccd).decode().splitlines(keepends=True):
        if line.startswith("data_"):
            cur = line[5:].strip()
        if cur in want:
            want[cur].append(line)
    for comp, lines in want.items():
        if not lines:
            raise SystemExit(f"{comp} not in components.cif")
        put(f"data/monomers/components/{comp}.cif", "".join(lines).encode(), ccd_url,
            extracted_from={"url": ccd_url, "sha256": ccd_sha, "block": f"data_{comp}"})

    if seq_dir:
        for acc, desc in SEQUENCES.items():
            src = next(Path(seq_dir).glob(f"{acc}.fa*"))
            data = src.read_bytes()
            put(f"sequences/{acc}.fa" + (".gz" if src.suffix == ".gz" else ""), data,
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta",
                description=desc)
    else:
        old = json.loads((FIX / "MANIFEST.json").read_text())["files"] if (FIX / "MANIFEST.json").exists() else {}
        files.update({k: v for k, v in old.items() if k.startswith("sequences/")})

    man = {"snapshot": SNAP,
           "snapshot_source": "RCSB PDB weekly snapshot, AWS Open Data Registry (s3://pdbsnapshots)",
           "files": dict(sorted(files.items()))}
    (FIX / "MANIFEST.json").write_text(json.dumps(man, indent=1) + "\n")
    print(f"{len(files)} files", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
