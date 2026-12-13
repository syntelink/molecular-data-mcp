"""Ungapped oligo-to-sequence matching with IUPAC codes and a 3'-end window.

A small, dependency-free port of the rule set in Syntelink AssayMonitor's scanner
(seed-and-extend, both strands, mismatches counted per oligo position, a mismatch
within N bases of the 3' end flagged). Tm-drop scoring is left out on purpose: it
needs primer3 and reaction conditions, and a number without its conditions is not
auditable.
"""
from __future__ import annotations

import re

from . import sources

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "U": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT",
         "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
ACCESSION = re.compile(r"^[A-Z]{1,2}_?[0-9]+\.[0-9]+$")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def _clean(seq: str, what: str) -> str:
    s = re.sub(r"\s", "", seq).upper().replace("U", "T")
    bad = set(s) - set(IUPAC)
    if bad:
        raise ValueError(f"{what} has characters that are not IUPAC nucleotide codes: {''.join(sorted(bad))}")
    return s


def _target(target: str) -> tuple[str, str, dict]:
    t = target.strip()
    if ACCESSION.match(t):
        try:
            blob = sources._fixture(f"sequences/{t}.fa.gz")
        except sources.NotInFixtures:
            blob = sources._fixture(f"sequences/{t}.fa")
        lines = blob.text().splitlines()
        return t, _clean("".join(lines[1:]), t), blob.provenance(record=lines[0][1:])
    seq = _clean(t, "target sequence")
    return "inline", seq, {"source": "inline", "length": len(seq), "software": sources.software(),
                           "reproducible": True}


def _compare(oligo: str, site: str):
    mm, amb = [], 0
    for i, (o, g) in enumerate(zip(oligo, site)):
        if g not in "ACGT":
            amb += 1
        elif g not in IUPAC[o]:
            mm.append(i)
    return mm, amb


def check(oligo: str, target: str, three_prime_window: int = 5, max_mismatches: int = 6, seed: int = 8) -> dict:
    """Best binding sites of ``oligo`` on either strand of ``target`` (a fixture accession or a raw sequence)."""
    o = _clean(oligo, "oligo")
    if not 10 <= len(o) <= 60:
        raise ValueError("oligo must be 10-60 nt")
    name, g, prov = _target(target)
    n = len(o)
    cands = set()
    for strand, s in (("+", g), ("-", revcomp(g))):
        for off in range(0, n - seed + 1, max(1, seed // 2)):
            kmer = o[off:off + seed]
            variants = [""]
            for ch in kmer:
                variants = [v + b for v in variants for b in IUPAC[ch]]
            if len(variants) > 64:
                continue
            for v in variants:
                i = s.find(v)
                while i != -1:
                    start = i - off
                    if 0 <= start <= len(s) - n:
                        cands.add((strand, start))
                    i = s.find(v, i + 1)
    rc = revcomp(g)
    hits = []
    for strand, start in cands:
        s = g if strand == "+" else rc
        site = s[start:start + n]
        mm, amb = _compare(o, site)
        if len(mm) > max_mismatches:
            continue
        plus_start = start + 1 if strand == "+" else len(g) - (start + n) + 1
        hits.append({
            "strand": strand,
            "start": plus_start,
            "end": plus_start + n - 1,
            "mismatches": len(mm),
            "ambiguous_target_bases": amb,
            "mismatch_positions_from_5prime": [i + 1 for i in mm],
            "mismatch_distance_from_3prime": [n - i for i in mm],
            "three_prime_mismatch": any(n - i <= three_prime_window for i in mm),
            "oligo": o,
            "site": site,
        })
    hits.sort(key=lambda h: (h["mismatches"], h["ambiguous_target_bases"], h["start"], h["strand"]))
    best = hits[0] if hits else None
    return {
        "target": name,
        "target_length": len(g),
        "oligo_length": n,
        "rules": {"three_prime_window": three_prime_window, "max_mismatches": max_mismatches,
                  "alignment": "ungapped, both strands, IUPAC-aware on the oligo; target ambiguity codes "
                               "are counted separately, never as matches"},
        "found": best is not None,
        "best": best,
        "sites": hits[:5],
        "note": None if best else f"No site with <= {max_mismatches} mismatches (seed {seed} nt). "
                                  "This is not proof of absence for highly divergent targets.",
        "provenance": prov,
    }
