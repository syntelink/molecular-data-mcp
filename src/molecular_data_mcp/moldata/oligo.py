"""Oligo-to-sequence matching against the pinned reference sequences.

This is a thin adapter: the matching itself is done by ``engine.scan_oligo``, the
same code path the ``check_inclusivity`` tool uses, so the repository has one
scanner rather than two that can drift apart.

It keeps the result shape of the earlier standalone implementation, and the two
implementations were checked against each other on all six oligo cases in the
eval set (mismatch counts and the plus-strand coordinate) before this adapter
replaced it.

Tm is reported only when the site is unambiguous; a Tm without its reaction
conditions is not auditable, and the conditions live with the rules.
"""

from __future__ import annotations

import re

from ..engine import reverse_complement, scan_oligo
from ..engine.scan import IUPAC
from . import sources

ACCESSION = re.compile(r"^[A-Z]{1,2}_?[0-9]+\.[0-9]+$")
MIN_LENGTH, MAX_LENGTH = 10, 60


def revcomp(sequence: str) -> str:
    return reverse_complement(sequence)


def _clean(sequence: str, what: str) -> str:
    cleaned = re.sub(r"\s", "", sequence).upper().replace("U", "T")
    bad = set(cleaned) - set(IUPAC)
    if bad:
        raise ValueError(f"{what} has characters that are not IUPAC nucleotide codes: {''.join(sorted(bad))}")
    return cleaned


def _target(target: str) -> tuple[str, str, dict]:
    """Resolve a target: a pinned fixture accession, or a raw sequence."""
    text = target.strip()
    if ACCESSION.match(text):
        try:
            blob = sources._fixture(f"sequences/{text}.fa.gz")
        except sources.NotInFixtures:
            blob = sources._fixture(f"sequences/{text}.fa")
        lines = blob.text().splitlines()
        return text, _clean("".join(lines[1:]), text), blob.provenance(record=lines[0][1:])
    sequence = _clean(text, "target sequence")
    return "inline", sequence, {
        "source": "inline",
        "length": len(sequence),
        "software": sources.software(),
        "reproducible": True,
    }


def _hit(site, oligo_length: int, three_prime_window: int) -> dict:
    distances = [oligo_length - position for position in site.mismatch_positions]
    return {
        "strand": site.strand,
        "start": site.start + 1,  # 1-based, plus strand
        "end": site.start + oligo_length,
        "mismatches": site.mismatches,
        "ambiguous_target_bases": len(site.ambiguous_positions),
        "mismatch_positions_from_5prime": list(site.mismatch_positions),
        "mismatch_distance_from_3prime": distances,
        "three_prime_mismatch": any(distance <= three_prime_window for distance in distances),
        "site_tm_c": site.tm_site_c,
        "tm_drop_c": site.tm_drop_c,
        "site": site.genome_site,
    }


def check(
    oligo: str,
    target: str,
    three_prime_window: int = 5,
    max_mismatches: int = 6,
    seed: int = 8,
) -> dict:
    """Best binding sites of an oligo on either strand of a target.

    ``target`` is a pinned fixture accession such as NC_063383.1, or a raw sequence.
    """
    cleaned = _clean(oligo, "oligo")
    if not MIN_LENGTH <= len(cleaned) <= MAX_LENGTH:
        raise ValueError(f"oligo must be {MIN_LENGTH}-{MAX_LENGTH} nt")
    name, sequence, provenance = _target(target)

    scan = scan_oligo(
        cleaned,
        sequence,
        accession=name,
        seed_length=seed,
        max_mismatches_reported=max_mismatches,
    )
    sites = [scan.best_site, *scan.alternatives] if scan.best_site else []
    hits = [_hit(site, len(cleaned), three_prime_window) for site in sites]

    return {
        "target": name,
        "target_length": len(sequence),
        "oligo": cleaned,
        "oligo_length": len(cleaned),
        "rules": {
            "three_prime_window": three_prime_window,
            "max_mismatches": max_mismatches,
            "seed_length": seed,
            "alignment": (
                "ungapped, both strands, IUPAC-aware on the oligo; target ambiguity codes "
                "are counted separately, never as matches"
            ),
        },
        "found": bool(hits),
        "best": hits[0] if hits else None,
        "sites": hits[:5],
        "evaluable": scan.evaluable,
        "note": scan.note
        or (
            None
            if hits
            else f"No site with <= {max_mismatches} mismatches (seed {seed} nt). "
            "This is not proof of absence for a highly divergent target: lower the seed length to look harder."
        ),
        "provenance": provenance,
    }
