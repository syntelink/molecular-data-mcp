"""Amplicon-level scoring.

A single "percent detected" number hides the thing an assay team needs to see,
which is *which* oligo is drifting. So the genome-level call is built from
amplicons, and the per-oligo detail is always reported beside it.

A genome counts as detected for an amplicon when a forward primer, a reverse
primer and (where the amplicon has one) a probe all match, the primers face
each other on opposite strands, and the product is no longer than
``max_amplicon_bp``.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .rules import Rules, call_oligo
from .scan import OligoScan

DEFAULT_MAX_AMPLICON_BP = 1000


@dataclass
class OligoResult:
    name: str
    role: str
    amplicon: str
    verdict: str
    reason: str
    mismatches: int | None = None
    mismatch_positions: tuple[int, ...] = ()
    distance_from_three_prime: int | None = None
    tm_site_c: float | None = None
    tm_drop_c: float | None = None
    strand: str | None = None
    start: int | None = None

    def to_json(self) -> dict:
        return {
            "oligo": self.name,
            "role": self.role,
            "amplicon": self.amplicon,
            "verdict": self.verdict,
            "reason": self.reason,
            "mismatches": self.mismatches,
            "mismatch_positions": list(self.mismatch_positions),
            "distance_from_3_prime": self.distance_from_three_prime,
            "site_tm_c": self.tm_site_c,
            "tm_drop_c": self.tm_drop_c,
            "strand": self.strand,
            "start": self.start,
        }


@dataclass
class AmpliconResult:
    name: str
    verdict: str
    reason: str
    oligos: list[OligoResult] = field(default_factory=list)
    product_bp: int | None = None


@dataclass
class GenomeResult:
    accession: str
    verdict: str  # "detected", "not_detected", "not_evaluable"
    reason: str
    amplicons: list[AmpliconResult] = field(default_factory=list)

    @property
    def oligos(self) -> list[OligoResult]:
        return [oligo for amplicon in self.amplicons for oligo in amplicon.oligos]


def _result(scan: OligoScan, oligo: dict, rules: Rules) -> OligoResult:
    verdict, reason = call_oligo(scan, rules)
    site = scan.best_site
    return OligoResult(
        name=oligo["name"],
        role=oligo.get("role", "primer"),
        amplicon=str(oligo.get("amplicon", "1")),
        verdict=verdict,
        reason=reason,
        mismatches=site.mismatches if site else None,
        mismatch_positions=site.mismatch_positions if site else (),
        distance_from_three_prime=site.distance_from_three_prime() if site else None,
        tm_site_c=site.tm_site_c if site else None,
        tm_drop_c=site.tm_drop_c if site else None,
        strand=site.strand if site else None,
        start=site.start if site else None,
    )


def _score_amplicon(name: str, results: list[OligoResult], max_amplicon_bp: int) -> AmpliconResult:
    by_role: dict[str, list[OligoResult]] = {}
    for result in results:
        by_role.setdefault(result.role, []).append(result)

    if any(result.verdict == "not_evaluable" for result in results) and not any(
        result.verdict == "no_match" for result in results
    ):
        return AmpliconResult(name, "not_evaluable", "at least one oligo site cannot be read", results)

    failed = [result for result in results if result.verdict != "match"]
    if failed:
        first = failed[0]
        return AmpliconResult(name, "not_detected", f"{first.name}: {first.reason}", results)

    forwards = by_role.get("forward", [])
    reverses = by_role.get("reverse", [])
    if not forwards or not reverses:
        return AmpliconResult(
            name, "detected", "all oligos match (no primer pair geometry to check)", results
        )

    best: tuple[int, OligoResult, OligoResult] | None = None
    for forward in forwards:
        for reverse in reverses:
            if forward.start is None or reverse.start is None:
                continue
            if forward.strand == reverse.strand:
                continue
            start, end = sorted((forward.start, reverse.start))
            product = end - start
            if 0 < product <= max_amplicon_bp and (best is None or product < best[0]):
                best = (product, forward, reverse)

    if best is None:
        return AmpliconResult(
            name,
            "not_detected",
            f"primers match but do not form a product within {max_amplicon_bp} bp",
            results,
        )

    product_bp = best[0]
    probes = by_role.get("probe", [])
    if probes:
        low, high = sorted((best[1].start, best[2].start))
        inside = any(probe.start is not None and low <= probe.start <= high for probe in probes)
        if not inside:
            return AmpliconResult(
                name, "not_detected", "probe site lies outside the product", results, product_bp
            )

    return AmpliconResult(name, "detected", f"product {product_bp} bp", results, product_bp)


def score_genome(
    accession: str,
    scans: list[tuple[OligoScan, dict]],
    rules: Rules,
    max_amplicon_bp: int = DEFAULT_MAX_AMPLICON_BP,
) -> GenomeResult:
    """Combine per-oligo scans for one genome into an amplicon-level call."""
    grouped: dict[str, list[OligoResult]] = {}
    for scan, oligo in scans:
        result = _result(scan, oligo, rules)
        grouped.setdefault(result.amplicon, []).append(result)

    amplicons = [_score_amplicon(name, grouped[name], max_amplicon_bp) for name in sorted(grouped)]

    if any(amplicon.verdict == "detected" for amplicon in amplicons):
        lost = [a.name for a in amplicons if a.verdict == "not_detected"]
        reason = "at least one amplicon detected"
        if lost:
            reason += f"; redundancy lost on amplicon(s) {', '.join(lost)}"
        return GenomeResult(accession, "detected", reason, amplicons)

    if all(amplicon.verdict == "not_evaluable" for amplicon in amplicons):
        return GenomeResult(accession, "not_evaluable", "no amplicon could be read", amplicons)

    failing = [a for a in amplicons if a.verdict == "not_detected"]
    reason = failing[0].reason if failing else "no amplicon detected"
    return GenomeResult(accession, "not_detected", reason, amplicons)
