"""check_inclusivity and check_exclusivity.

Inclusivity asks: do these oligos still match the genomes of the organism the
assay is supposed to detect? Exclusivity asks the mirror question about
organisms it is not supposed to detect. Both run the same engine over a
different genome set, so they cannot disagree with each other.
"""

from __future__ import annotations

from collections import Counter

from ..engine import Rules, scan_oligo, score_genome
from ..engine.score import DEFAULT_MAX_AMPLICON_BP
from ..provenance import SEQUENCE_CLAIM_LIMITS, Provenance, SourceRecord
from ..sources.genomes import Genome, load_genome_set
from .assays import Assay, load_assay

MIN_GENOMES_FOR_A_PERCENTAGE = 10


def _scan_all(assay: Assay, genomes: list[Genome], rules: Rules, max_amplicon_bp: int):
    for genome in genomes:
        scans = []
        for oligo in assay.oligos:
            scans.append(
                (
                    scan_oligo(
                        oligo["seq"],
                        genome.sequence,
                        accession=genome.accession,
                        oligo_name=oligo["name"],
                        role=oligo["role"],
                        seed_length=rules.seed_length,
                        max_mismatches_reported=rules.max_mismatches_reported,
                        reaction=dict(rules.reaction),
                    ),
                    oligo,
                )
            )
        yield score_genome(genome.accession, scans, rules, max_amplicon_bp)


def _oligo_summary(results) -> list[dict]:
    """Per-oligo roll-up. This is the part a single percentage hides."""
    buckets: dict[str, dict] = {}
    for genome_result in results:
        for oligo in genome_result.oligos:
            bucket = buckets.setdefault(
                oligo.name,
                {
                    "oligo": oligo.name,
                    "role": oligo.role,
                    "amplicon": oligo.amplicon,
                    "match": 0,
                    "no_match": 0,
                    "not_evaluable": 0,
                    "worst_tm_drop_c": None,
                    "mismatch_counts": Counter(),
                    "failing_accessions": [],
                    "reasons": Counter(),
                },
            )
            bucket[oligo.verdict] += 1
            if oligo.mismatches is not None:
                bucket["mismatch_counts"][oligo.mismatches] += 1
            if oligo.tm_drop_c is not None:
                current = bucket["worst_tm_drop_c"]
                if current is None or oligo.tm_drop_c > current:
                    bucket["worst_tm_drop_c"] = oligo.tm_drop_c
            if oligo.verdict == "no_match":
                bucket["failing_accessions"].append(genome_result.accession)
                bucket["reasons"][oligo.reason] += 1

    summary = []
    for bucket in buckets.values():
        evaluated = bucket["match"] + bucket["no_match"]
        bucket["evaluated"] = evaluated
        bucket["percent_matching"] = (
            round(100.0 * bucket["match"] / evaluated, 2) if evaluated else None
        )
        bucket["mismatch_counts"] = {str(k): v for k, v in sorted(bucket["mismatch_counts"].items())}
        bucket["failing_accessions"] = sorted(bucket["failing_accessions"])[:50]
        bucket["top_reasons"] = [
            {"reason": reason, "genomes": count} for reason, count in bucket["reasons"].most_common(3)
        ]
        del bucket["reasons"]
        summary.append(bucket)
    return sorted(summary, key=lambda b: (b["amplicon"], b["role"], b["oligo"]))


def check_inclusivity(
    assay_id: str = "",
    oligos: list[dict] | None = None,
    genome_set: str = "bundled:demo-sars-cov-2-n1",
    released_after: str = "",
    released_before: str = "",
    max_genomes: int = 200,
    rules: dict | None = None,
    max_amplicon_bp: int = DEFAULT_MAX_AMPLICON_BP,
) -> dict:
    """Score an assay's oligos against a set of genomes."""
    assay = load_assay(assay_id, oligos)
    rule_set = Rules.from_dict(rules)
    genomes, source = load_genome_set(
        genome_set,
        released_after=released_after,
        released_before=released_before,
        max_genomes=max_genomes,
    )

    provenance = Provenance(
        inputs={
            "assay_id": assay.assay_id,
            "genome_set": genome_set,
            "released_after": released_after,
            "released_before": released_before,
            "rules": rule_set.as_dict(),
            "max_amplicon_bp": max_amplicon_bp,
        }
    )
    provenance.add(source)
    if assay.reference_url:
        provenance.add(
            SourceRecord(name=f"assay:{assay.assay_id}", url=assay.reference_url, note=assay.source)
        )

    results = list(_scan_all(assay, genomes, rule_set, max_amplicon_bp))
    counts = Counter(result.verdict for result in results)
    evaluable = counts["detected"] + counts["not_detected"]

    payload: dict = {
        "tool": "check_inclusivity",
        "assay": assay.to_json(),
        "genomes": {
            "requested_set": genome_set,
            "total": len(genomes),
            "evaluable": evaluable,
            "detected": counts["detected"],
            "not_detected": counts["not_detected"],
            "not_evaluable": counts["not_evaluable"],
        },
        "percent_detected": round(100.0 * counts["detected"] / evaluable, 2) if evaluable else None,
        "by_oligo": _oligo_summary(results),
        "not_detected_accessions": sorted(
            result.accession for result in results if result.verdict == "not_detected"
        )[:100],
        "not_evaluable_accessions": sorted(
            result.accession for result in results if result.verdict == "not_evaluable"
        )[:100],
        "rules_applied": rule_set.as_dict(),
        "provenance": provenance.to_json(),
    }

    warnings = []
    if evaluable == 0:
        warnings.append("No genome could be evaluated, so there is no percentage to report.")
    elif evaluable < MIN_GENOMES_FOR_A_PERCENTAGE:
        warnings.append(
            f"Only {evaluable} genomes could be evaluated. A percentage from so few records "
            "is not meaningful; widen the window or raise max_genomes."
        )
    if counts["not_evaluable"]:
        warnings.append(
            f"{counts['not_evaluable']} record(s) could not be read at one or more sites and are "
            "excluded from the percentage rather than counted as matches."
        )
    failing = [o for o in payload["by_oligo"] if o["percent_matching"] is not None and o["no_match"]]
    if failing:
        worst = min(failing, key=lambda o: o["percent_matching"])
        warnings.append(
            f"Weakest oligo: {worst['oligo']} ({worst['role']}) matches {worst['percent_matching']}% "
            f"of evaluated genomes. Read the per-oligo table, not the headline figure alone."
        )
    payload["warnings"] = warnings
    return payload


def check_exclusivity(
    assay_id: str = "",
    oligos: list[dict] | None = None,
    genome_set: str = "",
    max_genomes: int = 200,
    rules: dict | None = None,
    max_amplicon_bp: int = DEFAULT_MAX_AMPLICON_BP,
) -> dict:
    """Score an assay's oligos against organisms it should NOT detect."""
    if not genome_set:
        raise ValueError(
            "give genome_set: the near-neighbour organisms to test against, "
            "as bundled:<name>, file:<path> or ncbi:<taxon>"
        )
    payload = check_inclusivity(
        assay_id=assay_id,
        oligos=oligos,
        genome_set=genome_set,
        max_genomes=max_genomes,
        rules=rules,
        max_amplicon_bp=max_amplicon_bp,
    )
    payload["tool"] = "check_exclusivity"
    detected = payload["genomes"]["detected"]
    payload["potential_cross_reactivity"] = detected > 0
    payload["interpretation"] = (
        f"{detected} non-target record(s) would be amplified under these rules. "
        "Treat this as a flag to investigate, not as a cross-reactivity finding: "
        "that needs wet-lab testing."
        if detected
        else "No non-target record in this set would be amplified under these rules."
    )
    payload["provenance"]["claim_limits"] = list(SEQUENCE_CLAIM_LIMITS) + [
        "An exclusivity result covers only the organisms in the genome set you supplied.",
    ]
    return payload
