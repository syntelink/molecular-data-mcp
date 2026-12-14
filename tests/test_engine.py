"""Engine tests. All offline, all deterministic."""

from __future__ import annotations

import pytest

from molecular_data_mcp.engine import Rules, call_oligo, reverse_complement, scan_oligo

FORWARD = "GACCCCAAAATCAGCGAAAT"
PROBE = "ACCCCGCATTACGTTTGGTGGACC"
PAD = "TTAGCATCGTACGGATCCATGCATGCAATCGGATCAGCTTACGGATTCAGCATCAGTTACGGATCAGC"


def genome_with(site: str) -> str:
    return PAD + site + PAD


def test_reverse_complement_keeps_ambiguity_codes():
    assert reverse_complement("ACGTRYN") == "NRYACGT"


def test_exact_match_has_no_mismatches():
    scan = scan_oligo(FORWARD, genome_with(FORWARD), accession="X", role="forward")
    assert scan.evaluable
    assert scan.best_site.mismatches == 0
    assert scan.best_site.strand == "+"
    assert call_oligo(scan, Rules())[0] == "match"


def test_oligo_is_found_on_the_minus_strand():
    scan = scan_oligo(FORWARD, genome_with(reverse_complement(FORWARD)), accession="X")
    assert scan.best_site.mismatches == 0
    assert scan.best_site.strand == "-"


def test_one_mid_oligo_mismatch_is_tolerated_by_the_defaults():
    site = FORWARD[:9] + ("G" if FORWARD[9] != "G" else "A") + FORWARD[10:]
    scan = scan_oligo(FORWARD, genome_with(site), accession="X", role="forward")
    assert scan.best_site.mismatches == 1
    verdict, _ = call_oligo(scan, Rules())
    assert verdict == "match"


def test_a_three_prime_terminal_mismatch_fails_a_primer():
    site = FORWARD[:-1] + ("G" if FORWARD[-1] != "G" else "A")
    scan = scan_oligo(FORWARD, genome_with(site), accession="X", role="forward")
    assert scan.best_site.distance_from_three_prime() == 0
    verdict, reason = call_oligo(scan, Rules())
    assert verdict == "no_match"
    assert "3' end" in reason


def test_the_same_mismatch_passes_for_a_probe_because_the_probe_window_is_off_by_default():
    site = PROBE[:-1] + ("G" if PROBE[-1] != "G" else "A")
    scan = scan_oligo(PROBE, genome_with(site), accession="X", role="probe")
    verdict, _ = call_oligo(scan, Rules())
    assert verdict == "match"


def test_turning_the_probe_window_on_changes_that_call():
    site = PROBE[:-1] + ("G" if PROBE[-1] != "G" else "A")
    scan = scan_oligo(PROBE, genome_with(site), accession="X", role="probe")
    verdict, _ = call_oligo(scan, Rules(probe_three_prime_window=5))
    assert verdict == "no_match"


def test_an_ambiguous_base_is_not_evaluable_rather_than_a_match():
    site = FORWARD[:5] + "N" + FORWARD[6:]
    scan = scan_oligo(FORWARD, genome_with(site), accession="X", role="forward")
    assert scan.evaluable is False
    verdict, reason = call_oligo(scan, Rules())
    assert verdict == "not_evaluable"
    assert "ambiguous" in reason


def test_a_degenerate_oligo_still_finds_its_site():
    degenerate = "R" + FORWARD[1:]
    scan = scan_oligo(degenerate, genome_with(FORWARD), accession="X")
    assert scan.best_site.mismatches == 0


def test_missing_site_is_reported_not_guessed():
    scan = scan_oligo(FORWARD, PAD * 3, accession="X")
    assert scan.best_site is None
    verdict, reason = call_oligo(scan, Rules())
    assert verdict == "no_match"
    assert "no binding site" in reason


def mutate(sequence: str, *indexes: int) -> str:
    bases = list(sequence)
    for index in indexes:
        bases[index] = "G" if bases[index] != "G" else "A"
    return "".join(bases)


def test_tm_drop_is_computed_and_grows_with_mismatches():
    scan_one = scan_oligo(FORWARD, genome_with(mutate(FORWARD, 9)), accession="X")
    scan_three = scan_oligo(FORWARD, genome_with(mutate(FORWARD, 1, 10, 18)), accession="X")
    assert scan_one.best_site.tm_drop_c is not None
    assert scan_three.best_site.mismatches == 3
    assert scan_three.best_site.tm_drop_c > scan_one.best_site.tm_drop_c


def test_a_site_with_no_clean_seed_window_is_reported_as_no_site():
    """A documented limit of seed-and-extend: scattered mismatches hide a site.

    Four mismatches spread across a 20-mer leave no unbroken 8-base window, so
    the site is not found at all. The tool reports no site rather than a match,
    which is the safe direction, and seed_length can be lowered to find it.
    """
    scattered = genome_with(mutate(FORWARD, 3, 9, 13, 15))
    assert scan_oligo(FORWARD, scattered, accession="X").best_site is None
    found = scan_oligo(FORWARD, scattered, accession="X", seed_length=4).best_site
    assert found is not None and found.mismatches == 4


def test_scanning_is_deterministic():
    genome = genome_with(FORWARD) + genome_with(FORWARD)
    first = scan_oligo(FORWARD, genome, accession="X")
    second = scan_oligo(FORWARD, genome, accession="X")
    assert first.best_site == second.best_site


def test_unknown_rule_names_are_rejected_loudly():
    with pytest.raises(ValueError, match="unknown rule"):
        Rules.from_dict({"max_mismatch": 2})
