"""Tool tests. Offline, against the bundled synthetic demo genome set."""

from __future__ import annotations

import pytest

from molecular_data_mcp.tools.assays import AssayError, list_assays, load_assay
from molecular_data_mcp.tools.criteria import validate_criteria
from molecular_data_mcp.tools.inclusivity import check_exclusivity, check_inclusivity
from molecular_data_mcp.tools.structure import Mutation, StructureError, _parse_best_structures

DEMO = "bundled:demo-sars-cov-2-n1"


@pytest.fixture(scope="module")
def result():
    return check_inclusivity(assay_id="cdc-2019-ncov-n1", genome_set=DEMO)


def test_the_bundled_assay_loads():
    assert any(a["assay_id"] == "cdc-2019-ncov-n1" for a in list_assays())
    assay = load_assay("cdc-2019-ncov-n1")
    assert {o["role"] for o in assay.oligos} == {"forward", "reverse", "probe"}


def test_an_unknown_assay_says_what_is_available():
    with pytest.raises(AssayError, match="cdc-2019-ncov-n1"):
        load_assay("no-such-assay")


def test_a_bad_oligo_sequence_is_refused():
    with pytest.raises(AssayError, match="not nucleotides|nucleotides"):
        load_assay(oligos=[{"name": "x", "role": "forward", "seq": "ACGT123"}])


def test_the_demo_run_detects_the_clean_records(result):
    assert result["genomes"]["total"] == 11
    assert result["genomes"]["detected"] == 5  # four perfect plus the tolerated mid-primer mismatch
    assert result["percent_detected"] is not None


def test_the_ambiguous_record_is_not_evaluable_rather_than_detected(result):
    assert "DEMO-008" in result["not_evaluable_accessions"]
    assert "DEMO-008" not in result["not_detected_accessions"]


def test_the_three_prime_mismatch_record_is_not_detected(result):
    assert "DEMO-006" in result["not_detected_accessions"]


def test_every_result_carries_provenance_and_claim_limits(result):
    provenance = result["provenance"]
    assert provenance["engine"]["scoring_version"] >= 1
    assert provenance["sources"][0]["name"].startswith("bundled:")
    assert any("wet-lab" in limit for limit in provenance["claim_limits"])


def test_the_run_is_reproducible(result):
    again = check_inclusivity(assay_id="cdc-2019-ncov-n1", genome_set=DEMO)
    assert again["percent_detected"] == result["percent_detected"]
    assert again["by_oligo"] == result["by_oligo"]
    assert again["provenance"]["input_digest"] == result["provenance"]["input_digest"]


def test_the_per_oligo_breakdown_names_the_weakest_oligo(result):
    """An amplicon-level headline is never higher than its weakest oligo, and the
    weak oligo is named, because that is what an assay team has to act on."""
    rates = [o["percent_matching"] for o in result["by_oligo"] if o["percent_matching"] is not None]
    assert len(rates) == 3
    assert result["percent_detected"] <= min(rates)
    assert any("Weakest oligo" in warning for warning in result["warnings"])


def test_a_small_genome_set_is_called_out_rather_than_reported_as_a_percentage():
    small = check_inclusivity(assay_id="cdc-2019-ncov-n1", genome_set=DEMO, max_genomes=3)
    assert any("not meaningful" in warning for warning in small["warnings"])


def test_changing_a_rule_changes_the_result():
    strict = check_inclusivity(
        assay_id="cdc-2019-ncov-n1", genome_set=DEMO, rules={"max_mismatches": 0}
    )
    assert strict["genomes"]["detected"] < 5
    assert strict["rules_applied"]["max_mismatches"] == 0


def test_an_unknown_rule_is_refused_with_a_usable_message():
    with pytest.raises(ValueError, match="unknown rule"):
        check_inclusivity(assay_id="cdc-2019-ncov-n1", genome_set=DEMO, rules={"max_mismatch": 0})


def test_exclusivity_requires_a_genome_set():
    with pytest.raises(ValueError, match="genome_set"):
        check_exclusivity(assay_id="cdc-2019-ncov-n1")


def test_exclusivity_frames_a_hit_as_something_to_investigate():
    out = check_exclusivity(assay_id="cdc-2019-ncov-n1", genome_set=DEMO)
    assert out["tool"] == "check_exclusivity"
    assert out["potential_cross_reactivity"] is True
    assert "wet-lab" in out["interpretation"]


def test_a_threshold_the_model_invented_is_rejected():
    out = validate_criteria([{"name": "max_mismatches", "value": 2, "origin": "model"}])
    assert out["accepted"] is False
    assert out["ask_the_user"]
    assert "not evidence" in out["rejected_criteria"][0]["why"]


def test_a_threshold_the_user_gave_is_accepted():
    out = validate_criteria([{"name": "max_mismatches", "value": 2, "origin": "user"}])
    assert out["accepted"] is True
    assert out["accepted_criteria"][0]["value"] == 2


def test_published_guidance_needs_a_citation():
    out = validate_criteria([{"name": "three_prime_window", "value": 5, "origin": "published_guidance"}])
    assert out["accepted"] is False
    assert "citation" in out["rejected_criteria"][0]["why"]


def test_no_criteria_at_all_asks_the_user():
    out = validate_criteria([])
    assert out["accepted"] is False
    assert out["ask_the_user"]


def test_mutation_parsing_accepts_both_notations():
    assert Mutation.parse("R203K") == Mutation("R", 203, "K")
    assert Mutation.parse("p.Arg203Lys") == Mutation("R", 203, "K")
    assert Mutation.parse("R203").to_residue == ""
    with pytest.raises(StructureError):
        Mutation.parse("not a mutation")


def test_sifts_parsing_keeps_only_entries_that_cover_the_residue():
    payload = {
        "p0dtc9": [
            {
                "pdb_id": "6yun", "chain_id": "A", "resolution": 1.4,
                "unp_start": 50, "unp_end": 170, "start": {"residue_number": 50},
            },
            {
                "pdb_id": "7cdz", "chain_id": "B", "resolution": 2.0,
                "unp_start": 247, "unp_end": 364, "start": {"residue_number": 1},
            },
        ]
    }
    covering = _parse_best_structures(payload, "p0dtc9", 100)
    assert [entry["pdb_id"] for entry in covering] == ["6YUN"]
    assert covering[0]["author_residue_number"] == 100
