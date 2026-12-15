"""Server-level tests: the tools are registered, described, and fail usefully."""

from __future__ import annotations

import asyncio
import json

from molecular_data_mcp import server

EXPECTED = {
    "list_resources",
    "check_inclusivity",
    "check_exclusivity",
    "validate_criteria",
    "map_mutation_to_structure",
}


def tools():
    return {tool.name: tool for tool in asyncio.run(server.mcp.list_tools())}


def test_every_tool_is_registered():
    assert EXPECTED <= set(tools())


def test_every_tool_description_says_what_it_cannot_answer():
    """A description that only sells the tool is how a model overstates a result."""
    hedges = ("cannot", "not", "never", "ask the user", "experimental")
    for name, tool in tools().items():
        description = (tool.description or "").lower()
        assert len(description) > 120, f"{name} needs a real description"
        assert any(word in description for word in hedges), f"{name} does not state its limits"


def test_an_error_comes_back_as_an_actionable_result_not_a_crash():
    payload = json.loads(server.check_inclusivity(assay_id="no-such-assay"))
    assert "error" in payload
    assert "cdc-2019-ncov-n1" in payload["error"]
    assert "guess" in payload["advice"]


def test_list_resources_reports_the_bundled_set_as_synthetic():
    payload = json.loads(server.list_resources())
    assert payload["assays"]
    assert "demo-sars-cov-2-n1" in payload["bundled_genome_sets"]


def test_a_happy_path_run_round_trips_through_the_server():
    payload = json.loads(server.check_inclusivity(assay_id="cdc-2019-ncov-n1"))
    assert payload["genomes"]["total"] == 11
    assert payload["provenance"]["sources"]
