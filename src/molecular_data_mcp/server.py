"""The MCP server.

Tool descriptions are part of the product here. Each one tells the model what
the tool can and cannot answer, because a tool that quietly returns a number
the model then overstates is worse than no tool at all.
"""

from __future__ import annotations

import json
from typing import Any

from mcp.server.mcpserver import MCPServer

from .sources.genomes import GenomeSetError, list_bundled
from .tools.assays import AssayError, list_assays
from .tools.criteria import validate_criteria as _validate_criteria
from .tools.inclusivity import check_exclusivity as _check_exclusivity
from .tools.inclusivity import check_inclusivity as _check_inclusivity
from .tools.structure import StructureError
from .tools.structure import map_mutation_to_structure as _map_mutation

mcp = MCPServer("molecular-data-mcp")


def _safe(call, **kwargs) -> dict:
    """Turn an expected failure into a result the model can act on."""
    try:
        return call(**kwargs)
    except (AssayError, GenomeSetError, StructureError, ValueError) as error:
        return {
            "error": str(error),
            "advice": "Tell the user what is missing and ask for it. Do not guess a value.",
        }


@mcp.tool()
def list_resources() -> str:
    """List the published assays and the genome sets bundled with this server.

    Start here when you do not know what is available. Bundled genome sets
    marked synthetic are for demonstration and must not be used as evidence
    about a real assay or a real virus population.
    """
    return json.dumps(
        {
            "assays": list_assays(),
            "bundled_genome_sets": list_bundled(),
            "genome_set_formats": {
                "bundled:<name>": "ships with this package, works offline",
                "file:<path>": "a FASTA file or a directory of them on this machine",
                "ncbi:<taxon>": "download from NCBI; needs network access and the datasets CLI",
            },
        },
        indent=2,
    )


@mcp.tool()
def check_inclusivity(
    assay_id: str = "",
    oligos: list[dict[str, Any]] | None = None,
    genome_set: str = "bundled:demo-sars-cov-2-n1",
    released_after: str = "",
    released_before: str = "",
    max_genomes: int = 200,
    rules: dict[str, Any] | None = None,
) -> str:
    """Check whether a PCR assay's oligos still match the genomes it should detect.

    Use this for in-silico inclusivity screening and for monthly variant
    monitoring. Give either assay_id (a published panel bundled here) or
    oligos, a list of {name, role, amplicon, seq} where role is forward,
    reverse or probe.

    What it returns: the share of genomes detected, a per-oligo breakdown with
    mismatch counts and Tm drops, and the accessions behind each group.

    What it cannot tell you: whether the assay actually fails in the lab. This
    is a sequence prediction. Records with ambiguous bases under an oligo are
    reported as not evaluable and are never counted as matches. If the user has
    not given you thresholds, call validate_criteria before applying any.
    """
    return json.dumps(
        _safe(
            _check_inclusivity,
            assay_id=assay_id,
            oligos=oligos,
            genome_set=genome_set,
            released_after=released_after,
            released_before=released_before,
            max_genomes=max_genomes,
            rules=rules,
        ),
        indent=2,
    )


@mcp.tool()
def check_exclusivity(
    assay_id: str = "",
    oligos: list[dict[str, Any]] | None = None,
    genome_set: str = "",
    max_genomes: int = 200,
    rules: dict[str, Any] | None = None,
) -> str:
    """Check whether a PCR assay's oligos would also amplify non-target organisms.

    genome_set is required: it is the near-neighbour organisms to test against.
    A hit here is a flag to investigate, never a cross-reactivity finding, and
    the result covers only the organisms you supplied.
    """
    return json.dumps(
        _safe(
            _check_exclusivity,
            assay_id=assay_id,
            oligos=oligos,
            genome_set=genome_set,
            max_genomes=max_genomes,
            rules=rules,
        ),
        indent=2,
    )


@mcp.tool()
def validate_criteria(criteria: list[dict[str, Any]] | None = None) -> str:
    """Check that every acceptance threshold you are about to apply has a real origin.

    Call this before applying any numeric threshold the user did not state.
    Each criterion is {name, value, origin, evidence}, where origin is one of
    user, assay_definition, published_guidance or tool_default.

    Anything you worked out yourself is rejected. When that happens, ask the
    user the question this tool gives you rather than choosing a value.
    """
    return json.dumps(_safe(_validate_criteria, criteria=criteria), indent=2)


@mcp.tool()
def map_mutation_to_structure(uniprot_accession: str, mutation: str, max_structures: int = 5) -> str:
    """Place a protein mutation on the canonical sequence and on covering structures.

    For example P0DTC9 and R203K. It confirms the wild-type residue is really
    there, which catches a wrong numbering convention or the wrong isoform,
    then returns PDB entries covering the position with author residue
    numbering from SIFTS.

    Experimental in v0.1: it needs network access, and epitope lookup is not
    included yet. No structure covering a residue is common for disordered
    regions and says nothing about importance.
    """
    return json.dumps(
        _safe(
            _map_mutation,
            uniprot_accession=uniprot_accession,
            mutation=mutation,
            max_structures=max_structures,
        ),
        indent=2,
    )


def main() -> None:
    """Entry point for `molecular-data-mcp`, speaking MCP over stdio."""
    mcp.run(transport="stdio")


if __name__ == "__main__":
    main()
