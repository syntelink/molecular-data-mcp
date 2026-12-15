"""The MCP server.

Tool descriptions are part of the product here. Each one tells the model what
the tool can and cannot answer, because a tool that quietly returns a number
the model then overstates is worse than no tool at all.
"""

from __future__ import annotations

import json
from typing import Any

from mcp.server.mcpserver import MCPServer

from .moldata import chem, oligo, pdb, sources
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
            "structural_data": {
                "source_mode": sources.mode(),
                "snapshot": sources.SNAPSHOT,
                "note": (
                    "PDB and ligand tools read a pinned RCSB snapshot. In the default fixtures mode only "
                    "the entries committed to this repository are available; set MOLECULAR_DATA_SOURCE="
                    "snapshot for any entry from the same pinned snapshot, or live for the current archive."
                ),
            },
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


def _structural(call, *args) -> dict:
    """Run a structural or chemical tool, turning an expected failure into a result."""
    try:
        return call(*args)
    except sources.NotInFixtures as error:
        return {
            "error": (
                f"{error} is not in the offline fixtures. Set MOLECULAR_DATA_SOURCE=snapshot for the "
                "same pinned snapshot over the network, or live for the current archive."
            ),
            "kind": "not_in_fixtures",
            "source_mode": sources.mode(),
        }
    except sources.NotFound as error:
        return {"error": str(error), "kind": "not_found", "source_mode": sources.mode()}
    except ValueError as error:
        return {"error": str(error), "kind": "invalid_input"}


@mcp.tool()
def pdb_entry(pdb_id: str) -> str:
    """Metadata for one PDB entry, read from its mmCIF file.

    Returns status (CURRENT or OBSOLETE, with its successor), title, experimental
    method, resolution in angstroms and which mmCIF field it came from, the
    deposition, release and revision dates, every entity with its chains, length,
    source organism and UniProt cross-references, and the ligand components present.

    A field the file does not carry comes back as null with the reason in notes. It
    is never filled in from memory. An obsolete entry is reported as obsolete rather
    than silently answered from its successor.
    """
    return json.dumps(_structural(pdb.entry, pdb_id), indent=2)


@mcp.tool()
def pdb_chain_sequence(pdb_id: str, chain: str) -> str:
    """Canonical one-letter sequence of a polymer chain, by author chain ID such as 'A'.

    Includes the residue ranges that align to its UniProt or other reference
    sequence, which is what you need before trusting any residue number: author
    numbering and UniProt numbering often differ.

    This is the sequence the entry declares, not the residues actually resolved in
    the density, so it cannot tell you whether a given residue was observed.
    """
    return json.dumps(_structural(pdb.chain_sequence, pdb_id, chain), indent=2)


@mcp.tool()
def pdb_binding_site(pdb_id: str, ligand_id: str, cutoff_angstrom: float = 4.0) -> str:
    """Residues with any heavy atom within a cutoff of a bound ligand, in author numbering.

    Covers every copy of the ligand in model 1, with the closest distance per
    residue. ligand_id is the PDB chemical component ID, such as STI or HEM.

    Proximity in one crystal structure is not a functional claim: it does not show
    that a residue matters for binding or that a mutation there changes activity.
    """
    return json.dumps(_structural(pdb.binding_site, pdb_id, ligand_id, cutoff_angstrom), indent=2)


@mcp.tool()
def ligand_lookup(ligand_id: str) -> str:
    """A PDB chemical component from the wwPDB Chemical Component Dictionary.

    Name, formula, formula weight, charge, release status, SMILES and InChI
    descriptors, plus RDKit properties computed from that SMILES. Nothing is
    recalled; the RDKit version is in the provenance because descriptor
    implementations change between releases.
    """
    return json.dumps(_structural(chem.ligand, ligand_id), indent=2)


@mcp.tool()
def molecule_properties(smiles: str) -> str:
    """RDKit properties of a molecule given as SMILES.

    Canonical SMILES, InChIKey, formula, molecular weight, exact mass, Lipinski
    donors and acceptors, rotatable bonds, TPSA, Crippen cLogP, rings,
    stereocentres and Rule-of-5 violations, each with its definition.

    These are computed descriptors, not measurements: cLogP in particular is an
    estimate and should not be quoted as an experimental value.
    """
    return json.dumps(_structural(chem.properties, smiles), indent=2)


@mcp.tool()
def molecule_compare(smiles_a: str, smiles_b: str) -> str:
    """Whether two SMILES are the same compound, and how similar they are.

    Compares InChIKey for identity, connectivity ignoring stereochemistry, and
    Tanimoto similarity on Morgan radius-2 fingerprints. A Tanimoto score is not a
    statement about biological activity.
    """
    return json.dumps(_structural(chem.similarity, smiles_a, smiles_b), indent=2)


@mcp.tool()
def oligo_check(oligo_seq: str, target: str, three_prime_window: int = 5, max_mismatches: int = 6) -> str:
    """Where one primer or probe binds one sequence, ungapped, on both strands.

    Use this for a single oligo against a single record, when you need the
    coordinates. For a whole panel against many genomes, use check_inclusivity
    instead; both run the same scanner, so they cannot disagree.

    target is a raw sequence or a pinned reference accession: NC_003310.1 and
    NC_063383.1 (mpox), KT992094.1 and AF013254.1 (RSV).

    It reports where an oligo could bind. It does not tell you whether the assay
    works: that depends on the rules you apply and, in the end, on the bench.
    """
    return json.dumps(
        _structural(oligo.check, oligo_seq, target, three_prime_window, max_mismatches), indent=2
    )


def main() -> None:
    """Entry point for `molecular-data-mcp`, speaking MCP over stdio."""
    mcp.run(transport="stdio")


if __name__ == "__main__":
    main()
