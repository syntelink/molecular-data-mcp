"""MCP server: deterministic structural, chemical and sequence tools for Claude.

    uv run moldata-mcp            # stdio, for Claude Code / Claude Desktop

Every tool returns JSON with a ``provenance`` block. A failure is returned as
``{"error": ..., "kind": ...}`` rather than a guess, so the model can say what it
could not establish.
"""
from __future__ import annotations

import json
from typing import Any

from mcp.server import MCPServer

from . import __version__, chem, oligo, pdb, sources

INSTRUCTIONS = (
    "Deterministic tools over the RCSB Protein Data Bank (pinned weekly snapshot by default), the wwPDB "
    "Chemical Component Dictionary, RDKit and nucleotide sequences. Prefer a tool result over recall for any "
    "identifier, number, residue list or sequence. Quote values exactly, cite the provenance (source, snapshot, "
    "sha256), and report errors as errors: if a tool says an entry is obsolete or not found, say so."
)

server = MCPServer("moldata-mcp", instructions=INSTRUCTIONS, version=__version__)


def _run(fn, *args, **kwargs) -> dict[str, Any]:
    try:
        return fn(*args, **kwargs)
    except sources.NotInFixtures as e:
        return {"error": f"{e} is not in the offline fixtures. Set MOLDATA_SOURCE=snapshot (pinned, reproducible) "
                         "or live to fetch it.", "kind": "not_in_fixtures", "source_mode": sources.mode()}
    except sources.NotFound as e:
        return {"error": str(e), "kind": "not_found", "source_mode": sources.mode()}
    except ValueError as e:
        return {"error": str(e), "kind": "invalid_input"}


@server.tool()
def pdb_entry(pdb_id: str) -> dict[str, Any]:
    """Metadata for one PDB entry, read from its mmCIF file: status (CURRENT or OBSOLETE, with successor),
    title, experimental method, resolution in Å (and which mmCIF field it came from), deposition, release and
    latest revision dates, every entity with its chains, length, source organism and UniProt cross-references,
    and the ligand component IDs present."""
    return _run(pdb.entry, pdb_id)


@server.tool()
def pdb_chain_sequence(pdb_id: str, chain: str) -> dict[str, Any]:
    """Canonical one-letter sequence of a polymer chain (author chain ID, e.g. 'A'), with the residue ranges
    that align to its UniProt or other reference sequence."""
    return _run(pdb.chain_sequence, pdb_id, chain)


@server.tool()
def pdb_binding_site(pdb_id: str, ligand_id: str, cutoff_angstrom: float = 4.0) -> dict[str, Any]:
    """Protein/nucleic-acid residues with any heavy atom within cutoff_angstrom of the ligand, for every copy of
    the ligand in model 1, with the closest distance per residue. Author residue numbering. ligand_id is the
    PDB chemical component ID (e.g. 'STI' for imatinib, 'HEM' for heme)."""
    return _run(pdb.binding_site, pdb_id, ligand_id, cutoff_angstrom)


@server.tool()
def ligand_lookup(ligand_id: str) -> dict[str, Any]:
    """A PDB chemical component (ligand) from the wwPDB Chemical Component Dictionary: name, formula, formula
    weight, charge, release status, SMILES/InChI descriptors, and RDKit properties computed from its SMILES."""
    return _run(chem.ligand, ligand_id)


@server.tool()
def molecule_properties(smiles: str) -> dict[str, Any]:
    """RDKit properties of a molecule given as SMILES: canonical SMILES, InChIKey, formula, molecular weight,
    exact mass, H-bond donors/acceptors (Lipinski), rotatable bonds, TPSA, Crippen cLogP, rings, stereocenters
    and Rule-of-5 violations. Definitions of each descriptor are included."""
    return _run(chem.properties, smiles)


@server.tool()
def molecule_compare(smiles_a: str, smiles_b: str) -> dict[str, Any]:
    """Whether two SMILES are the same compound (InChIKey), the same connectivity ignoring stereo, and their
    Tanimoto similarity on Morgan radius-2 fingerprints."""
    return _run(chem.similarity, smiles_a, smiles_b)


@server.tool()
def oligo_check(oligo_seq: str, target: str, three_prime_window: int = 5, max_mismatches: int = 6) -> dict[str, Any]:
    """Where a PCR primer or probe binds a nucleotide sequence, ungapped on both strands: start/end on the plus
    strand, number of mismatches, their positions from the 5' end and distance from the 3' end, and whether any
    falls inside the 3'-end window. target is a raw sequence or the accession of a bundled reference genome
    (NC_003310.1, NC_063383.1 mpox; KT992094.1, AF013254.1 RSV)."""
    return _run(oligo.check, oligo_seq, target, three_prime_window, max_mismatches)


def main() -> None:
    server.run()


def as_json(result: dict) -> str:
    return json.dumps(result, indent=1, sort_keys=False)


if __name__ == "__main__":
    main()
