"""map_mutation_to_structure.

Takes a protein mutation such as R203K and places it on the sequence, on any
structure that covers it, and against known epitopes.

This is the one tool that cannot run offline: it reads UniProt, PDBe SIFTS and
RCSB live. The parsing is unit tested against recorded response shapes, but the
live path is marked experimental until it has been exercised against the real
services. The tool says so in its own output rather than letting the caller
assume otherwise.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from ..provenance import STRUCTURE_CLAIM_LIMITS, Provenance, SourceRecord, now_iso, sha256_of

UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/{accession}.json"
SIFTS_URL = "https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{accession}"
RCSB_ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"

MUTATION_RE = re.compile(r"^(?P<from>[A-Z])(?P<position>\d+)(?P<to>[A-Z*]?)$")

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


class StructureError(ValueError):
    """Something about the request or the data cannot be resolved."""


@dataclass(frozen=True)
class Mutation:
    from_residue: str
    position: int
    to_residue: str

    @classmethod
    def parse(cls, text: str) -> Mutation:
        cleaned = text.strip().upper().replace("P.", "")
        for three, one in THREE_TO_ONE.items():
            cleaned = cleaned.replace(three, one)
        match = MUTATION_RE.match(cleaned)
        if not match:
            raise StructureError(
                f"cannot read {text!r} as a mutation. Use a form like R203K, or R203 for a position alone."
            )
        return cls(match["from"], int(match["position"]), match["to"] or "")


def _get_json(client, url: str, timeout: float = 30.0) -> dict:
    response = client.get(url, timeout=timeout, headers={"Accept": "application/json"})
    response.raise_for_status()
    return response.json()


def _parse_uniprot(payload: dict) -> dict:
    """Pull the few fields we need out of a UniProtKB JSON entry."""
    sequence = (payload.get("sequence") or {}).get("value", "")
    names = payload.get("proteinDescription") or {}
    recommended = (names.get("recommendedName") or {}).get("fullName", {}).get("value", "")
    organism = (payload.get("organism") or {}).get("scientificName", "")
    return {
        "accession": payload.get("primaryAccession", ""),
        "entry_type": payload.get("entryType", ""),
        "reviewed": "reviewed" in str(payload.get("entryType", "")).lower(),
        "protein_name": recommended,
        "organism": organism,
        "length": len(sequence),
        "sequence": sequence,
        "secondary_accessions": payload.get("secondaryAccessions", []),
    }


def _parse_best_structures(payload: dict, accession: str, position: int) -> list[dict]:
    """SIFTS best_structures entries that actually cover the residue."""
    covering = []
    for entry in payload.get(accession, []):
        start = entry.get("unp_start")
        end = entry.get("unp_end")
        if start is None or end is None or not (start <= position <= end):
            continue
        offset = entry.get("start", {})
        author_residue = None
        if isinstance(offset, dict) and offset.get("residue_number") is not None:
            author_residue = offset["residue_number"] + (position - start)
        covering.append(
            {
                "pdb_id": entry.get("pdb_id", "").upper(),
                "chain_id": entry.get("chain_id", ""),
                "resolution_a": entry.get("resolution"),
                "experimental_method": entry.get("experimental_method", ""),
                "uniprot_range": [start, end],
                "author_residue_number": author_residue,
                "coverage": entry.get("coverage"),
            }
        )
    return sorted(
        covering,
        key=lambda item: (item["resolution_a"] if item["resolution_a"] is not None else 99.0, item["pdb_id"]),
    )


def map_mutation_to_structure(
    uniprot_accession: str,
    mutation: str,
    max_structures: int = 5,
    client=None,
) -> dict:
    """Map a protein mutation onto sequence and structure.

    Args:
        uniprot_accession: for example P0DTC9 (SARS-CoV-2 nucleoprotein).
        mutation: for example R203K, or R203 for a position with no substitution.
        max_structures: how many covering PDB entries to return.
        client: an httpx.Client, injected by the tests.
    """
    change = Mutation.parse(mutation)
    accession = uniprot_accession.strip().upper()
    if not re.match(r"^[A-Z0-9]{6,10}$", accession):
        raise StructureError(f"{uniprot_accession!r} does not look like a UniProt accession")

    owns_client = client is None
    if owns_client:
        import httpx

        client = httpx.Client(follow_redirects=True)

    provenance = Provenance(
        inputs={"uniprot_accession": accession, "mutation": mutation},
        claim_limits=STRUCTURE_CLAIM_LIMITS,
    )
    try:
        uniprot_url = UNIPROT_URL.format(accession=accession)
        entry = _parse_uniprot(_get_json(client, uniprot_url))
        provenance.add(
            SourceRecord(
                name="uniprot",
                url=uniprot_url,
                retrieved_at=now_iso(),
                records=1,
                sha256=sha256_of(entry["sequence"]),
                note="unreviewed (TrEMBL) entry" if not entry["reviewed"] else "",
            )
        )

        sequence = entry["sequence"]
        if not sequence:
            raise StructureError(f"UniProt {accession} returned no sequence")
        if change.position > len(sequence):
            return {
                "tool": "map_mutation_to_structure",
                "resolved": False,
                "reason": (
                    f"position {change.position} is past the end of {accession}, "
                    f"which is {len(sequence)} residues long"
                ),
                "protein": {k: v for k, v in entry.items() if k != "sequence"},
                "provenance": provenance.to_json(),
            }

        actual = sequence[change.position - 1]
        wild_type_matches = actual == change.from_residue
        if not wild_type_matches:
            return {
                "tool": "map_mutation_to_structure",
                "resolved": False,
                "reason": (
                    f"{accession} has {actual} at position {change.position}, not {change.from_residue}. "
                    "Check the numbering convention, the isoform, or the mutation string."
                ),
                "protein": {k: v for k, v in entry.items() if k != "sequence"},
                "canonical_residue": actual,
                "provenance": provenance.to_json(),
            }

        sifts_url = SIFTS_URL.format(accession=accession)
        structures: list[dict] = []
        try:
            payload = _get_json(client, sifts_url)
            structures = _parse_best_structures(payload, accession.lower(), change.position)[:max_structures]
            provenance.add(
                SourceRecord(
                    name="pdbe-sifts",
                    url=sifts_url,
                    retrieved_at=now_iso(),
                    records=len(structures),
                    sha256=sha256_of(structures),
                )
            )
        except Exception as error:  # the mapping service is the flakiest of the three
            provenance.add(
                SourceRecord(name="pdbe-sifts", url=sifts_url, note=f"not reached: {error}")
            )

        return {
            "tool": "map_mutation_to_structure",
            "resolved": True,
            "status": "experimental: the live path has not yet been exercised against the real services",
            "mutation": {
                "input": mutation,
                "from": change.from_residue,
                "position": change.position,
                "to": change.to_residue or None,
                "wild_type_confirmed": wild_type_matches,
            },
            "protein": {k: v for k, v in entry.items() if k != "sequence"},
            "structures": structures,
            "structures_note": (
                "No deposited structure covers this residue. That is common for disordered regions, "
                "and it is not evidence that the residue is unimportant."
                if not structures
                else f"{len(structures)} entry(ies) cover the residue; author numbering is from SIFTS."
            ),
            "epitopes": [],
            "epitopes_note": (
                "Epitope lookup is not in v0.1. Check IEDB directly before drawing any conclusion "
                "about an antigen test."
            ),
            "provenance": provenance.to_json(),
        }
    finally:
        if owns_client:
            client.close()
