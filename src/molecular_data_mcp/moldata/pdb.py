"""PDB entries read straight from mmCIF: metadata, chains, UniProt mapping, ligands, binding sites.

Nothing here guesses. A field the file does not carry comes back as ``None``
with the reason in ``notes``; it is never filled from memory or a default.
"""
from __future__ import annotations

import re

import gemmi

from . import sources
from .sources import NotFound

PDB_ID = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
WATER = {"HOH", "DOD", "WAT"}


def _check_id(pdb_id: str) -> str:
    pid = pdb_id.strip().upper()
    if not PDB_ID.match(pid):
        raise ValueError(f"{pdb_id!r} is not a 4-character PDB ID (digit then 3 alphanumerics)")
    return pid


def _val(block: gemmi.cif.Block, tag: str):
    v = block.find_value(tag)
    if v is None:
        return None
    v = gemmi.cif.as_string(v)
    return None if v in ("?", ".", "") else v


def _num(x):
    if x is None:
        return None
    try:
        return float(x)
    except ValueError:
        return None


def _table(block: gemmi.cif.Block, prefix: str, cols: list[str]) -> list[dict]:
    t = block.find(prefix, [cols[0]] + ["?" + c for c in cols[1:]])
    out = []
    for row in t:
        rec = {}
        for i, c in enumerate(cols):
            if row.has(i):
                v = gemmi.cif.as_string(row[i])
                rec[c] = None if v in ("?", ".") else v
            else:
                rec[c] = None
        out.append(rec)
    return out


# ---------------------------------------------------------------- obsolete list

def obsolete_map() -> tuple[dict, sources.Blob]:
    """{OLD_ID: {"obsoleted": date, "superseded_by": [...]}} from the archive's obsolete.dat."""
    blob = sources.get("data/status/obsolete.dat", f"{sources.LIVE_BASE}/pub/pdb/data/status/obsolete.dat")
    out = {}
    for line in blob.text().splitlines():
        if not line.startswith("OBSLTE"):
            continue
        parts = line.split()
        out[parts[2].upper()] = {"obsoleted": parts[1], "superseded_by": [p.upper() for p in parts[3:]]}
    return out, blob


def _load(pdb_id: str) -> tuple[gemmi.cif.Block, sources.Blob, dict | None]:
    pid = _check_id(pdb_id)
    obs, _ = obsolete_map()
    status = obs.get(pid)
    rel = sources.pdb_rel(pid, obsolete=status is not None)
    live = f"{sources.LIVE_BASE}/download/{pid}.cif.gz"
    try:
        blob = sources.get(rel, live)
    except NotFound:
        raise NotFound(f"PDB {pid}: no such entry in {sources.mode()} source "
                       f"(snapshot {sources.SNAPSHOT}); it may be unreleased or never issued") from None
    doc = gemmi.cif.read_string(blob.text())
    return doc.sole_block(), blob, status


# ---------------------------------------------------------------- entry

def entry(pdb_id: str) -> dict:
    block, blob, obsolete = _load(pdb_id)
    notes = []

    methods = [r["method"] for r in _table(block, "_exptl.", ["method"]) if r["method"]]
    res = _num(_val(block, "_refine.ls_d_res_high"))
    res_src = "_refine.ls_d_res_high" if res is not None else None
    if res is None:
        res = _num(_val(block, "_em_3d_reconstruction.resolution"))
        res_src = "_em_3d_reconstruction.resolution" if res is not None else None
    if res is None:
        notes.append("No resolution in the file (typical for NMR entries).")

    revs = _table(block, "_pdbx_audit_revision_history.",
                  ["ordinal", "major_revision", "minor_revision", "revision_date"])
    revs.sort(key=lambda r: int(r["ordinal"] or 0))

    polys = {r["entity_id"]: r for r in _table(
        block, "_entity_poly.", ["entity_id", "type", "pdbx_strand_id", "pdbx_seq_one_letter_code_can"])}
    src = {}
    for prefix, col in (("_entity_src_gen.", "pdbx_gene_src_scientific_name"),
                        ("_entity_src_nat.", "pdbx_organism_scientific_name"),
                        ("_pdbx_entity_src_syn.", "organism_scientific")):
        for r in _table(block, prefix, ["entity_id", col]):
            src.setdefault(r["entity_id"], r[col])
    refs = {}
    for r in _table(block, "_struct_ref.", ["entity_id", "db_name", "db_code", "pdbx_db_accession"]):
        ref = {"db": r["db_name"], "accession": r["pdbx_db_accession"], "name": r["db_code"]}
        if ref not in refs.setdefault(r["entity_id"], []):
            refs[r["entity_id"]].append(ref)
    nonpoly = {r["entity_id"]: r for r in _table(block, "_pdbx_entity_nonpoly.", ["entity_id", "comp_id", "name"])}

    entities = []
    for r in _table(block, "_entity.",
                    ["id", "type", "pdbx_description", "formula_weight", "pdbx_number_of_molecules"]):
        e = {"entity_id": r["id"], "type": r["type"], "description": r["pdbx_description"],
             "copies": int(r["pdbx_number_of_molecules"]) if r["pdbx_number_of_molecules"] else None}
        if r["id"] in polys:
            p = polys[r["id"]]
            seq = (p["pdbx_seq_one_letter_code_can"] or "").replace("\n", "").replace(" ", "")
            e.update({"polymer_type": p["type"],
                      "chains": (p["pdbx_strand_id"] or "").split(","),
                      "length": len(seq),
                      "organism": src.get(r["id"]),
                      "references": refs.get(r["id"], [])})
        if r["id"] in nonpoly:
            e["comp_id"] = nonpoly[r["id"]]["comp_id"]
        entities.append(e)

    out = {
        "pdb_id": _check_id(pdb_id),
        "status": "OBSOLETE" if obsolete else "CURRENT",
        "title": _val(block, "_struct.title"),
        "methods": methods,
        "resolution_angstrom": res,
        "resolution_field": res_src,
        "deposited": _val(block, "_pdbx_database_status.recvd_initial_deposition_date"),
        "released": revs[0]["revision_date"] if revs else None,
        "latest_revision": ({"version": f'{revs[-1]["major_revision"]}.{revs[-1]["minor_revision"]}',
                             "date": revs[-1]["revision_date"]} if revs else None),
        "entities": entities,
        "ligands": sorted({e["comp_id"] for e in entities if e.get("comp_id") and e["comp_id"] not in WATER}),
    }
    if obsolete:
        out["obsolete"] = obsolete
        notes.append(f"This entry was withdrawn on {obsolete['obsoleted']} and superseded by "
                     f"{', '.join(obsolete['superseded_by']) or 'no entry'}. Use the successor for current data.")
    out["notes"] = notes
    out["provenance"] = blob.provenance()
    return out


def chain_sequence(pdb_id: str, chain: str) -> dict:
    """Canonical one-letter sequence of the polymer entity behind an author chain ID, with its UniProt alignment."""
    block, blob, _ = _load(pdb_id)
    polys = _table(block, "_entity_poly.", ["entity_id", "type", "pdbx_strand_id", "pdbx_seq_one_letter_code_can"])
    for p in polys:
        chains = (p["pdbx_strand_id"] or "").split(",")
        if chain in chains:
            seq = (p["pdbx_seq_one_letter_code_can"] or "").replace("\n", "").replace(" ", "")
            aligns = [r for r in _table(block, "_struct_ref_seq.",
                                        ["pdbx_strand_id", "pdbx_db_accession", "seq_align_beg", "seq_align_end",
                                         "db_align_beg", "db_align_end", "pdbx_auth_seq_align_beg",
                                         "pdbx_auth_seq_align_end"])
                      if r["pdbx_strand_id"] == chain]
            return {"pdb_id": _check_id(pdb_id), "chain": chain, "entity_id": p["entity_id"],
                    "polymer_type": p["type"], "length": len(seq), "sequence": seq,
                    "reference_alignment": aligns, "provenance": blob.provenance()}
    raise NotFound(f"PDB {_check_id(pdb_id)} has no polymer chain {chain!r}; "
                   f"chains: {sorted(c for p in polys for c in (p['pdbx_strand_id'] or '').split(','))}")


# ---------------------------------------------------------------- binding site

def binding_site(pdb_id: str, comp_id: str, cutoff: float = 4.0) -> dict:
    """Polymer residues with any heavy atom within ``cutoff`` Å of any heavy atom of each copy of ``comp_id``.

    Model 1 only. Hydrogens and waters are ignored. All alternate locations are kept,
    so a residue counts if any of its conformers is in range (stated in ``method``).
    """
    if not 1.0 <= cutoff <= 10.0:
        raise ValueError("cutoff must be between 1 and 10 Å")
    comp = comp_id.strip().upper()
    block, blob, _ = _load(pdb_id)
    st = gemmi.make_structure_from_block(block)
    st.setup_entities()
    st.remove_hydrogens()
    model = st[0]
    ns = gemmi.NeighborSearch(model, st.cell, max(cutoff, 5.0)).populate()

    sites = []
    found = []
    for chain in model:
        for res in chain:
            if res.name != comp:
                continue
            found.append((chain.name, res))
    if not found:
        present = sorted({r.name for c in model for r in c if r.het_flag == "H" and r.name not in WATER})
        raise NotFound(f"No {comp} in PDB {_check_id(pdb_id)} model 1; ligands present: {present}")

    for lig_chain, lig in found:
        contacts = {}
        for atom in lig:
            for mark in ns.find_atoms(atom.pos, "\0", radius=cutoff):
                cra = mark.to_cra(model)
                r = cra.residue
                if r.entity_type != gemmi.EntityType.Polymer:
                    continue
                d = cra.atom.pos.dist(atom.pos)
                if d > cutoff:
                    continue
                key = (cra.chain.name, r.seqid.num, r.seqid.icode.strip(), r.name)
                if key not in contacts or d < contacts[key]:
                    contacts[key] = d
        residues = [{"chain": k[0], "auth_seq_id": k[1], "ins_code": k[2] or None, "residue": k[3],
                     "label": f"{k[3]}{k[1]}{k[2]}", "min_distance_angstrom": round(v, 2)}
                    for k, v in sorted(contacts.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2]))]
        sites.append({"ligand_chain": lig_chain, "ligand_auth_seq_id": lig.seqid.num,
                      "n_ligand_heavy_atoms": len(lig), "residues": residues})
    return {"pdb_id": _check_id(pdb_id), "comp_id": comp, "cutoff_angstrom": cutoff,
            "method": "heavy-atom distance, model 1, waters and hydrogens excluded, all altlocs kept, "
                      "author residue numbering",
            "copies": len(sites), "sites": sites, "provenance": blob.provenance()}
