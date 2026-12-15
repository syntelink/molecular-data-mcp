"""Small-molecule facts computed by RDKit from a SMILES string, and Chemical Component Dictionary lookups.

Every number is computed, never recalled. The RDKit version is in the provenance
block because descriptor implementations change between releases.
"""
from __future__ import annotations

import hashlib
import re

import gemmi
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdFingerprintGenerator, rdMolDescriptors

from . import sources
from .sources import NotFound

RDLogger.DisableLog("rdApp.*")
COMP_ID = re.compile(r"^[A-Za-z0-9]{1,5}$")


def _mol(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES {smiles!r} (invalid valence, ring closure or syntax)")
    return mol


def _computed(inputs: dict) -> dict:
    return {"source": "computed", "inputs": inputs, "software": sources.software(), "reproducible": True}


def properties(smiles: str) -> dict:
    mol = _mol(smiles)
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    hbd, hba = Lipinski.NumHDonors(mol), Lipinski.NumHAcceptors(mol)
    mw, logp = Descriptors.MolWt(mol), Crippen.MolLogP(mol)
    violations = [name for name, bad in (("MW > 500", mw > 500), ("cLogP > 5", logp > 5),
                                         ("HBD > 5", hbd > 5), ("HBA > 10", hba > 10)) if bad]
    return {
        "input_smiles": smiles,
        "canonical_smiles": Chem.MolToSmiles(mol),
        "inchikey": Chem.MolToInchiKey(mol),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "molecular_weight": round(mw, 3),
        "exact_mass": round(Descriptors.ExactMolWt(mol), 4),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "formal_charge": Chem.GetFormalCharge(mol),
        "hbd_lipinski": hbd,
        "hba_lipinski": hba,
        "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 2),
        "clogp_crippen": round(logp, 3),
        "rings": rdMolDescriptors.CalcNumRings(mol),
        "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "stereocenters": len(centers),
        "unassigned_stereocenters": sum(1 for _, c in centers if c == "?"),
        "lipinski_violations": violations,
        "definitions": {"hbd_lipinski": "RDKit Lipinski.NumHDonors (SMARTS-matched donors, not a plain NH + OH count)",
                        "hba_lipinski": "RDKit Lipinski.NumHAcceptors (SMARTS-matched acceptors, "
                                        "not a plain N + O count; use NOCount for that)",
                        "tpsa": "Ertl TPSA, N and O only (RDKit default)",
                        "clogp_crippen": "Wildman-Crippen logP"},
        "provenance": _computed({"smiles": smiles}),
    }


def similarity(smiles_a: str, smiles_b: str) -> dict:
    a, b = _mol(smiles_a), _mol(smiles_b)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fa, fb = gen.GetFingerprint(a), gen.GetFingerprint(b)
    ka, kb = Chem.MolToInchiKey(a), Chem.MolToInchiKey(b)
    return {
        "same_compound_inchikey": ka == kb,
        "same_connectivity": ka[:14] == kb[:14],
        "inchikey_a": ka, "inchikey_b": kb,
        "tanimoto_morgan2_2048": round(DataStructs.TanimotoSimilarity(fa, fb), 4),
        "provenance": _computed({"smiles_a": smiles_a, "smiles_b": smiles_b,
                                 "fingerprint": "Morgan radius 2, 2048 bits"}),
    }


# ---------------------------------------------------------------- Chemical Component Dictionary

def _ccd_block(comp: str) -> tuple[str, sources.Blob]:
    m = sources.mode()
    if m == "fixtures":
        blob = sources.get(f"data/monomers/components/{comp}.cif")
        return blob.text(), blob
    if m == "live":
        blob = sources.get("", f"{sources.LIVE_BASE}/ligands/download/{comp}.cif")
        return blob.text(), blob
    # snapshot: the full dictionary, cached once (~110 MB), then the one block cut out
    full = sources.get("data/monomers/components.cif.gz")
    lines, cur = [], None
    for line in full.text().splitlines(keepends=True):
        if line.startswith("data_"):
            if cur == comp:
                break
            cur = line[5:].strip()
        if cur == comp:
            lines.append(line)
    if not lines:
        raise NotFound(f"{comp} is not in the Chemical Component Dictionary (snapshot {sources.SNAPSHOT})")
    text = "".join(lines)
    full.notes.append(f"block data_{comp} (sha256 {hashlib.sha256(text.encode()).hexdigest()}) cut from this file")
    return text, full


def ligand(comp_id: str) -> dict:
    comp = comp_id.strip().upper()
    if not COMP_ID.match(comp):
        raise ValueError(f"{comp_id!r} is not a PDB chemical component ID (1-5 letters/digits, e.g. HEM, STI)")
    try:
        text, blob = _ccd_block(comp)
    except sources.NotInFixtures:
        raise
    except NotFound:
        raise NotFound(f"{comp} is not in the Chemical Component Dictionary") from None
    block = gemmi.cif.read_string(text).sole_block()

    def v(tag):
        x = block.find_value(tag)
        x = gemmi.cif.as_string(x) if x is not None else None
        return None if x in (None, "?", ".") else " ".join(x.split())

    desc = []
    for r in block.find("_pdbx_chem_comp_descriptor.", ["type", "program", "program_version", "descriptor"]):
        desc.append({"type": r.str(0), "program": r.str(1), "version": r.str(2), "value": r.str(3)})
    smiles = next(
        (d["value"] for d in desc if d["type"] == "SMILES_CANONICAL" and d["program"] == "OpenEye OEToolkits"),
        next((d["value"] for d in desc if d["type"].startswith("SMILES")), None))
    out = {
        "comp_id": comp,
        "name": v("_chem_comp.name"),
        "type": v("_chem_comp.type"),
        "formula": v("_chem_comp.formula"),
        "formula_weight": float(v("_chem_comp.formula_weight")) if v("_chem_comp.formula_weight") else None,
        "formal_charge": int(v("_chem_comp.pdbx_formal_charge")) if v("_chem_comp.pdbx_formal_charge") else None,
        "release_status": v("_chem_comp.pdbx_release_status"),
        "replaced_by": v("_chem_comp.pdbx_replaced_by"),
        "synonyms": v("_chem_comp.pdbx_synonyms"),
        "descriptors": desc,
        "provenance": blob.provenance(),
    }
    if smiles:
        p = properties(smiles)
        p.pop("provenance")
        out["computed_from_smiles"] = p
    return out
