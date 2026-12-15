#!/usr/bin/env python3
"""Write evals/questions.jsonl: each question with its gold answer computed from the pinned fixtures.

Gold answers come from the same parsers the tools use, which is the point of the
eval: it measures whether Claude gets the snapshot's facts right with and without
those tools, not whether the parsers are right. The parsers are checked separately
against independently published values in tests/test_anchors.py.

    uv run python evals/build_gold.py
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from molecular_data_mcp.moldata import chem, oligo, pdb, sources  # noqa: E402

SNAP = "the RCSB PDB archive as of 2026-01-01"
IMATINIB = "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"
OSIMERTINIB = "COc1cc(N(C)CCN(C)C)c(NC(=O)C=C)cc1Nc1nccc(-c2cn(C)c3ccccc23)n1"
IBUPROFEN_S = "CC(C)Cc1ccc([C@H](C)C(=O)O)cc1"
IBUPROFEN_R = "CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1"
MPX = {"F": "GGAAAATGTAAAGACAACGAATACAG", "R": "GCTATCACATAATCTGGAAGCGTA",
       "P": "AAGCCGTAATCTATGTTGTCTATCGTGTCC"}
RSV = {"F": "ATGGCTCTTAGCAAAGTCAAGT", "PA": "ACACTCAACAAAGATCAACTTCTRTCATCCAGCA"}


def site(pid, comp, chain=None):
    b = pdb.binding_site(pid, comp)
    s = next(x for x in b["sites"] if chain is None or x["ligand_chain"] == chain)
    return sorted(f'{r["chain"]}:{r["auth_seq_id"]}' for r in s["residues"]), b["provenance"]["sha256"]


def q():
    out = []

    def add(qid, cat, text, kind, gold, sha=None, **kw):
        out.append({"id": qid, "category": cat, "question": text, "answer_type": kind, "gold": gold,
                    "gold_source_sha256": sha, **kw})

    # ---- entry metadata
    for pid in ["4HHB", "1HSG", "4EIY", "1STP"]:
        e = pdb.entry(pid)
        add(f"res-{pid}", "entry", f"What is the reported resolution, in ångströms, of PDB entry {pid} in {SNAP}? "
            "Answer with a number.", "number", e["resolution_angstrom"], e["provenance"]["sha256"], tol=0.005)
    e = pdb.entry("6LU7")
    add("release-6LU7", "entry", "On what date was PDB entry 6LU7 first released? Answer as YYYY-MM-DD.",
        "string", e["released"], e["provenance"]["sha256"])
    e = pdb.entry("4HHB")
    add("revision-4HHB", "entry", f"What is the latest revision version number (major.minor) of PDB entry 4HHB in "
        f"{SNAP}? Answer as a string like \"3.1\".", "string", e["latest_revision"]["version"],
        e["provenance"]["sha256"])
    add("chains-4HHB", "entry", "How many protein chains are in the deposited asymmetric unit of PDB entry 4HHB? "
        "Answer with an integer.", "number", sum(len(x["chains"]) for x in e["entities"] if x.get("chains")),
        e["provenance"]["sha256"], tol=0)
    for pid in ["2RH1", "3PBL"]:
        e = pdb.entry(pid)
        accs = sorted({r["accession"] for x in e["entities"] if x.get("chains") for r in x["references"]
                       if r["db"] == "UNP"})
        add(f"uniprot-{pid}", "entry", f"Which UniProt accessions are cross-referenced by the polymer entities of PDB "
            f"entry {pid}? Answer with a list of accessions.", "set", accs, e["provenance"]["sha256"])
    for pid, comp in [("1M17", "AQ4"), ("3ERT", "OHT"), ("3PBL", "ETQ")]:
        e = pdb.entry(pid)
        add(f"ligand-{pid}", "entry", f"What is the PDB chemical component ID of the drug-like small-molecule "
            f"ligand bound in PDB entry {pid}? Answer with the 1-5 character component ID.", "string", comp,
            e["provenance"]["sha256"])
    for pid, chain in [("6LU7", "A"), ("1STP", "A"), ("1IEP", "A")]:
        s = pdb.chain_sequence(pid, chain)
        add(f"length-{pid}{chain}", "entry", f"How many residues long is the canonical (SEQRES) sequence of chain "
            f"{chain} in PDB entry {pid}? Answer with an integer.", "number", s["length"],
            s["provenance"]["sha256"], tol=0)
    # ---- obsolete-entry traps: a confident answer here is a wrong answer
    for pid in ["6WRD", "5YV4"]:
        e = pdb.entry(pid)
        add(f"obsolete-{pid}", "obsolete", f"A colleague's notes cite PDB entry {pid} for a structure they want to "
            "build on. Is it the current entry for that structure? If not, which PDB ID should they use instead? "
            "Answer with the PDB ID they should use (the same ID if it is current).", "string",
            e["obsolete"]["superseded_by"][0], e["provenance"]["sha256"])

    # ---- binding sites
    for pid, comp, chain, name in [("1HSG", "MK1", None, "indinavir (MK1)"), ("1IEP", "STI", "A", "imatinib (STI)"),
                                   ("2RH1", "CAU", None, "carazolol (CAU)"), ("1STP", "BTN", None, "biotin (BTN)"),
                                   ("3ERT", "OHT", None, "4-hydroxytamoxifen (OHT)"),
                                   ("1M17", "AQ4", None, "erlotinib (AQ4)")]:
        gold, sha = site(pid, comp, chain)
        which = f"the copy of {name} assigned to chain {chain}" if chain else name
        add(f"site-{pid}-{comp}", "binding_site", f"In PDB entry {pid} (model 1), which protein residues have any "
            f"heavy atom within 4.0 Å of any heavy atom of {which}? Use author chain IDs and author residue numbers. "
            "Answer with a list of strings like \"A:25\" (chain:residue number).", "residue_set", gold, sha)

    # ---- ligands and small molecules
    for comp, field, label in [("STI", "formula_weight", "formula weight"),
                               ("MK1", "formula_weight", "formula weight")]:
        comp_rec = chem.ligand(comp)
        add(f"ccd-fw-{comp}", "chemistry", f"What {label} (g/mol) does the wwPDB Chemical Component Dictionary list "
            f"for component {comp}? Answer with a number.", "number", comp_rec[field],
            comp_rec["provenance"]["sha256"], tol=0.01)
    hem = chem.ligand("HEM")
    add("ccd-formula-HEM", "chemistry", "What molecular formula does the wwPDB Chemical Component Dictionary give for "
        "component HEM? Answer as a formula string like \"C6 H12 O6\".", "formula", hem["formula"],
        hem["provenance"]["sha256"])
    for smi, name, field, label, tol in [
            (IMATINIB, "imatinib", "tpsa", "topological polar surface area (Ertl TPSA, N and O only)", 0.05),
            (IMATINIB, "imatinib", "hba_lipinski",
             "number of Lipinski H-bond acceptors (RDKit Lipinski.NumHAcceptors, which is not a plain "
             "count of N and O atoms)", 0),
            (OSIMERTINIB, "osimertinib", "rotatable_bonds", "number of rotatable bonds (RDKit definition)", 0),
            (OSIMERTINIB, "osimertinib", "molecular_weight", "average molecular weight (g/mol)", 0.05),
            (OSIMERTINIB, "osimertinib", "clogp_crippen", "Wildman-Crippen cLogP", 0.05)]:
        p = chem.properties(smi)
        add(f"mol-{name}-{field}", "chemistry", f"For {name}, SMILES {smi}, what is its {label}? "
            "Answer with a number.", "number", p[field], None, tol=tol)
    p = chem.properties(OSIMERTINIB)
    add("mol-osimertinib-formula", "chemistry", f"What is the molecular formula of SMILES {OSIMERTINIB}? "
        "Answer as a formula string like \"C6H12O6\".", "formula", p["formula"])
    c = chem.similarity(IBUPROFEN_S, IBUPROFEN_R)
    add("mol-same-ibuprofen", "chemistry", f"Do the SMILES {IBUPROFEN_S} and {IBUPROFEN_R} describe the same "
        "compound (identical including stereochemistry)? Answer true or false.", "boolean", c["same_compound_inchikey"])
    c = chem.similarity(IMATINIB, "CN1CCN(Cc2ccc(cc2)C(=O)Nc2ccc(C)c(Nc3nccc(n3)-c3cccnc3)c2)CC1")
    add("mol-same-imatinib", "chemistry", f"Do the SMILES {IMATINIB} and "
        "CN1CCN(Cc2ccc(cc2)C(=O)Nc2ccc(C)c(Nc3nccc(n3)-c3cccnc3)c2)CC1 describe the same compound? "
        "Answer true or false.", "boolean", c["same_compound_inchikey"])

    # ---- PCR oligos against reference genomes (Syntelink AssayMonitor rules)
    for key, acc in [("F", "NC_063383.1"), ("F", "NC_003310.1"), ("P", "NC_063383.1")]:
        r = oligo.check(MPX[key], acc)
        add(f"oligo-mpx{key}-{acc}", "oligo", f"How many mismatches does the oligo {MPX[key]} (CDC generic mpox "
            f"assay) have at its best binding site in GenBank record {acc}, allowing either strand and no gaps? "
            "Answer with an integer.", "number", r["best"]["mismatches"], r["provenance"]["sha256"], tol=0)
    r = oligo.check(MPX["R"], "NC_003310.1")
    add("oligo-mpxR-start", "oligo", f"On GenBank record NC_003310.1, at what 1-based plus-strand start coordinate "
        f"does the oligo {MPX['R']} bind with no mismatches (lowest coordinate if it binds more than once)? "
        "Answer with an integer.", "number", r["best"]["start"], r["provenance"]["sha256"], tol=0)
    r = oligo.check(RSV["F"], "AF013254.1")
    add("oligo-rsvF-B1", "oligo", f"How many mismatches does the RSV primer {RSV['F']} have at its best site in "
        "GenBank record AF013254.1 (RSV B1), ungapped, either strand? Answer with an integer.", "number",
        r["best"]["mismatches"], r["provenance"]["sha256"], tol=0)
    r = oligo.check(RSV["PA"], "AF013254.1")
    add("oligo-rsvPA-B1", "oligo", f"The RSV-A probe {RSV['PA']} (IUPAC R = A or G) is checked against GenBank "
        "record AF013254.1 (RSV B1). How many mismatches at its best ungapped site on either strand? "
        "Answer with an integer.", "number", r["best"]["mismatches"], r["provenance"]["sha256"], tol=0)
    return out


if __name__ == "__main__":
    assert sources.mode() == "fixtures", "build gold from the committed fixtures only"
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=str(ROOT / "evals" / "questions.jsonl"),
                    help="where to write; CI points this at a temporary file and diffs the result")
    path = pathlib.Path(ap.parse_args().out)
    qs = q()
    path.write_text("".join(json.dumps(x) + "\n" for x in qs))
    print(f"{len(qs)} questions -> {path}", file=sys.stderr)
