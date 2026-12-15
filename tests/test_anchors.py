"""Parser output checked against values published independently of this code."""
from molecular_data_mcp.moldata import chem, oligo, pdb


def test_hemoglobin_4hhb():
    e = pdb.entry("4HHB")  # Fermi, Perutz et al. 1984: deoxy human hemoglobin at 1.74 Å
    assert e["resolution_angstrom"] == 1.74
    assert e["methods"] == ["X-RAY DIFFRACTION"]
    accs = {r["accession"] for x in e["entities"] if x.get("chains") for r in x["references"]}
    assert accs == {"P69905", "P68871"}  # HBA_HUMAN, HBB_HUMAN
    assert "HEM" in e["ligands"]


def test_obsolete_entry_points_to_successor():
    e = pdb.entry("6WRD")
    assert e["status"] == "OBSOLETE"
    assert e["obsolete"]["superseded_by"] == ["7KHI"]
    assert e["notes"]


def test_imatinib_ccd():
    sti = chem.ligand("STI")
    assert sti["formula"] == "C29 H31 N7 O"
    assert abs(sti["formula_weight"] - 493.6) < 0.01
    assert sti["computed_from_smiles"]["formula"] == "C29H31N7O"


def test_known_contact_residues():
    # HIV-1 protease catalytic aspartates; ABL gatekeeper Thr315; EGFR hinge Met769
    hsg = {(r["chain"], r["auth_seq_id"]) for s in pdb.binding_site("1HSG", "MK1")["sites"] for r in s["residues"]}
    assert {("A", 25), ("B", 25)} <= hsg
    iep = {r["auth_seq_id"] for r in pdb.binding_site("1IEP", "STI")["sites"][0]["residues"]}
    assert 315 in iep
    m17 = {r["auth_seq_id"] for r in pdb.binding_site("1M17", "AQ4")["sites"][0]["residues"]}
    assert 769 in m17


def test_mpox_clade_iib_mismatch():
    # Syntelink AssayMonitor tests/reference: CDC generic MPXV forward primer, 1 mismatch on clade IIb
    assert oligo.check("GGAAAATGTAAAGACAACGAATACAG", "NC_003310.1")["best"]["mismatches"] == 0
    b = oligo.check("GGAAAATGTAAAGACAACGAATACAG", "NC_063383.1")["best"]
    assert b["mismatches"] == 1 and not b["three_prime_mismatch"]


def test_iupac_and_strands():
    target = "TTTT" + "ACGTACGGTTCAAGTC" + "TTTT"
    r = oligo.check("ACGTACGRTTCAAGTC", target)  # R matches G
    assert r["best"]["mismatches"] == 0 and r["best"]["strand"] == "+" and r["best"]["start"] == 5
    r = oligo.check(oligo.revcomp("ACGTACGGTTCAAGTC"), target)
    assert r["best"]["mismatches"] == 0 and r["best"]["strand"] == "-" and r["best"]["start"] == 5
