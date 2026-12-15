import json
import shutil

import pytest

from molecular_data_mcp import server
from molecular_data_mcp.moldata import chem, pdb, sources


def test_every_result_carries_provenance():
    man = json.loads((sources.FIXTURES / "MANIFEST.json").read_text())
    e = pdb.entry("1HSG")
    p = e["provenance"]
    assert p["snapshot"] == man["snapshot"] == "20260101"
    assert p["sha256"] == man["files"][sources.pdb_rel("1HSG")]["sha256"]
    assert p["reproducible"] is True
    assert set(p["software"]) == {"molecular_data_mcp", "gemmi", "rdkit"}
    assert chem.ligand("HEM")["provenance"]["url"].endswith("components.cif.gz")


def test_tampered_fixture_is_refused(tmp_path, monkeypatch):
    fx = tmp_path / "fixtures"
    shutil.copytree(sources.FIXTURES, fx)
    rel = sources.pdb_rel("4HHB")
    (fx / rel).write_bytes((fx / rel).read_bytes() + b"x")
    monkeypatch.setattr(sources, "FIXTURES", fx)
    with pytest.raises(RuntimeError, match="does not match MANIFEST"):
        pdb.entry("4HHB")


def test_errors_are_structured_not_guessed():
    assert server._structural(pdb.entry, "9ZZZ")["kind"] == "not_in_fixtures"
    assert server._structural(pdb.entry, "hemoglobin")["kind"] == "invalid_input"
    assert server._structural(chem.properties, "C1CC")["kind"] == "invalid_input"
    r = server._structural(pdb.binding_site, "4HHB", "STI")
    assert r["kind"] == "not_found" and "HEM" in r["error"]


def test_deterministic():
    a = pdb.binding_site("2RH1", "CAU")
    b = pdb.binding_site("2RH1", "CAU")
    assert json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)
