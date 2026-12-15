"""Where every byte comes from, and the record that proves it.

Three modes, chosen with MOLECULAR_DATA_SOURCE:

- ``fixtures`` (default): files committed under ``fixtures/``, copied unchanged from
  the RCSB PDB weekly snapshot named in ``fixtures/MANIFEST.json``. Fully offline;
  every answer reproduces byte for byte. Unknown IDs raise ``NotInFixtures``.
- ``snapshot``: the same pinned RCSB snapshot (AWS Open Data bucket
  ``pdbsnapshots``), fetched on demand and cached by SHA-256. Any PDB ID, still
  reproducible, because a snapshot never changes.
- ``live``: files.rcsb.org, the current archive. Freshest, not reproducible later;
  the provenance record says so and carries the fetch time.

Every tool result carries a ``provenance`` block built here: source, snapshot,
URL, SHA-256 of the exact bytes parsed, and the versions of this package and of the
parsers. Two runs that agree on that block parsed the same data with the same code.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path

import gemmi
import rdkit

from . import __version__

REPO_ROOT = Path(__file__).resolve().parents[3]
FIXTURES = Path(os.environ.get("MOLECULAR_DATA_FIXTURES", REPO_ROOT / "fixtures"))
CACHE = Path(os.environ.get("MOLECULAR_DATA_CACHE", Path.home() / ".cache" / "molecular-data-mcp"))
SNAPSHOT = os.environ.get("MOLECULAR_DATA_SNAPSHOT", "20260101")
SNAPSHOT_BASE = "https://pdbsnapshots.s3.us-west-2.amazonaws.com/{snap}/pub/pdb"
LIVE_BASE = "https://files.rcsb.org"


class NotInFixtures(LookupError):
    """The ID is not in the committed fixtures and the mode forbids the network."""


class NotFound(LookupError):
    """The source has no such record (for a PDB ID: never issued, or withdrawn)."""


def mode() -> str:
    m = os.environ.get("MOLECULAR_DATA_SOURCE", "fixtures")
    if m not in ("fixtures", "snapshot", "live"):
        raise ValueError(f"MOLECULAR_DATA_SOURCE must be fixtures, snapshot or live, not {m!r}")
    return m


def software() -> dict:
    return {"molecular_data_mcp": __version__, "gemmi": gemmi.__version__, "rdkit": rdkit.__version__}


@dataclass
class Blob:
    """Bytes plus where they came from."""

    data: bytes
    source: str
    url: str
    snapshot: str | None
    sha256: str = ""
    retrieved: str | None = None  # only set for live fetches; fixtures and snapshots are timeless
    notes: list[str] = field(default_factory=list)

    def __post_init__(self):
        if not self.sha256:
            self.sha256 = hashlib.sha256(self.data).hexdigest()

    def text(self) -> str:
        raw = gzip.decompress(self.data) if self.data[:2] == b"\x1f\x8b" else self.data
        return raw.decode("utf-8")

    def provenance(self, **extra) -> dict:
        rec = {
            "source": self.source,
            "snapshot": self.snapshot,
            "url": self.url,
            "sha256": self.sha256,
            "software": software(),
        }
        if self.retrieved:
            rec["retrieved_utc"] = self.retrieved
            rec["reproducible"] = False
        else:
            rec["reproducible"] = True
        if self.notes:
            rec["notes"] = list(self.notes)
        rec.update(extra)
        return rec


def _http_get(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": f"molecular-data-mcp/{__version__}"})
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            return r.read()
    except urllib.error.HTTPError as e:
        if e.code in (403, 404):
            raise NotFound(url) from e
        raise


def _manifest() -> dict:
    p = FIXTURES / "MANIFEST.json"
    return json.loads(p.read_text()) if p.exists() else {"snapshot": SNAPSHOT, "files": {}}


def _fixture(rel: str) -> Blob:
    man = _manifest()
    entry = man["files"].get(rel)
    if entry is None:
        raise NotInFixtures(rel)
    data = (FIXTURES / rel).read_bytes()
    sha = hashlib.sha256(data).hexdigest()
    if sha != entry["sha256"]:
        raise RuntimeError(f"fixture {rel} does not match MANIFEST.json (sha256 {sha})")
    return Blob(data, "fixtures", entry["url"], man["snapshot"], sha)


def _cached(url: str) -> bytes:
    key = hashlib.sha256(url.encode()).hexdigest()
    p = CACHE / key
    if p.exists():
        return p.read_bytes()
    data = _http_get(url)
    CACHE.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".tmp")
    tmp.write_bytes(data)
    tmp.replace(p)
    return data


def snapshot_url(rel: str, snap: str | None = None) -> str:
    return f"{SNAPSHOT_BASE.format(snap=snap or SNAPSHOT)}/{rel}"


def pdb_rel(pdb_id: str, obsolete: bool = False) -> str:
    i = pdb_id.lower()
    kind = "obsolete" if obsolete else "divided"
    return f"data/structures/{kind}/mmCIF/{i[1:3]}/{i}.cif.gz"


def get(rel: str, live_url: str | None = None) -> Blob:
    """Fetch a snapshot-relative path in the current mode."""
    m = mode()
    if m == "fixtures":
        return _fixture(rel)
    if m == "snapshot":
        url = snapshot_url(rel)
        return Blob(_cached(url), "rcsb-pdb-snapshot", url, SNAPSHOT)
    if live_url is None:
        raise NotFound(f"{rel} has no live equivalent")
    now = datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
    return Blob(_http_get(live_url), "rcsb-live", live_url, None, retrieved=now)
