"""Loading an assay: either a bundled published panel or oligos passed inline."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

ASSAY_ROOT = Path(__file__).resolve().parent.parent / "_data" / "assays"
if not ASSAY_ROOT.exists():  # running from a source checkout
    ASSAY_ROOT = Path(__file__).resolve().parents[3] / "assays"

VALID_ROLES = {"forward", "reverse", "probe"}


class AssayError(ValueError):
    """The assay could not be read, and the caller needs to know why."""


@dataclass
class Assay:
    assay_id: str
    name: str
    oligos: list[dict]
    source: str = ""
    reference_url: str = ""
    target: str = ""

    def to_json(self) -> dict:
        return {
            "assay_id": self.assay_id,
            "name": self.name,
            "target": self.target,
            "source": self.source,
            "reference_url": self.reference_url,
            "oligos": [{k: v for k, v in o.items() if k != "seq"} for o in self.oligos],
        }


def list_assays() -> list[dict]:
    """Published assays bundled with the package."""
    out = []
    for path in sorted(ASSAY_ROOT.glob("*.json")):
        data = json.loads(path.read_text())
        out.append(
            {
                "assay_id": data["assay_id"],
                "name": data.get("name", ""),
                "target": data.get("target", ""),
                "oligos": len(data.get("oligos", [])),
                "source": data.get("source", ""),
            }
        )
    return out


def _validate(oligos: list[dict]) -> list[dict]:
    if not oligos:
        raise AssayError("no oligos given")
    cleaned = []
    for index, oligo in enumerate(oligos, start=1):
        sequence = str(oligo.get("seq", "")).strip().upper()
        if not sequence:
            raise AssayError(f"oligo {index} has no 'seq'")
        bad = sorted(set(sequence) - set("ACGTURYSWKMBDHVN"))
        if bad:
            raise AssayError(f"oligo {index} has characters that are not nucleotides: {', '.join(bad)}")
        role = str(oligo.get("role", "forward")).lower()
        if role not in VALID_ROLES:
            raise AssayError(f"oligo {index} has role {role!r}; use one of {sorted(VALID_ROLES)}")
        cleaned.append(
            {
                "name": str(oligo.get("name") or f"oligo-{index}"),
                "role": role,
                "amplicon": str(oligo.get("amplicon", "1")),
                "seq": sequence,
            }
        )
    return cleaned


def load_assay(assay_id: str = "", oligos: list[dict] | None = None) -> Assay:
    """Load a bundled assay by id, or wrap a caller-supplied oligo list."""
    if oligos:
        return Assay(
            assay_id=assay_id or "inline",
            name=assay_id or "oligos supplied by the caller",
            oligos=_validate(oligos),
            source="supplied by the caller in this request",
        )
    if not assay_id:
        available = ", ".join(a["assay_id"] for a in list_assays()) or "none"
        raise AssayError(f"give either assay_id or oligos. Bundled assays: {available}")
    path = ASSAY_ROOT / f"{assay_id}.json"
    if not path.exists():
        available = ", ".join(a["assay_id"] for a in list_assays()) or "none"
        raise AssayError(f"no bundled assay {assay_id!r}. Available: {available}")
    data = json.loads(path.read_text())
    return Assay(
        assay_id=data["assay_id"],
        name=data.get("name", assay_id),
        oligos=_validate(data.get("oligos", [])),
        source=data.get("source", ""),
        reference_url=data.get("reference_url", ""),
        target=data.get("target", ""),
    )
