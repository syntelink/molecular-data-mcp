"""Provenance stamps.

Every tool result carries one of these. The point is that somebody reading the
answer in six months can tell where each number came from, re-run it, and see
what the result is not allowed to claim.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from datetime import UTC, datetime

from . import __version__
from .engine import SCORING_VERSION

#: Printed on every result that involves sequence analysis. These are the
#: limits of the method itself, not boilerplate: each one has bitten somebody.
SEQUENCE_CLAIM_LIMITS = (
    "In-silico prediction only. It does not replace wet-lab reactivity testing.",
    "Public sequence records are unevenly sampled by geography, date and submitter.",
    "Records with ambiguous bases under an oligo are reported as not evaluable, never as matches.",
    "The default thresholds are ordinary starting values, not validated acceptance criteria.",
)

STRUCTURE_CLAIM_LIMITS = (
    "Residue mapping reflects the current SIFTS mapping for the entry, which can change.",
    "An epitope overlap is evidence to investigate, not proof that binding is affected.",
)


def sha256_of(payload: object) -> str:
    """Stable SHA-256 of any JSON-serialisable payload."""
    text = json.dumps(payload, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(text.encode()).hexdigest()


@dataclass
class SourceRecord:
    """One data source consulted while answering."""

    name: str
    url: str = ""
    query: str = ""
    retrieved_at: str = ""
    records: int | None = None
    sha256: str = ""
    note: str = ""

    def to_json(self) -> dict:
        return {key: value for key, value in self.__dict__.items() if value not in ("", None)}


@dataclass
class Provenance:
    """The provenance block attached to a tool result."""

    sources: list[SourceRecord] = field(default_factory=list)
    claim_limits: tuple[str, ...] = SEQUENCE_CLAIM_LIMITS
    inputs: dict = field(default_factory=dict)

    def add(self, source: SourceRecord) -> SourceRecord:
        self.sources.append(source)
        return source

    def to_json(self) -> dict:
        return {
            "generated_at": datetime.now(UTC).isoformat(timespec="seconds"),
            "engine": {
                "package": __version__,
                "scoring_version": SCORING_VERSION,
                "primer3": _primer3_version(),
            },
            "inputs": self.inputs,
            "input_digest": sha256_of(self.inputs),
            "sources": [source.to_json() for source in self.sources],
            "claim_limits": list(self.claim_limits),
        }


def _primer3_version() -> str:
    try:
        from importlib.metadata import version

        return version("primer3-py")
    except Exception:  # pragma: no cover - metadata missing in odd installs
        return "unknown"


def now_iso() -> str:
    return datetime.now(UTC).isoformat(timespec="seconds")
