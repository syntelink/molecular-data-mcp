"""Build the bundled demo genome set.

The records this writes are SYNTHETIC. They are built around the published CDC
2019-nCoV_N1 binding sites so that the demo exercises every path in the engine
without a network call, and they are labelled as synthetic in the FASTA header
and in the sidecar JSON. They are not real isolates and must never be used as
evidence about any real assay or any real virus population.

Run: python scripts/make_fixtures.py
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from molecular_data_mcp.engine.scan import reverse_complement  # noqa: E402

FORWARD = "GACCCCAAAATCAGCGAAAT"
PROBE = "ACCCCGCATTACGTTTGGTGGACC"
REVERSE = "TCTGGTTACTGCCAGTTGAATCTG"

SEED = 20261214
FLANK = 120
GAP_ONE = 8
GAP_TWO = 7


def filler(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def build_reference(rng: random.Random) -> str:
    """A synthetic record carrying one perfect N1 amplicon."""
    return (
        filler(rng, FLANK)
        + FORWARD
        + filler(rng, GAP_ONE)
        + PROBE
        + filler(rng, GAP_TWO)
        + reverse_complement(REVERSE)
        + filler(rng, FLANK)
    )


def substitute(sequence: str, index: int, base: str) -> str:
    return sequence[:index] + base + sequence[index + 1 :]


def other_base(base: str) -> str:
    return {"A": "G", "G": "A", "C": "T", "T": "C"}[base]


def main() -> None:
    rng = random.Random(SEED)
    records: list[tuple[str, str, str]] = []

    forward_at = FLANK
    probe_at = FLANK + len(FORWARD) + GAP_ONE
    reverse_at = probe_at + len(PROBE) + GAP_TWO

    for number in range(1, 5):
        records.append(
            (
                f"DEMO-{number:03d}",
                build_reference(rng),
                "synthetic record, perfect match at all three N1 sites",
            )
        )

    # One mismatch in the middle of the forward primer: tolerated by the defaults.
    sequence = build_reference(rng)
    index = forward_at + 9
    records.append(
        (
            "DEMO-005",
            substitute(sequence, index, other_base(sequence[index])),
            "synthetic record, one mid-primer mismatch in the forward site",
        )
    )

    # A mismatch on the forward primer's 3'-terminal base: fails the 3' window rule.
    sequence = build_reference(rng)
    index = forward_at + len(FORWARD) - 1
    records.append(
        (
            "DEMO-006",
            substitute(sequence, index, other_base(sequence[index])),
            "synthetic record, mismatch at the forward primer 3' terminal base",
        )
    )

    # Three mismatches under the probe: over the mismatch limit and a large Tm drop.
    sequence = build_reference(rng)
    for offset in (4, 9, 14):
        index = probe_at + offset
        sequence = substitute(sequence, index, other_base(sequence[index]))
    records.append(("DEMO-007", sequence, "synthetic record, three mismatches under the probe site"))

    # An ambiguous base under the probe: not evaluable, never counted as a pass.
    sequence = build_reference(rng)
    records.append(
        (
            "DEMO-008",
            substitute(sequence, probe_at + 6, "N"),
            "synthetic record, ambiguous base under the probe site",
        )
    )

    # A record that stops inside the amplicon: the reverse site is simply absent.
    sequence = build_reference(rng)
    records.append(
        (
            "DEMO-009",
            sequence[: reverse_at + 6],
            "synthetic record, truncated inside the amplicon before the reverse site",
        )
    )

    # Unrelated sequence: no site at all for any oligo.
    records.append(("DEMO-010", filler(rng, 400), "synthetic record, unrelated sequence, no N1 sites"))

    # Two mismatches in the reverse primer: over the default limit of one.
    sequence = build_reference(rng)
    for offset in (3, 11):
        index = reverse_at + offset
        sequence = substitute(sequence, index, other_base(sequence[index]))
    records.append(("DEMO-011", sequence, "synthetic record, two mismatches in the reverse site"))

    out_dir = ROOT / "fixtures"
    out_dir.mkdir(exist_ok=True)
    fasta = out_dir / "demo-sars-cov-2-n1.fasta"
    lines: list[str] = []
    for accession, sequence, description in records:
        lines.append(f">{accession} SYNTHETIC {description}")
        for start in range(0, len(sequence), 70):
            lines.append(sequence[start : start + 70])
    fasta.write_text("\n".join(lines) + "\n")

    (out_dir / "demo-sars-cov-2-n1.json").write_text(
        json.dumps(
            {
                "name": "demo-sars-cov-2-n1",
                "synthetic": True,
                "seed": SEED,
                "built_by": "scripts/make_fixtures.py",
                "records": len(records),
                "note": (
                    "SYNTHETIC records built around the published CDC 2019-nCoV_N1 binding sites. "
                    "They exercise the engine offline and say nothing about any real virus "
                    "population or any real assay's performance."
                ),
            },
            indent=2,
        )
        + "\n"
    )
    print(f"wrote {fasta} with {len(records)} synthetic records")


if __name__ == "__main__":
    main()
