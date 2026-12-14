"""Run the inclusivity check from the command line, without Claude.

    python scripts/demo.py
    python scripts/demo.py --genome-set file:/path/to/genomes.fasta
    python scripts/demo.py --rules '{"max_mismatches": 0}'

Useful for seeing what the MCP tool returns, and for checking a result by hand.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from molecular_data_mcp.tools.inclusivity import check_inclusivity  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assay", default="cdc-2019-ncov-n1")
    parser.add_argument("--genome-set", default="bundled:demo-sars-cov-2-n1")
    parser.add_argument("--released-after", default="")
    parser.add_argument("--max-genomes", type=int, default=200)
    parser.add_argument("--rules", default="", help="JSON object of rule overrides")
    parser.add_argument("--json", action="store_true", help="print the whole result as JSON")
    args = parser.parse_args()

    result = check_inclusivity(
        assay_id=args.assay,
        genome_set=args.genome_set,
        released_after=args.released_after,
        max_genomes=args.max_genomes,
        rules=json.loads(args.rules) if args.rules else None,
    )

    if args.json:
        print(json.dumps(result, indent=2))
        return 0

    genomes = result["genomes"]
    print(f"\nAssay:      {result['assay']['name']}")
    print(f"Genome set: {genomes['requested_set']}  ({genomes['total']} records)")
    print(
        f"Detected:   {result['percent_detected']}%  "
        f"({genomes['detected']} of {genomes['evaluable']} evaluable; "
        f"{genomes['not_evaluable']} not evaluable)\n"
    )
    print(f"{'oligo':<18}{'role':<10}{'match%':>8}{'worst dTm':>11}  top reason")
    print("-" * 78)
    for oligo in result["by_oligo"]:
        reason = oligo["top_reasons"][0]["reason"] if oligo["top_reasons"] else "-"
        drop = oligo["worst_tm_drop_c"]
        print(
            f"{oligo['oligo']:<18}{oligo['role']:<10}"
            f"{str(oligo['percent_matching']):>8}{str(drop):>11}  {reason[:34]}"
        )
    print()
    for warning in result["warnings"]:
        print(f"  ! {warning}")
    for limit in result["provenance"]["claim_limits"]:
        print(f"  . {limit}")
    print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
