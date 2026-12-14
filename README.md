# molecular-data-mcp

Deterministic, provenance-stamped MCP tools that let Claude check whether a PCR
assay still detects what it is supposed to detect.

It is built for three jobs that IVD teams already do: in-silico inclusivity
screening for a submission, monthly variant monitoring after launch, and
placing a new mutation on a protein structure. Every answer carries where its
data came from, what rules were applied, and what the result is not allowed to
claim.

Status: **v0.1**. Four tools, 39 tests, works offline out of the box.

Built and maintained by [Syntelink](https://syntelink.com).

## Why this exists

Ask a model whether an assay still works against this month's sequences and it
will answer. The answer will be fluent, it will be reproducible-looking, and it
will be made up, because the data was released after training and the
calculation was never run.

The fix is not a better prompt. It is tools that do the calculation, refuse the
questions they cannot answer, and carry their provenance. Three specifics:

- **A record with an ambiguous base under an oligo is not evaluable.** It is
  reported as such and excluded from the percentage. It is never counted as a
  match, which is the direction that quietly inflates a result.
- **The headline percentage is never reported alone.** Genome-level detection
  is scored per amplicon, and the per-oligo breakdown comes with it, because
  "98% detected" hides the one primer that is drifting.
- **A threshold the model invented is rejected.** `validate_criteria` makes the
  agent declare where each number came from and hands back the question to ask
  the user instead.

## Install

```bash
uvx molecular-data-mcp          # run it
pip install molecular-data-mcp  # or install it
```

Claude Desktop, in `claude_desktop_config.json`:

```json
{
  "mcpServers": {
    "molecular-data": {
      "command": "uvx",
      "args": ["molecular-data-mcp"]
    }
  }
}
```

Then ask: *"Using the bundled CDC N1 assay and the demo genome set, check
inclusivity and tell me which oligo is weakest."*

## Try it without Claude

```bash
git clone https://github.com/consultvgr/molecular-data-mcp
cd molecular-data-mcp
pip install -e ".[dev]"
python scripts/demo.py
```

```
Assay:      CDC 2019-nCoV_N1
Genome set: bundled:demo-sars-cov-2-n1  (11 records)
Detected:   50.0%  (5 of 10 evaluable; 1 not evaluable)

oligo             role        match%  worst dTm  top reason
------------------------------------------------------------------------------
2019-nCoV_N1-F    forward      81.82       4.76  mismatch 0 base(s) from the 3' end
2019-nCoV_N1-P    probe         80.0      14.42  3 mismatches, limit is 1
2019-nCoV_N1-R    reverse      72.73       9.65  no binding site found within the r

  ! 1 record(s) could not be read at one or more sites and are excluded from the
    percentage rather than counted as matches.
  ! Weakest oligo: 2019-nCoV_N1-R (reverse) matches 72.73% of evaluated genomes.
```

The bundled genome set is **synthetic**: eleven records built around the
published CDC N1 binding sites so the demo exercises every path offline. It
says nothing about any real virus population. Point `--genome-set` at your own
FASTA, or at NCBI, for real work.

## The tools

| Tool | Answers | Needs network |
| --- | --- | --- |
| `check_inclusivity` | Do these oligos still match the genomes they should? | only for `ncbi:` genome sets |
| `check_exclusivity` | Would they also amplify organisms they should not? | only for `ncbi:` genome sets |
| `validate_criteria` | Is this threshold something the user actually gave us? | no |
| `map_mutation_to_structure` | Where does this mutation sit on the sequence and on covering structures? | yes (experimental in v0.1) |
| `list_resources` | What assays and genome sets are available here? | no |

Genome sets are given as `bundled:<name>`, `file:<path>` (a FASTA file or a
directory of them) or `ncbi:<taxon>` (needs the
[NCBI datasets CLI](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/)).

## How the scoring works

Standard, published practice, implemented so it can be re-run:

1. Expand IUPAC codes, find candidate sites with short exact seeds on both
   strands, extend each without gaps.
2. Count mismatches, note how far the closest one sits from the oligo's 3' end,
   and compute the duplex Tm with primer3 under stated reaction conditions.
3. Apply the rules: mismatch limit, 3'-end window (per role, off for probes by
   default), Tm-drop limit, optional site-Tm floor.
4. Score per amplicon: a genome counts as detected when a forward primer, a
   reverse primer and any probe all pass, the primers face each other, and the
   product fits within `max_amplicon_bp`.

Defaults are in `engine/rules.py`. **They are ordinary starting values, not
validated acceptance criteria**, and every result says so. Your criteria are
yours to set; pass them in `rules`.

Known limits, documented because they matter:

- Seed-and-extend misses a site when mismatches are scattered enough to leave
  no clean seed window. The tool reports no site rather than a match, and
  `seed_length` can be lowered. There is a test for exactly this.
- Tm values depend on the primer3 version, which is pinned and recorded in
  every result.
- `scoring_version` goes up whenever a rule's meaning changes, so an older
  answer stays reproducible.

## Provenance

Every result carries a block like this:

```json
"provenance": {
  "generated_at": "2026-12-14T20:41:07+00:00",
  "engine": {"package": "0.1.0", "scoring_version": 1, "primer3": "2.4.0"},
  "input_digest": "9f2c...",
  "sources": [{"name": "bundled:demo-sars-cov-2-n1", "records": 11, "sha256": "..."}],
  "claim_limits": ["In-silico prediction only. It does not replace wet-lab reactivity testing.", "..."]
}
```

## How this relates to Syntelink AssayMonitor

This repository is the method, published so it can be inspected and re-run.
[Syntelink AssayMonitor](https://syntelink.com) is a commercial service built
on the same ideas. They are deliberately different things:

| | molecular-data-mcp (this repo) | Syntelink AssayMonitor |
| --- | --- | --- |
| What it is | An MCP server you run yourself | A monthly monitoring service |
| Assays | Published panels, or your own, passed in per call | Customer panels, held per tenant |
| Rules | Documented defaults you override per call | Locked reference profile, customer criteria with written rationale |
| Output | JSON for an agent | Audit-ready report, evidence and a run record |
| Scope | Scoring an assay against sequences you supply | Scheduled runs, retention, alerting and the paper trail |

Nothing in this repository is a validated acceptance criterion, a regulatory
deliverable, or a statement about how any product performs. If you need a
monthly record you can hand to a reviewer, that is what the service is for.

## Safety

Read [SAFETY.md](SAFETY.md). Short version: read-only access to public
databases, no sequence design of any kind, and results framed as predictions
that need wet-lab confirmation.

## Development

```bash
pip install -e ".[dev]"
pytest          # 39 tests, all offline
ruff check .
python scripts/make_fixtures.py   # rebuild the synthetic demo set
```

## Roadmap

v0.2 widens it beyond IVD: `get_structure`, `search_structures`, `get_protein`
and `compute_properties`, plus IEDB epitope lookup in
`map_mutation_to_structure`, and an evaluation comparing Claude's accuracy with
and without the tools.

MIT licensed. Not affiliated with CDC, NCBI, RCSB, UniProt or EMBL-EBI.
