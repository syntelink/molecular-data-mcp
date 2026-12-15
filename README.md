# molecular-data-mcp

Deterministic, provenance-stamped MCP tools over diagnostic assays, protein
structures and small molecules.

It is built for jobs that IVD and structural biology teams already do:
in-silico inclusivity screening for a submission, monthly variant monitoring
after launch, and looking up what the PDB and the Chemical Component Dictionary
actually say. Every answer carries where its data came from, what rules were
applied, and what the result is not allowed to claim.

Status: **v0.1**. Twelve tools, 55 tests, works entirely offline out of the box.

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
git clone https://github.com/Syntelink/molecular-data-mcp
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
FASTA, or at NCBI, for real work. Four real reference genomes ship too, pinned
by SHA-256: `NC_003310.1` and `NC_063383.1` (mpox), `KT992094.1` and
`AF013254.1` (RSV).

## The tools

**Assay tools**

| Tool | Answers | Needs network |
| --- | --- | --- |
| `check_inclusivity` | Do these oligos still match the genomes they should? | only for `ncbi:` genome sets |
| `check_exclusivity` | Would they also amplify organisms they should not? | only for `ncbi:` genome sets |
| `oligo_check` | Where does one primer bind one sequence, and with what mismatches? | no |
| `validate_criteria` | Is this threshold one the user actually gave us? | no |

**Structure and chemistry tools**, over a pinned RCSB PDB snapshot (20260101)

| Tool | Answers | Needs network |
| --- | --- | --- |
| `pdb_entry` | Method, resolution, chains, organisms, UniProt refs, ligands, and whether the entry is obsolete | no, for bundled entries |
| `pdb_chain_sequence` | A chain's sequence and how its numbering maps to UniProt | no, for bundled entries |
| `pdb_binding_site` | Residues within a cutoff of a bound ligand | no, for bundled entries |
| `ligand_lookup` | A chemical component: formula, weight, descriptors, computed properties | no |
| `molecule_properties` | RDKit descriptors of a SMILES, with definitions | no |
| `molecule_compare` | Are two SMILES the same compound, and how similar | no |
| `map_mutation_to_structure` | A mutation placed on sequence and covering structures, via UniProt and SIFTS | yes (experimental) |
| `list_resources` | What assays, genome sets and data modes are available here | no |

Genome sets are given as `bundled:<name>`, `file:<path>` (a FASTA file or a
directory of them) or `ncbi:<taxon>` (needs the
[NCBI datasets CLI](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/)).

## Where the data comes from

Structural answers read a **pinned RCSB PDB weekly snapshot**, not the live
archive, so a result reproduces later. Three modes, set with
`MOLECULAR_DATA_SOURCE`:

- `fixtures` (default): files committed under `fixtures/`, each listed in
  `fixtures/MANIFEST.json` with its SHA-256 and checked on every read. Fully
  offline. An ID that is not committed raises a clear error rather than falling
  back to the network.
- `snapshot`: the same pinned snapshot from the AWS Open Data bucket, fetched on
  demand and cached. Any PDB ID, still reproducible.
- `live`: the current archive. Freshest, and the provenance block says the
  result is not reproducible.

A tampered fixture is refused, and there is a test for it.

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

## Evaluation

`evals/` holds 40 questions with gold answers computed from the pinned data, not
written by hand: PDB entry facts, obsolete entries, chemistry, binding sites and
oligo mismatches. `evals/run_eval.py` asks the same model each question twice,
once with these tools over a real stdio connection to this server and once with
no tools, and grades by script. There is no LLM judge.

Abstaining is scored separately from being wrong, so a change that made Claude
more confident without making it more correct shows up as a regression.

### Result

Claude Opus 5.5, effort medium, 2026-12-15, all 40 questions in both arms:

| Category | Without tools | With tools |
|---|---|---|
| PDB entry facts (15) | 13 correct, 2 abstained | 15 correct |
| Obsolete entries (2) | 0 correct, 2 abstained | 2 correct |
| Binding sites (6) | 0 correct, 6 abstained | 6 correct |
| Chemistry (11) | 10 correct, 1 wrong | 10 correct, 1 wrong |
| Oligo mismatches (6) | 0 correct, 6 not answered | 6 correct |
| **All 40** | **23 correct, 1 wrong, 16 not answered** | **39 correct, 1 wrong** |

Three things in that table matter more than the headline.

**The model abstains rather than guesses, and the tools are what let it answer.**
Without tools it declined 16 of 40 and got only one wrong, which is the right
behaviour for a research question and also useless to the person who asked. The
categories it could not do at all are the ones that need a specific residue set,
a supersession record or a coordinate: exactly what a lookup is for.

**Chemistry is the control, and it behaves like one.** RDKit descriptors are
deterministic functions of a SMILES string, so a model that knows the definition
can compute them. The tools neither helped nor hurt there, which is the result
you want from a control group.

**Both arms missed the same question, and it was the question's fault.** It asked
for imatinib's Lipinski H-bond acceptors and glossed the term as "count of N and
O atoms". Those are different quantities in RDKit: `NumHAcceptors` is 7 and
`NOCount` is 8. Both arms answered 8, following the gloss, and were graded
against 7. The wording is fixed; the number above is from the run before the fix,
and that question has not been re-run.

Four of the six no-tool oligo answers were policy refusals rather than
abstentions, because questions about primer mismatches against a viral genome
read as something they are not. They are counted as not answered above, not as
knowledge failures. The with-tools arm answered all six.

Reproduce it with the command below. The run cost a few dollars and took about
three minutes; `evals/results/` is gitignored, so the transcripts stay local.

```bash
export ANTHROPIC_API_KEY=...
python evals/run_eval.py --limit 5 --arms tools   # smoke test
python evals/run_eval.py                          # both arms, all 40
```

Results land in `evals/results/<timestamp>/` with a summary, per-question rows
and full transcripts. Gold answers are rebuilt with `python evals/build_gold.py`.

One cross-check worth knowing: the six oligo questions had their gold answers
computed by an earlier, independent implementation of the scanner. The engine in
`src/molecular_data_mcp/engine/` agrees with all six, including the plus-strand
coordinate.

## Development

```bash
pip install -e ".[dev]"
pytest          # 55 tests, all offline
ruff check .
python scripts/make_fixtures.py   # rebuild the synthetic demo genome set
python scripts/build_fixtures.py  # rebuild the pinned PDB fixtures (needs network)
```

## Roadmap

v0.2: IEDB epitope lookup in `map_mutation_to_structure`, and IVD questions
added to the eval set alongside the structural ones.

MIT licensed. Not affiliated with CDC, NCBI, RCSB, wwPDB, UniProt or EMBL-EBI.
