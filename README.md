# molecular-data-mcp

**Deterministic, provenance-stamped tools that let Claude answer questions about protein structures, ligands, small molecules and PCR oligos from the data instead of from memory.**

An MCP server with seven tools over the RCSB Protein Data Bank, the wwPDB Chemical Component Dictionary, RDKit, and nucleotide reference genomes. It also ships an eval that asks Claude the same 40 questions with and without the tools, then grades every answer against a computed gold value.

## Why

In scientific work, the hard part of using an agent is the data underneath it. A plausible answer is not good enough when one wrong record changes the conclusion. Examples:

- **PDB 6WRD** looks like an ordinary cryo-EM entry, but it was **withdrawn in 2020 and replaced by 7KHI**. A model recalling it from memory will happily quote its resolution.
- **Imatinib's molecular weight** is 493.603 in the PDB's Chemical Component Dictionary and 493.615 from RDKit. Both are right. They use different atomic-weight tables, so an answer is only auditable if it says which one it used.
- **The CDC mpox forward primer** matches the clade I reference perfectly. Against the clade IIb reference it has one mismatch, 21 bases from the 3′ end. You can only learn that by aligning it.

## What "research-grade" means here

| Property | How it's built |
|---|---|
| **Correct** | Every value comes from parsing the source file (gemmi for mmCIF, RDKit for chemistry). Nothing is recalled or filled in with a default. `tests/test_anchors.py` checks the parsers against independently published facts: 4HHB at 1.74 Å, HIV protease Asp25 contacting indinavir, ABL Thr315 contacting imatinib, EGFR Met769 contacting erlotinib. |
| **Reproducible** | By default, data comes from the **RCSB PDB weekly snapshot of 2026‑01‑01** (AWS Open Data, `s3://pdbsnapshots`). That snapshot never changes. Fixtures are committed with SHA‑256s in `fixtures/MANIFEST.json`, a tampered file is refused, and every dependency is pinned in `uv.lock`. |
| **Auditable** | Every result carries a `provenance` block: source, snapshot, URL, SHA‑256 of the exact bytes parsed, and the versions of moldata-mcp, gemmi and RDKit. The eval saves every request, tool call and tool result. |
| **Fails loudly** | Obsolete entries come back as `OBSOLETE` with their successor. Unknown IDs, absent ligands and bad SMILES return `{"error", "kind"}`, never a guess. |

```jsonc
// pdb_entry("6WRD")
{
  "pdb_id": "6WRD", "status": "OBSOLETE", "resolution_angstrom": 3.62,
  "obsolete": {"obsoleted": "28-OCT-20", "superseded_by": ["7KHI"]},
  "notes": ["This entry was withdrawn on 28-OCT-20 and superseded by 7KHI. Use the successor for current data."],
  "provenance": {
    "source": "fixtures", "snapshot": "20260101",
    "url": "https://pdbsnapshots.s3.us-west-2.amazonaws.com/20260101/pub/pdb/data/structures/obsolete/mmCIF/wr/6wrd.cif.gz",
    "sha256": "f5ec51d7…3410e", "software": {"moldata_mcp": "0.1.0", "gemmi": "0.7.5", "rdkit": "2026.09.3"},
    "reproducible": true
  }
}
```

## Tools

| Tool | Answers |
|---|---|
| `pdb_entry` | Status (current or obsolete, plus successor), title, method, resolution and the mmCIF field it came from, release and revision dates, entities with chains, organism and UniProt cross-references, ligands |
| `pdb_chain_sequence` | Canonical sequence of a chain and its alignment to UniProt |
| `pdb_binding_site` | Residues within N Å of each copy of a ligand, with the closest distance (heavy atoms, model 1, author numbering) |
| `ligand_lookup` | Chemical Component Dictionary record (name, formula, weight, charge, SMILES/InChI) plus RDKit properties |
| `molecule_properties` | RDKit descriptors for a SMILES (MW, exact mass, HBD/HBA, rotatable bonds, TPSA, cLogP, stereocenters, Rule-of-5 violations), each with its definition |
| `molecule_compare` | Same compound (InChIKey)? Same connectivity? Morgan-2 Tanimoto similarity |
| `oligo_check` | Where a primer or probe binds a sequence: both strands, IUPAC-aware, mismatch positions and the 3′-end window. The rules are ported from [Syntelink AssayMonitor](https://syntelink.com) |

## Quick start

```bash
git clone https://github.com/consultvgr/molecular-data-mcp && cd molecular-data-mcp
uv sync
uv run pytest -q                                   # 16 tests, offline

claude mcp add moldata -- uv run --directory "$PWD" moldata-mcp     # Claude Code
```

Claude Desktop (`claude_desktop_config.json`):

```json
{"mcpServers": {"moldata": {"command": "uv", "args": ["run", "--directory", "/path/to/molecular-data-mcp", "moldata-mcp"]}}}
```

**Data source** (`MOLDATA_SOURCE`):

- `fixtures` (default): offline, using the committed snapshot files.
- `snapshot`: any PDB ID from the same pinned snapshot, fetched once and cached by SHA‑256.
- `live`: files.rcsb.org. This is the freshest data, but the answer is marked `"reproducible": false` and carries a fetch timestamp.

## The eval

`evals/questions.jsonl` has 40 questions in five groups:

- entry metadata (15)
- obsolete-entry traps (2)
- ligand binding-site residue sets (6)
- chemistry (11)
- PCR oligo matching on real mpox and RSV reference genomes (6)

`evals/build_gold.py` computes each gold answer from the pinned fixtures, and the question text names the snapshot date so the no-tools arm is not penalized for later revisions.

Grading is deterministic. There's no LLM judge. Numbers must match within a stated tolerance, residue sets must match exactly (F1 is reported as well), and **abstaining is scored separately from being wrong**. For research use, a confident wrong answer is the failure that matters.

```bash
ant auth login        # or export ANTHROPIC_API_KEY=...
uv run --extra eval python evals/run_eval.py      # claude-opus-5-5, both arms, ~80 requests
```

The tools arm talks to the real server over stdio, exactly as Claude Code would. Results go to `evals/results/<timestamp>/`: `summary.md`, `results.jsonl`, and one transcript per question.

**Results:** _first run pending (see `evals/results/`)._

## Limitations (on purpose, for a one-week scope)

- UniProt accessions come from the PDB's own cross-references (`struct_ref`), not from the UniProt API.
- Binding sites use model 1 only and a distance cutoff. They are not an interaction classifier.
- Oligo matching is ungapped and does not compute Tm. A Tm without its reaction conditions isn't auditable. Syntelink's full scanner does compute Tm.
- Fixtures cover 14 PDB entries, 9 ligands and 4 genomes. `snapshot` mode covers the whole archive.

## Responsible use

See [RESPONSIBLE_USE.md](RESPONSIBLE_USE.md). In short, the tools are read-only lookups and measurements over public reference data. They do not design, generate, optimize or rank molecules or sequences.

## License

MIT. PDB data is CC0 (wwPDB). The bundled GenBank records are public NCBI data.
