# Safety and scope

This server works with pathogen sequence data, which is dual-use. The scope
below is a design choice, not a disclaimer, and it is enforced by what the code
does and does not contain.

## What it does

Read-only analysis of public records. Given oligonucleotides and genomes, it
reports where they match and where they do not, which is detection assurance for
an assay team. Given a PDB entry, a ligand or a SMILES string, it reports what
the archive says and what RDKit computes. The sources are the wwPDB archive
(CC0), the wwPDB Chemical Component Dictionary, public GenBank reference
genomes, and NCBI, UniProt and PDBe over the network when you ask for it.

## What it deliberately does not do

- **No design of any kind.** It does not generate, suggest or optimise
  sequences or molecules: not primers, not probes, not proteins, not compounds.
  It looks up public records and computes deterministic properties of inputs you
  already have.
- **No toxin, virulence or gain-of-function tooling.** There are no tools for
  those and there will not be.
- **No guidance on evading detection.** The same mismatch data read backwards
  would be a recipe for that. The tools return assay QC output: per-oligo match
  rates, Tm drops and accession lists for an assay owner. They do not rank
  positions by how well a change would defeat an assay, and that is not a
  direction this project will add.
- **No validation claims.** Every result states that it is an in-silico
  prediction that does not replace wet-lab reactivity testing. Nothing here is
  a regulatory submission, and no output should be filed as one without the
  analysis being reviewed by someone qualified to sign it.

## What the tools refuse to do quietly

- A record with ambiguous bases under an oligo is reported as **not evaluable**
  and excluded from the percentage. It is never counted as a match.
- A genome set too small to support a percentage gets a warning, not a number
  presented as meaningful.
- A threshold the model invented is rejected by `validate_criteria`, with the
  question to ask the user instead.
- Missing data is returned as `null` with a reason, never filled in.

## Why read-only lookups still need care

An agent that answers with plausible structural or chemical facts can mislead
research as surely as a malicious tool, so most of the safety work here is about
correctness and honesty:

- Obsolete and withdrawn PDB records are surfaced as obsolete, not silently
  answered from their successor.
- Errors are explicit (`not_found`, `invalid_input`, `not_in_fixtures`) so the
  model can say what it could not establish.
- Every answer traces to the exact bytes and code that produced it, by SHA-256.
- The eval scores abstaining separately from being wrong, so a change that made
  Claude more confident without making it more correct would show as a
  regression rather than as an improvement.

## If this is extended

Additions that would change the risk profile (generative design, toxicity or
potency prediction, pathogen-sequence search, synthesis planning) get a written
review before they are built: intended users, uplift over existing public tools,
misuse cases, and mitigations. Tools stay narrow and composable, with the policy
decision made where the context is.

## Reporting a problem

Open an issue. If you believe a tool could be misused in a way this document
does not cover, say so there and the scope will be narrowed.
