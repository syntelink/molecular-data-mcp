# Safety and scope

This server works with pathogen sequence data, which is dual-use. The scope
below is a design choice, not a disclaimer, and it is enforced by what the code
does and does not contain.

## What it does

Read-only analysis of public records: given oligonucleotides and genomes, it
reports where they match and where they do not. That is detection assurance.
The output is a QC report for an assay team.

## What it deliberately does not do

- **No design of any kind.** It does not generate, suggest or optimise
  sequences: not primers, not probes, not proteins. It only scores what you
  give it.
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

## Reporting a problem

Open an issue. If you believe a tool could be misused in a way this document
does not cover, say so there and the scope will be narrowed.
