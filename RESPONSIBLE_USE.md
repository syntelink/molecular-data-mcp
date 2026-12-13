# Responsible use

Life-science tooling for agents sits in a dual-use domain. These are the norms this project holds itself to and why.

## What the tools do and do not do

- **Read and measure only.** Every tool looks up a public reference record or computes a deterministic property of an input the user already has. No tool generates, designs, mutates, optimizes or ranks molecules, proteins or nucleic-acid sequences.
- **Public data only.** The sources are the wwPDB archive (CC0), the wwPDB Chemical Component Dictionary, and four public GenBank reference genomes. There are no access-controlled or proprietary data sources and no user data.
- **Diagnostics, not enhancement.** `oligo_check` answers the question a diagnostics lab asks: *does my existing assay still bind?* It reports mismatches for a given oligo against a given sequence. It does not search for sequences, suggest primers, or relate sequence to pathogenicity, transmissibility or host range.

## Why lookups still need care

An agent that confidently answers with plausible structural or chemical facts can mislead research as surely as a malicious tool. So the safety work here is mostly about **correctness and honesty**:

- Obsolete and withdrawn records are surfaced, not silently used.
- Errors are explicit (`not_found`, `invalid_input`, `not_in_fixtures`) so the model can say what it could not establish.
- Every answer is traceable to the exact bytes and code that produced it (`provenance`).
- The eval scores *abstaining* separately from *being wrong*, so a tool that makes Claude more confident without making it more correct would show up as a regression.

## If this were extended

Additions that would change the risk profile (generative design, toxicity or potency prediction, pathogen-sequence search, synthesis planning) should get a written review before they are built. That review should state the intended users, the uplift relative to existing public tools, the misuse cases, and the mitigations (scope limits, logging, access control, refusal paths). Tools should stay narrow and composable, with the policy decision made where the context is.

## Reporting

Open an issue for incorrect results, or contact the maintainer privately about any misuse concern.
