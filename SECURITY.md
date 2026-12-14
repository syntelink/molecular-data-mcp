# Security policy

## Reporting a vulnerability

Email contact@syntelink.com with "molecular-data-mcp" in the subject, or open a
GitHub security advisory on this repository. Please do not open a public issue
for a vulnerability.

Expect an acknowledgement within five working days.

## What counts as a security issue here

This server reads public databases and writes nothing, so the interesting risks
are about what it hands back to an agent:

- A path that reads or writes a file outside the one the caller asked for.
- A crafted sequence, assay or genome file that executes code or exhausts
  memory rather than being rejected.
- A result that reports data as sourced and verified when it was not, because
  that is how a wrong number reaches a regulatory file.

Scope limits, outages and wrong scientific answers are ordinary issues, not
security ones. Please report those in the issue tracker, with the input that
produced them.

## Supported versions

The latest release on the default branch. There are no backports at v0.x.
