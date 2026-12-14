# Contributing

Issues and pull requests are welcome. Two rules keep the project honest:

1. **Every tool result stays reproducible.** No wall-clock branching, no
   unordered iteration in output, no model call inside a tool. If a rule's
   meaning changes, raise `SCORING_VERSION`.
2. **Every tool says what it cannot answer.** A new tool needs its limits in
   the description, in `claim_limits`, and in a test.

Before opening a pull request: `ruff check . && pytest -q`.

New data sources must be public, free and read-only. Please read
[SAFETY.md](SAFETY.md) first; contributions that add design or evasion
capability will be declined.
