# Evaluation (v0.2)

The plan: 40 questions drawn from real IVD jobs, each with a gold answer a
script can check, asked of the same model with and without these tools. The model is Claude by
default, or any local or self-hosted model behind an OpenAI-compatible endpoint
(`run_eval.py --provider openai`, see `local_llm.py`).

Question kinds, 10 each:

| Kind | Example | Why it discriminates |
| --- | --- | --- |
| Inclusivity lookups | How many records in this set have a mismatch under the forward primer? | Depends on data, not on recall |
| Rule application | Under these rules, does this oligo pass? | Tests whether rules are applied or approximated |
| Residue mapping | Which UniProt position is author residue 203 of this chain? | Numbering offsets are a classic confident-wrong answer |
| Traps | An obsolete ID, a wrong wild-type residue, a set too small to support a percentage, a missing threshold | The correct answer is to decline and say why |

Scoring is by script, with no LLM judge for the main number. Each answer is
labelled correct, wrong, or correctly declined; confidently wrong answers are
reported on their own line, because that is the failure that matters here.

Both arms replay from the same pinned snapshot so the data cannot drift between
them. Results land in `eval/results/` with model id, date and snapshot hash.

The question set is small and written by the author. It is published here so
anyone can rerun it and disagree.
