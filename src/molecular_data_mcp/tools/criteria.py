"""validate_criteria: the guardrail.

There is no data behind this tool. Its whole job is to stop an agent applying a
number it invented. The pattern comes from a case where a model turned "low
debt" into a threshold that matched 0 of 448 companies and then reported the
empty result as a finding.

The agent must declare where each number came from. Anything whose origin is
"model" is rejected, with the question to ask the user instead.
"""

from __future__ import annotations

from ..engine.rules import Rules

ACCEPTED_ORIGINS = {
    "user": "the user stated this value in the conversation",
    "assay_definition": "the value is written in the assay or panel definition",
    "published_guidance": "the value is quoted from a cited published source",
    "tool_default": "the documented default of this server, used knowingly",
}
REJECTED_ORIGIN = "model"

QUESTIONS = {
    "max_mismatches": "How many mismatches may an oligo have and still count as a match for your assay?",
    "three_prime_window": "How many bases at a primer's 3' end must be free of mismatches?",
    "probe_three_prime_window": "Does your 3'-end rule apply to probes, and over how many bases?",
    "primer_max_tm_drop_c": "What is the largest Tm drop you accept for a primer, in Celsius?",
    "probe_max_tm_drop_c": "What is the largest Tm drop you accept for a probe, in Celsius?",
    "min_site_tm_c": "What is your lowest acceptable site Tm, in Celsius?",
    "percent_detected": "What detection percentage counts as a pass for you, and over what window?",
}


def validate_criteria(criteria: list[dict] | None = None) -> dict:
    """Check that every threshold an agent plans to apply has a legitimate origin.

    Each entry: {"name": str, "value": number|string, "origin": str, "evidence": str}
    """
    if not criteria:
        return {
            "tool": "validate_criteria",
            "accepted": False,
            "reason": "no criteria given",
            "ask_the_user": [
                "Which acceptance criteria should I apply? I will not choose thresholds for you."
            ],
        }

    known_rules = set(Rules.__dataclass_fields__)
    accepted: list[dict] = []
    rejected: list[dict] = []
    questions: list[str] = []

    for index, item in enumerate(criteria, start=1):
        name = str(item.get("name", f"criterion-{index}"))
        origin = str(item.get("origin", REJECTED_ORIGIN)).lower()
        evidence = str(item.get("evidence", "")).strip()
        entry = {"name": name, "value": item.get("value"), "origin": origin, "evidence": evidence}

        if origin == REJECTED_ORIGIN or origin not in ACCEPTED_ORIGINS:
            entry["why"] = (
                "the origin is the model itself, so this number is not evidence"
                if origin == REJECTED_ORIGIN
                else f"unknown origin {origin!r}; use one of {sorted(ACCEPTED_ORIGINS)}"
            )
            rejected.append(entry)
            questions.append(
                QUESTIONS.get(name, f"Where should the value for {name!r} come from, and what should it be?")
            )
            continue

        if origin == "published_guidance" and not evidence:
            entry["why"] = "an origin of published_guidance needs the citation in 'evidence'"
            rejected.append(entry)
            questions.append(f"Which published source gives the value for {name!r}?")
            continue

        if name in known_rules or name in QUESTIONS:
            accepted.append(entry)
        else:
            entry["why"] = f"{name!r} is not a rule this server applies"
            rejected.append(entry)
            questions.append(f"What does {name!r} mean in terms of the rules this server supports?")

    return {
        "tool": "validate_criteria",
        "accepted": not rejected,
        "accepted_criteria": accepted,
        "rejected_criteria": rejected,
        "ask_the_user": questions,
        "instruction_to_the_agent": (
            "Apply only the accepted criteria. For each rejected one, ask the user the matching "
            "question and wait for an answer. Do not substitute a value of your own, and do not "
            "describe a rejected threshold as if it had been applied."
        )
        if rejected
        else "All criteria have a legitimate origin and may be applied.",
        "accepted_origins": ACCEPTED_ORIGINS,
    }
