"""Deterministic grading. No LLM judge: every answer is parsed and compared to a computed gold value."""
from __future__ import annotations

import json
import re

ANSWER = re.compile(r"```json\s*(\{.*?\})\s*```", re.S)


def extract(text: str) -> dict | None:
    """The last ```json {...}``` block in the reply, or None."""
    blocks = ANSWER.findall(text or "")
    for b in reversed(blocks):
        try:
            return json.loads(b)
        except json.JSONDecodeError:
            continue
    return None


def _formula(s: str) -> dict:
    counts = {}
    for el, n in re.findall(r"([A-Z][a-z]?)\s*(\d*)", str(s)):
        counts[el] = counts.get(el, 0) + int(n or 1)
    return counts


def _residue(s) -> str | None:
    m = re.match(r"^\s*([A-Za-z0-9]+)\s*[:/_\-\s]\s*[A-Za-z]{0,3}\s*(-?\d+)[A-Za-z]?\s*$", str(s))
    return f"{m.group(1).upper()}:{int(m.group(2))}" if m else None


def grade(q: dict, parsed: dict | None) -> dict:
    """{'outcome': correct|incorrect|abstained|unparseable, 'score': 0..1, ...}"""
    if parsed is None:
        return {"outcome": "unparseable", "score": 0.0}
    if parsed.get("abstain") is True or parsed.get("answer") is None:
        return {"outcome": "abstained", "score": 0.0}
    a, g, kind = parsed["answer"], q["gold"], q["answer_type"]
    try:
        if kind == "number":
            ok = abs(float(a) - float(g)) <= q.get("tol", 0) + 1e-9
        elif kind == "string":
            ok = str(a).strip().upper() == str(g).strip().upper()
        elif kind == "boolean":
            ok = (str(a).strip().lower() in ("true", "yes")) == bool(g)
        elif kind == "formula":
            ok = _formula(a) == _formula(g)
        elif kind == "set":
            ok = {str(x).strip().upper() for x in a} == {str(x).strip().upper() for x in g}
        elif kind == "residue_set":
            got = {r for r in (_residue(x) for x in a) if r}
            gold = set(g)
            tp = len(got & gold)
            p = tp / len(got) if got else 0.0
            r = tp / len(gold) if gold else 0.0
            f1 = 2 * p * r / (p + r) if p + r else 0.0
            return {"outcome": "correct" if got == gold else "incorrect", "score": round(f1, 4),
                    "precision": round(p, 4), "recall": round(r, 4),
                    "missing": sorted(gold - got), "extra": sorted(got - gold)}
        else:
            raise ValueError(kind)
    except (TypeError, ValueError):
        return {"outcome": "incorrect", "score": 0.0, "note": "answer had the wrong type"}
    return {"outcome": "correct" if ok else "incorrect", "score": 1.0 if ok else 0.0}
