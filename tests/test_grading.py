import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "evals"))
from grading import extract, grade  # noqa: E402

QUESTIONS_PATH = Path(__file__).resolve().parents[1] / "evals" / "questions.jsonl"
QS = [json.loads(line) for line in QUESTIONS_PATH.read_text().splitlines()]


def test_gold_grades_correct():
    for q in QS:
        assert grade(q, {"answer": q["gold"], "abstain": False})["outcome"] == "correct", q["id"]


def test_extract_last_block():
    t = 'x ```json\n{"answer": 1}\n``` then ```json\n{"answer": 2, "abstain": false}\n```'
    assert extract(t) == {"answer": 2, "abstain": False}
    assert extract("no block") is None


def test_abstain_and_types():
    q = {"answer_type": "number", "gold": 1.74, "tol": 0.005}
    assert grade(q, {"answer": None, "abstain": True})["outcome"] == "abstained"
    assert grade(q, {"answer": "1.7"})["outcome"] == "incorrect"
    assert grade(q, {"answer": "abc"})["outcome"] == "incorrect"
    f = {"answer_type": "formula", "gold": "C34 H32 Fe N4 O4"}
    assert grade(f, {"answer": "C34H32FeN4O4"})["outcome"] == "correct"


def test_residue_set_partial_credit():
    q = {"answer_type": "residue_set", "gold": ["A:25", "B:25", "A:8"]}
    g = grade(q, {"answer": ["A:ASP25", "B/Asp25", "A:50"]})
    assert g["outcome"] == "incorrect" and g["missing"] == ["A:8"] and g["extra"] == ["A:50"]
    assert 0.6 < g["score"] < 0.7
