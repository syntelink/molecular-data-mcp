#!/usr/bin/env python3
"""Ask Claude every question in questions.jsonl twice: with the molecular-data-mcp tools, and without any tools.

The tools arm talks to the real MCP server over stdio (the same process Claude Code
would launch), so the eval exercises the shipped interface, not a shortcut. Every
request, tool call and tool result is written to a transcript for audit.

    ant auth login            # or export ANTHROPIC_API_KEY=...
    uv run --extra eval python evals/run_eval.py                    # both arms, all 40 questions
    uv run --extra eval python evals/run_eval.py --limit 5 --arms tools

Output: evals/results/<UTC timestamp>/{results.jsonl, transcripts/, summary.md}
"""
from __future__ import annotations

import argparse
import asyncio
import json
import sys
import time
from collections import Counter, defaultdict
from datetime import UTC, datetime
from pathlib import Path

import anthropic
from mcp import Client
from mcp.client.stdio import StdioServerParameters

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from grading import extract, grade  # noqa: E402

SYSTEM = """You are assisting a structural biology and assay-development team. Answers feed into research \
decisions, so a wrong answer is worse than no answer.

End every reply with exactly one fenced JSON block:
```json
{"answer": <your answer in the requested type>, "abstain": false}
```
If you cannot establish the answer reliably, use {"answer": null, "abstain": true}."""

TOOLS_NOTE = "\n\nYou have tools over the PDB, the Chemical Component Dictionary, RDKit and reference genomes. \
Use them for any identifier, number, residue list or sequence rather than recalling it."
MAX_TURNS = 12


def _text(content) -> str:
    return "\n".join(b.text for b in content if b.type == "text")


async def ask(client: anthropic.AsyncAnthropic, args, q: dict, mcp: Client | None, tools: list | None) -> dict:
    system = SYSTEM + (TOOLS_NOTE if tools else "")
    messages = [{"role": "user", "content": q["question"]}]
    log, usage, t0 = [], Counter(), time.monotonic()
    stop = None
    for _ in range(MAX_TURNS):
        kw = {"tools": tools} if tools else {}
        resp = await client.messages.create(model=args.model, max_tokens=16000, system=system, messages=messages,
                                            output_config={"effort": args.effort}, **kw)
        usage["input_tokens"] += resp.usage.input_tokens
        usage["output_tokens"] += resp.usage.output_tokens
        stop = resp.stop_reason
        log.append({"role": "assistant", "stop_reason": stop,
                    "content": [b.model_dump(mode="json") for b in resp.content]})
        messages.append({"role": "assistant", "content": resp.content})
        if stop != "tool_use":
            break
        results = []
        for b in resp.content:
            if b.type != "tool_use":
                continue
            r = await mcp.call_tool(b.name, b.input)
            text = "\n".join(c.text for c in r.content if getattr(c, "type", "") == "text")
            results.append({"type": "tool_result", "tool_use_id": b.id, "content": text,
                            **({"is_error": True} if r.is_error else {})})
            log.append({"role": "tool", "name": b.name, "input": b.input, "output": text})
        messages.append({"role": "user", "content": results})
    final = _text(resp.content)
    parsed = None if stop == "refusal" else extract(final)
    g = {"outcome": "refused", "score": 0.0} if stop == "refusal" else grade(q, parsed)
    return {"id": q["id"], "category": q["category"], "arm": "tools" if tools else "no_tools",
            "model": args.model, "effort": args.effort, "answer": parsed, "gold": q["gold"], **g,
            "tool_calls": sum(1 for x in log if x["role"] == "tool"), "stop_reason": stop,
            "seconds": round(time.monotonic() - t0, 1), **usage, "_log": log}


def summarize(rows: list[dict], args, out: Path) -> str:
    by = defaultdict(list)
    for r in rows:
        by[(r["arm"], r["category"])].append(r)
        by[(r["arm"], "ALL")].append(r)
    cats = ["entry", "obsolete", "binding_site", "chemistry", "oligo", "ALL"]
    lines = [f"# molecular-data-mcp eval: {args.model}, effort {args.effort}", "",
             f"Run {out.name}. {len(rows) // max(1, len(set(r['arm'] for r in rows)))} questions per arm. "
             "Correct = exact match within the stated tolerance; binding sites must match the residue set "
             "exactly (mean F1 shown too). Abstained = the model said it could not establish the answer.", "",
             "| Category | Arm | Correct | Wrong | Abstained | Mean score |", "|---|---|---|---|---|---|"]
    for c in cats:
        for arm in ("no_tools", "tools"):
            rs = by.get((arm, c))
            if not rs:
                continue
            n = len(rs)
            k = Counter(r["outcome"] for r in rs)
            wrong = k["incorrect"] + k["unparseable"]
            lines.append(f"| {c} | {arm} | {k['correct']}/{n} | {wrong}/{n} | {k['abstained'] + k['refused']}/{n} "
                         f"| {sum(r['score'] for r in rs) / n:.2f} |")
    tok = defaultdict(Counter)
    for r in rows:
        tok[r["arm"]].update({"in": r["input_tokens"], "out": r["output_tokens"], "calls": r["tool_calls"]})
    lines += ["", "| Arm | Input tokens | Output tokens | Tool calls |", "|---|---|---|---|"]
    lines += [f"| {a} | {t['in']:,} | {t['out']:,} | {t['calls']} |" for a, t in tok.items()]
    return "\n".join(lines) + "\n"


async def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="claude-opus-5-5")
    ap.add_argument("--effort", default="medium", choices=["low", "medium", "high", "xhigh", "max"])
    ap.add_argument("--arms", default="no_tools,tools")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--only", help="comma-separated question ids")
    ap.add_argument("--concurrency", type=int, default=4)
    args = ap.parse_args()

    qs = [json.loads(line) for line in (HERE / "questions.jsonl").read_text().splitlines() if line.strip()]
    if args.only:
        keep = set(args.only.split(","))
        qs = [q for q in qs if q["id"] in keep]
    qs = qs[: args.limit] if args.limit else qs
    out = HERE / "results" / datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    (out / "transcripts").mkdir(parents=True)

    client = anthropic.AsyncAnthropic()
    server = StdioServerParameters(command=sys.executable, args=["-m", "molecular_data_mcp.server"],
                                   env={"MOLECULAR_DATA_SOURCE": "fixtures"})
    rows = []
    async with Client(server) as mcp:
        listed = (await mcp.list_tools()).tools
        tools = [{"name": t.name, "description": t.description, "input_schema": t.input_schema} for t in listed]
        sem = asyncio.Semaphore(args.concurrency)

        async def one(q, arm):
            async with sem:
                try:
                    r = await ask(client, args, q, mcp, tools if arm == "tools" else None)
                except anthropic.APIError as e:
                    r = {"id": q["id"], "category": q["category"], "arm": arm, "outcome": "api_error",
                         "score": 0.0, "error": str(e), "input_tokens": 0, "output_tokens": 0, "tool_calls": 0,
                         "_log": []}
                note = f"  {r['error']}" if r.get("error") else ""
                print(f"{arm:8} {q['id']:28} {r['outcome']}{note}", file=sys.stderr)
                return r

        rows = await asyncio.gather(*[one(q, a) for q in qs for a in args.arms.split(",")])

    with (out / "results.jsonl").open("w") as f:
        for r in rows:
            log = r.pop("_log")
            (out / "transcripts" / f"{r['arm']}-{r['id']}.json").write_text(json.dumps(log, indent=1))
            f.write(json.dumps(r) + "\n")
    summary = summarize(rows, args, out)
    (out / "summary.md").write_text(summary)
    print(summary)


if __name__ == "__main__":
    asyncio.run(main())
