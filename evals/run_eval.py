#!/usr/bin/env python3
"""Ask a model every question in questions.jsonl twice: with the molecular-data-mcp tools, and without any tools.

The tools arm talks to the real MCP server over stdio (the same process Claude Code
would launch), so the eval exercises the shipped interface, not a shortcut. Every
request, tool call and tool result is written to a transcript for audit.

    ant auth login            # or export ANTHROPIC_API_KEY=...
    uv run --extra eval python evals/run_eval.py                    # both arms, all 40 questions
    uv run --extra eval python evals/run_eval.py --limit 5 --arms tools

A local or self-hosted model instead of Claude, through any OpenAI-compatible endpoint (see local_llm.py):

    python evals/run_eval.py --provider openai --model qwen3:32b                       # Ollama default URL
    python evals/run_eval.py --provider openai --base-url http://localhost:1234/v1 --model <id>   # LM Studio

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

import httpx
from mcp import Client
from mcp.client.stdio import StdioServerParameters

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from grading import extract, grade  # noqa: E402
from local_llm import DEFAULT_BASE_URL, LocalLLMError, OpenAICompatClient, run_loop  # noqa: E402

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


async def ask(client, args, q: dict, mcp: Client | None, tools: list | None) -> dict:
    system = SYSTEM + (TOOLS_NOTE if tools else "")
    t0 = time.monotonic()
    if getattr(args, "provider", "anthropic") == "openai":
        final, stop, usage, log = await run_loop(client, args.model, system, q["question"], mcp, tools, MAX_TURNS)
        effort = None
    else:
        final, stop, usage, log = await _claude_loop(client, args, system, q, mcp, tools)
        effort = args.effort
    return _result(args, q, tools, final, stop, usage, log, effort, time.monotonic() - t0)


def _result(args, q, tools, final, stop, usage, log, effort, seconds) -> dict:
    parsed = None if stop == "refusal" else extract(final)
    g = {"outcome": "refused", "score": 0.0} if stop == "refusal" else grade(q, parsed)
    return {"id": q["id"], "category": q["category"], "arm": "tools" if tools else "no_tools",
            "provider": getattr(args, "provider", "anthropic"), "model": args.model, "effort": effort,
            "answer": parsed, "gold": q["gold"], **g,
            "tool_calls": sum(1 for x in log if x["role"] == "tool"), "stop_reason": stop,
            "seconds": round(seconds, 1), **usage, "_log": log}


async def _claude_loop(client, args, system: str, q: dict, mcp, tools):
    messages = [{"role": "user", "content": q["question"]}]
    log, usage = [], Counter()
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
    return _text(resp.content), stop, usage, log


def summarize(rows: list[dict], args, out: Path) -> str:
    by = defaultdict(list)
    for r in rows:
        by[(r["arm"], r["category"])].append(r)
        by[(r["arm"], "ALL")].append(r)
    cats = ["entry", "obsolete", "binding_site", "chemistry", "oligo", "ALL"]
    who = f"{args.model}, effort {args.effort}" if args.provider == "anthropic" else f"{args.model} via {args.base_url}"
    lines = [f"# molecular-data-mcp eval: {who}", "",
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
    ap.add_argument("--provider", default="anthropic", choices=["anthropic", "openai"],
                    help="anthropic = Claude API; openai = any OpenAI-compatible server (Ollama, LM Studio, vLLM...)")
    ap.add_argument("--model", help="default claude-opus-5-5 for anthropic; required for openai (e.g. qwen3:32b)")
    ap.add_argument("--base-url", help=f"OpenAI-compatible endpoint, default $LOCAL_LLM_BASE_URL or {DEFAULT_BASE_URL}")
    ap.add_argument("--api-key",
                    help="openai only: default $LOCAL_LLM_API_KEY or $OPENAI_API_KEY; local servers need none")
    ap.add_argument("--effort", default="medium", choices=["low", "medium", "high", "xhigh", "max"],
                    help="Claude only; ignored for --provider openai")
    ap.add_argument("--arms", default="no_tools,tools")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--only", help="comma-separated question ids")
    ap.add_argument("--concurrency", type=int, default=4)
    args = ap.parse_args()
    if args.provider == "anthropic":
        import anthropic

        args.model = args.model or "claude-opus-5-5"
        client, api_errors = anthropic.AsyncAnthropic(), (anthropic.APIError,)
    else:
        if not args.model:
            ap.error("--model is required with --provider openai (the name your server knows, e.g. qwen3:32b)")
        client = OpenAICompatClient(args.base_url, args.api_key)
        args.base_url = client.base_url
        api_errors = (LocalLLMError, httpx.HTTPError)

    qs = [json.loads(line) for line in (HERE / "questions.jsonl").read_text().splitlines() if line.strip()]
    if args.only:
        keep = set(args.only.split(","))
        qs = [q for q in qs if q["id"] in keep]
    qs = qs[: args.limit] if args.limit else qs
    out = HERE / "results" / datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    (out / "transcripts").mkdir(parents=True)

    server = StdioServerParameters(command=sys.executable, args=["-m", "molecular_data_mcp.server"],
                                   env={"MOLDATA_SOURCE": "fixtures"})
    rows = []
    async with Client(server) as mcp:
        listed = (await mcp.list_tools()).tools
        tools = [{"name": t.name, "description": t.description, "input_schema": t.input_schema} for t in listed]
        sem = asyncio.Semaphore(args.concurrency)

        async def one(q, arm):
            async with sem:
                try:
                    r = await ask(client, args, q, mcp, tools if arm == "tools" else None)
                except api_errors as e:
                    r = {"id": q["id"], "category": q["category"], "arm": arm, "outcome": "api_error",
                         "score": 0.0, "error": str(e), "input_tokens": 0, "output_tokens": 0, "tool_calls": 0,
                         "_log": []}
                print(f"{arm:8} {q['id']:28} {r['outcome']}", file=sys.stderr)
                return r

        rows = await asyncio.gather(*[one(q, a) for q in qs for a in args.arms.split(",")])
    if isinstance(client, OpenAICompatClient):
        await client.aclose()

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
