"""Run the eval against a local or self-hosted model through an OpenAI-compatible Chat Completions endpoint.

Works with any server that speaks `POST /v1/chat/completions` with `tools`: Ollama, LM Studio, vLLM,
llama.cpp's llama-server, LocalAI, and hosted gateways such as OpenRouter. Uses httpx, which the server
already depends on, so no extra package is needed.

The tool loop mirrors the Claude one in run_eval.py: same system prompt, same MCP tools over stdio, same
grading. Only the wire format differs.
"""
from __future__ import annotations

import json
import os
import time
from collections import Counter

import httpx

DEFAULT_BASE_URL = "http://localhost:11434/v1"  # Ollama


class OpenAICompatClient:
    """Minimal async client for /chat/completions. The key is optional: local servers ignore it."""

    def __init__(self, base_url: str | None = None, api_key: str | None = None, timeout: float = 600.0):
        self.base_url = (base_url or os.environ.get("LOCAL_LLM_BASE_URL") or DEFAULT_BASE_URL).rstrip("/")
        key = api_key or os.environ.get("LOCAL_LLM_API_KEY") or os.environ.get("OPENAI_API_KEY")
        headers = {"Authorization": f"Bearer {key}"} if key else {}
        self._http = httpx.AsyncClient(base_url=self.base_url, headers=headers, timeout=timeout)

    async def chat(self, **payload) -> dict:
        r = await self._http.post("/chat/completions", json=payload)
        if r.status_code >= 400:
            raise LocalLLMError(f"{r.status_code} from {self.base_url}/chat/completions: {r.text[:500]}")
        return r.json()

    async def aclose(self) -> None:
        await self._http.aclose()


class LocalLLMError(Exception):
    pass


def to_openai_tools(tools: list[dict]) -> list[dict]:
    """MCP tool listings (name, description, input_schema) to Chat Completions function tools."""
    return [{"type": "function",
             "function": {"name": t["name"], "description": t.get("description") or "",
                          "parameters": t.get("input_schema") or {"type": "object", "properties": {}}}}
            for t in tools]


def _arguments(raw) -> tuple[dict | None, str | None]:
    """Tool-call arguments arrive as a JSON string (spec) or, from some servers, as an object."""
    if isinstance(raw, dict):
        return raw, None
    try:
        parsed = json.loads(raw or "{}")
    except json.JSONDecodeError as e:
        return None, f"arguments were not valid JSON ({e.msg}); resend the call with a JSON object"
    if not isinstance(parsed, dict):
        return None, "arguments must be a JSON object"
    return parsed, None


async def run_loop(client: OpenAICompatClient, model: str, system: str, question: str, mcp, tools: list | None,
                   max_turns: int, max_tokens: int = 16000) -> tuple[str, str | None, Counter, list]:
    """Returns (final text, stop reason, token usage, transcript). Stop reasons use the Claude names
    (end_turn, tool_use, max_tokens, refusal) so grading and summaries treat both providers alike."""
    messages: list[dict] = [{"role": "system", "content": system}, {"role": "user", "content": question}]
    oa_tools = to_openai_tools(tools) if tools else None
    log, usage, stop, final = [], Counter(), None, ""
    for _ in range(max_turns):
        payload = {"model": model, "messages": messages, "max_tokens": max_tokens}
        if oa_tools:
            payload["tools"] = oa_tools
        resp = await client.chat(**payload)
        u = resp.get("usage") or {}
        usage["input_tokens"] += u.get("prompt_tokens") or 0
        usage["output_tokens"] += u.get("completion_tokens") or 0
        choice = (resp.get("choices") or [{}])[0]
        msg = choice.get("message") or {}
        calls = msg.get("tool_calls") or []
        finish = choice.get("finish_reason")
        stop = ("tool_use" if calls else "refusal" if finish == "content_filter"
                else "max_tokens" if finish == "length" else "end_turn")
        final = msg.get("content") or ""
        log.append({"role": "assistant", "stop_reason": stop, "finish_reason": finish,
                    "content": final, "tool_calls": calls})
        messages.append({"role": "assistant", "content": final or None, **({"tool_calls": calls} if calls else {})})
        if not calls:
            break
        for i, c in enumerate(calls):
            fn = c.get("function") or {}
            name, call_id = fn.get("name", ""), c.get("id") or f"call_{len(log)}_{i}"
            args, err = _arguments(fn.get("arguments"))
            if err:
                text = json.dumps({"error": err})
            else:
                t0 = time.monotonic()
                r = await mcp.call_tool(name, args)
                text = "\n".join(x.text for x in r.content if getattr(x, "type", "") == "text")
                if r.is_error:
                    text = json.dumps({"error": text})
                log.append({"role": "tool", "name": name, "input": args, "output": text,
                            "seconds": round(time.monotonic() - t0, 2)})
            if err:
                log.append({"role": "tool", "name": name, "input": fn.get("arguments"), "output": text})
            messages.append({"role": "tool", "tool_call_id": call_id, "content": text})
    return final, stop, usage, log
