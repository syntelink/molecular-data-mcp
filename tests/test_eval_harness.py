"""Drive run_eval.ask() with a scripted model against the real MCP server over stdio."""
import asyncio
import json
import sys
from pathlib import Path
from types import SimpleNamespace as NS

from mcp import Client
from mcp.client.stdio import StdioServerParameters

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "evals"))
import run_eval  # noqa: E402


class Block(NS):
    def model_dump(self, mode=None):
        return dict(self.__dict__)


class FakeMessages:
    def __init__(self, script):
        self.script = list(script)
        self.calls = []

    async def create(self, **kw):
        self.calls.append(kw)
        stop, content = self.script.pop(0)
        return NS(stop_reason=stop, content=content, usage=NS(input_tokens=10, output_tokens=5))


def test_tool_loop_end_to_end():
    script = [("tool_use", [Block(type="tool_use", id="t1", name="pdb_entry", input={"pdb_id": "6WRD"})]),
              ("end_turn", [Block(type="text", text='Obsolete.\n```json\n{"answer": "7KHI", "abstain": false}\n```')])]
    client = NS(messages=FakeMessages(script))
    q = {"id": "obsolete-6WRD", "category": "obsolete", "question": "?", "answer_type": "string", "gold": "7KHI"}
    args = NS(model="m", effort="medium")

    async def go():
        server = StdioServerParameters(command=sys.executable, args=["-m", "molecular_data_mcp.server"])
        async with Client(server) as mcp:
            tools = [{"name": t.name, "description": t.description, "input_schema": t.input_schema}
                     for t in (await mcp.list_tools()).tools]
            names = {t["name"] for t in tools}
            assert {"pdb_entry", "ligand_lookup", "check_inclusivity", "validate_criteria"} <= names
            return await run_eval.ask(client, args, q, mcp, tools)

    r = asyncio.run(go())
    assert r["outcome"] == "correct" and r["tool_calls"] == 1
    tool_out = json.loads(next(x for x in r["_log"] if x["role"] == "tool")["output"])
    assert tool_out["status"] == "OBSOLETE"
    assert client.messages.calls[1]["messages"][2]["content"][0]["tool_use_id"] == "t1"


def test_no_tools_arm_sends_no_tools():
    script = [("end_turn", [Block(type="text", text='```json\n{"answer": null, "abstain": true}\n```')])]
    client = NS(messages=FakeMessages(script))
    q = {"id": "x", "category": "entry", "question": "?", "answer_type": "number", "gold": 1.0}
    r = asyncio.run(run_eval.ask(client, NS(model="m", effort="medium"), q, None, None))
    assert r["outcome"] == "abstained" and "tools" not in client.messages.calls[0]


class FakeLocal:
    """Stands in for local_llm.OpenAICompatClient: replays Chat Completions responses."""

    def __init__(self, script):
        self.script = list(script)
        self.calls = []

    async def chat(self, **kw):
        self.calls.append(json.loads(json.dumps(kw)))
        msg, finish = self.script.pop(0)
        return {"choices": [{"message": msg, "finish_reason": finish}],
                "usage": {"prompt_tokens": 10, "completion_tokens": 5}}


def _run_local(script, tools_arm=True):
    client = FakeLocal(script)
    q = {"id": "obsolete-6WRD", "category": "obsolete", "question": "?", "answer_type": "string", "gold": "7KHI"}
    args = NS(provider="openai", model="qwen3:32b", effort="medium")

    async def go():
        server = StdioServerParameters(command=sys.executable, args=["-m", "molecular_data_mcp.server"])
        async with Client(server) as mcp:
            tools = [{"name": t.name, "description": t.description, "input_schema": t.input_schema}
                     for t in (await mcp.list_tools()).tools]
            return await run_eval.ask(client, args, q, mcp, tools if tools_arm else None)

    return asyncio.run(go()), client


def test_local_llm_tool_loop_end_to_end():
    answer = 'Obsolete.\n```json\n{"answer": "7KHI", "abstain": false}\n```'
    script = [({"role": "assistant", "content": None, "tool_calls": [
                  {"id": "c1", "type": "function",
                   "function": {"name": "pdb_entry", "arguments": '{"pdb_id": "6WRD"}'}}]}, "tool_calls"),
              ({"role": "assistant", "content": answer}, "stop")]
    r, client = _run_local(script)
    assert r["outcome"] == "correct" and r["tool_calls"] == 1 and r["provider"] == "openai"
    assert r["effort"] is None and r["input_tokens"] == 20
    first = client.calls[0]
    assert first["messages"][0]["role"] == "system" and first["model"] == "qwen3:32b"
    assert any(t["function"]["name"] == "pdb_entry" and t["function"]["parameters"]["type"] == "object"
               for t in first["tools"])
    tool_msg = client.calls[1]["messages"][-1]
    assert tool_msg["role"] == "tool" and tool_msg["tool_call_id"] == "c1"
    assert json.loads(tool_msg["content"])["status"] == "OBSOLETE"


def test_local_llm_bad_tool_arguments_are_returned_not_raised():
    answer = '```json\n{"answer": null, "abstain": true}\n```'
    script = [({"role": "assistant", "content": "", "tool_calls": [
                  {"id": "c1", "type": "function", "function": {"name": "pdb_entry", "arguments": "{pdb_id: 6WRD"}}]},
               "tool_calls"),
              ({"role": "assistant", "content": answer}, "stop")]
    r, client = _run_local(script)
    assert r["outcome"] == "abstained"
    assert "not valid JSON" in client.calls[1]["messages"][-1]["content"]


def test_local_llm_no_tools_arm_and_content_filter():
    r, client = _run_local([({"role": "assistant", "content": "no"}, "content_filter")], tools_arm=False)
    assert r["outcome"] == "refused" and "tools" not in client.calls[0]
