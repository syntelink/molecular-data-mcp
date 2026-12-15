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
