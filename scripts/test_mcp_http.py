#!/usr/bin/env python3
"""End-to-end MCP Streamable HTTP + Cache + Telemetry + Budget + Blind + Security verification."""
from __future__ import annotations

import asyncio
import json
import os
import sys
import uuid

import httpx
from mcp import ClientSession
from mcp.client.streamable_http import streamable_http_client


BASE = sys.argv[1] if len(sys.argv) > 1 else "http://127.0.0.1:8765"


def _auth_headers(extra: dict[str, str] | None = None) -> dict[str, str]:
    hdrs: dict[str, str] = {}
    api_key = os.environ.get("OPENMGDB_API_KEY") or os.environ.get("OPEN_MGDB_API_KEY")
    admin_tok = os.environ.get("OPENMGDB_ADMIN_TOKEN") or os.environ.get("OPEN_MGDB_ADMIN_TOKEN")
    if api_key:
        hdrs["Authorization"] = f"Bearer {api_key}"
    if admin_tok:
        hdrs["X-Admin-Token"] = admin_tok
    if extra:
        hdrs.update(extra)
    return hdrs


async def run_mcp_session(headers: dict[str, str], coro):
    async with httpx.AsyncClient(headers=_auth_headers(headers), timeout=180.0) as http_client:
        async with streamable_http_client(f"{BASE}/mcp", http_client=http_client) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                return await coro(session)


def parse_tool_result(res) -> dict:
    # FastMCP / MCPServer v2 returns structured_content (or legacy structuredContent) or JSON text content
    sc = getattr(res, "structured_content", None) or getattr(res, "structuredContent", None)
    if sc:
        return sc
    for c in res.content:
        if getattr(c, "text", None):
            return json.loads(c.text)
    raise RuntimeError(f"Unparseable tool result: {res}")


async def main():
    async with httpx.AsyncClient(timeout=30.0) as client:
        r = await client.get(f"{BASE}/health")
        r.raise_for_status()
        health = r.json()
        print("[1] /health OK:", health["db_version"], "proteins=", health["stats"]["n_proteins"], "clusters=", health["stats"]["n_clusters"])

    run1 = f"verify-main-{uuid.uuid4().hex[:8]}"

    async def test_main_flow(session: ClientSession):
        tools = await session.list_tools()
        names = sorted(t.name for t in tools.tools)
        print("[2] MCP tools:", names)
        assert len(names) == 23, f"Expected 23 tools, got {len(names)}: {names}"

        # Explore dark-matter clusters under purifying selection
        dm = parse_tool_result(await session.call_tool("explore_clusters", {
            "unannotated_only": True, "min_size": 5, "max_dn_ds": 0.4, "limit": 5
        }))
        assert dm["returned"] > 0, "Expected dark-matter clusters"
        c0 = dm["clusters"][0]
        pid = c0["rep_protein_id"]
        cid = c0["cluster_id"]
        print(f"[3] explore_clusters OK: {dm['total_matching_clusters']} dark-matter purifying clusters; picked {cid} ({pid}, size={c0['size']}, dN/dS={c0['dn_ds']})")

        # Family details
        fam = parse_tool_result(await session.call_tool("get_protein_family", {
            "cluster_or_protein_id": cid, "max_members": 5
        }))
        assert fam["found"] and fam["cluster_id"] == cid
        print(f"[4] get_protein_family OK: size={fam['size']}, domains={fam['domains']}, served={fam['_telemetry']['served_ms']}ms")

        # Neighborhood + DNA
        nb = parse_tool_result(await session.call_tool("get_genomic_neighborhood", {
            "protein_id": pid, "window_genes": 4, "include_dna": True, "dna_flank_bp": 100
        }))
        assert nb["found"] and nb["neighbor_count"] >= 1 and nb["dna_window"]["length_bp"] > 0
        contig_id = nb["contig"]["contig_id"]
        print(f"[5] get_genomic_neighborhood OK: {nb['neighbor_count']} genes, {nb['dna_window']['length_bp']}bp DNA, contig={contig_id}")

        # Contig DNA window
        dna = parse_tool_result(await session.call_tool("get_contig_dna", {
            "contig_id": contig_id, "start": 1, "end": 5000
        }))
        assert dna["found"] and len(dna["dna_sequence"]) > 0
        print(f"[6] get_contig_dna OK: {dna['window_length_bp']}bp, GC={dna['window_gc']}, genes={len(dna['genes_in_window'])}")

        # Protein details + CDS
        det = parse_tool_result(await session.call_tool("get_protein_details", {
            "protein_id": pid, "include_cds": True
        }))
        assert det["found"] and len(det["aa_seq"]) >= 15
        print(f"[7] get_protein_details OK: len={det['length_aa']}aa, has_cds={det['has_cds']}")

        # MMseqs2 search: verify deterministic repeat hits cache with fair compute billing
        s1 = parse_tool_result(await session.call_tool("search_sequence", {
            "query": pid, "max_hits": 10
        }))
        assert s1["hit_count"] >= 1
        s2 = parse_tool_result(await session.call_tool("search_sequence", {
            "query": pid, "max_hits": 10
        }))
        assert s2["hit_count"] == s1["hit_count"] and s2["_telemetry"]["cache_hit"] is True
        assert s2["_telemetry"]["billed_compute_ms"] > 0  # Fair compute billing on cache hit!
        print(f"[8] search_sequence OK + CACHE VERIFIED: hits={s1['hit_count']}, first_hit={s1['_telemetry']['cache_hit']} ({s1['_telemetry']['served_ms']}ms) -> second_hit={s2['_telemetry']['cache_hit']} ({s2['_telemetry']['served_ms']}ms, fair billed={s2['_telemetry']['billed_compute_ms']}ms)")

        # Foldseek + ProstT5 3D search (use a modest-length protein so ProstT5 is fast)
        st1 = parse_tool_result(await session.call_tool("search_structure", {
            "query": pid, "target_db": "all", "max_hits": 5
        }))
        assert "searched_dbs" in st1 and len(st1["searched_dbs"]) == 4
        st2 = parse_tool_result(await session.call_tool("search_structure", {
            "query": pid, "target_db": "all", "max_hits": 5
        }))
        assert st2["_telemetry"]["cache_hit"] is True
        print(f"[9] search_structure (Foldseek+ProstT5) OK + CACHE VERIFIED: hits={st1['hit_count']} across {st1['searched_dbs']}, miss={st1['_telemetry']['served_ms']}ms -> hit={st2['_telemetry']['served_ms']}ms")

        # Input injection test
        bad = parse_tool_result(await session.call_tool("get_protein_details", {
            "protein_id": "MGP00000001; rm -rf /"
        }))
        assert bad.get("ok") is False
        print(f"[10] Injection rejection OK: {bad['error']}")
        return pid

    sample_pid = await run_mcp_session(
        {"X-Eval-Run-Id": run1, "X-Eval-Model": "smoke-model", "X-Eval-Name": "integration-test"},
        test_main_flow,
    )

    # Hard budget enforcement + blind mode test
    run2 = f"verify-budget-blind-{uuid.uuid4().hex[:8]}"

    async def test_budget_and_blind(session: ClientSession):
        r1 = parse_tool_result(await session.call_tool("get_protein_details", {"protein_id": sample_pid}))
        assert "organism_name" not in r1 and "product" not in r1 and r1["contig_id"].startswith("CONTIG_")
        assert r1["_telemetry"]["blind_mode"] is True and r1["_telemetry"]["calls_remaining"] == 1

        r2 = parse_tool_result(await session.call_tool("get_protein_family", {"cluster_or_protein_id": sample_pid}))
        assert "top_genera" not in r2 and r2["_telemetry"]["calls_remaining"] == 0

        # 3rd call MUST fail with BUDGET_EXHAUSTED_CALLS
        r3 = parse_tool_result(await session.call_tool("get_genomic_neighborhood", {"protein_id": sample_pid}))
        assert r3.get("ok") is False and r3.get("error_code") == "BUDGET_EXHAUSTED_CALLS"

        # get_run_budget itself does not require budget
        bud = parse_tool_result(await session.call_tool("get_run_budget", {}))
        assert bud["calls_used"] == 2 and bud["calls_remaining"] == 0
        print(f"[11] Blind mode + hard budget enforcement PASSED! ({r3['error']})")

    await run_mcp_session(
        {
            "X-Eval-Run-Id": run2,
            "X-Eval-Model": "budget-test-model",
            "X-Eval-Budget-Calls": "2",
            "X-Eval-Blind": "1",
        },
        test_budget_and_blind,
    )

    # Verify REST telemetry & JSONL export
    async with httpx.AsyncClient(headers=_auth_headers(), timeout=30.0) as client:
        s = (await client.get(f"{BASE}/runs/{run1}")).json()
        print(f"[12] /runs/{run1} telemetry OK: billed_calls={s['budget']['calls_used']}, cache_hits={s['totals']['cache_hits']}, billed_compute_ms={s['budget']['compute_ms_used']}")
        jl = (await client.get(f"{BASE}/runs/{run1}/export.jsonl")).text.strip().splitlines()
        assert len(jl) >= 9
        print(f"[13] /runs/{run1}/export.jsonl OK: {len(jl)} trace rows")

    print("\nALL END-TO-END TESTS PASSED!")


if __name__ == "__main__":
    asyncio.run(main())
