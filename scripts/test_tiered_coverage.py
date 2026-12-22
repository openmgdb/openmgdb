#!/usr/bin/env python3
"""Verify 3-tier coverage: Tier 0 local cached, Tier 1 permissive live cached, Tier 2 BY-SA/JGI strictly UNCACHED."""
from __future__ import annotations

import asyncio
import json
import os
import sys
import uuid

import httpx
from mcp import ClientSession
from mcp.client.streamable_http import streamable_http_client

DEFAULT_BASE = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("-") else "http://127.0.0.1:8765"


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


async def _prepare_run(
    base: str,
    strict: bool,
    *,
    run_id: str,
    model: str = "tier-test",
    eval_mode: str = "full-coverage",
    blind_mode: bool = False,
) -> dict[str, str]:
    hdrs = {
        "X-Eval-Run-Id": run_id,
        "X-Eval-Model": model,
        "X-Eval-Mode": eval_mode,
        "X-Eval-Blind": "1" if blind_mode else "0",
    }
    if strict:
        async with httpx.AsyncClient(headers=_auth_headers({"Content-Type": "application/json"}), timeout=30.0) as c:
            r = await c.post(
                f"{base}/runs",
                json={
                    "run_id": run_id,
                    "model": model,
                    "eval_name": "tiered-coverage",
                    "eval_mode": eval_mode,
                    "blind_mode": blind_mode,
                    "locked": True,
                    "issue_token": True,
                    "ttl_seconds": 600,
                },
            )
            r.raise_for_status()
            hdrs["X-Eval-Run-Token"] = r.json()["run_token"]
    return hdrs


async def _close_runs(base: str, strict: bool, run_ids: list[str]) -> None:
    if not strict or not run_ids:
        return
    async with httpx.AsyncClient(headers=_auth_headers(), timeout=30.0) as c:
        for rid in run_ids:
            r = await c.post(f"{base}/runs/{rid}/close")
            r.raise_for_status()


async def run_session(base: str, headers: dict[str, str], coro):
    async with httpx.AsyncClient(headers=_auth_headers(headers), timeout=120.0) as http_client:
        async with streamable_http_client(f"{base}/mcp", http_client=http_client) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                return await coro(session)


def parse_res(res) -> dict:
    sc = getattr(res, "structured_content", None) or getattr(res, "structuredContent", None)
    if sc:
        return sc
    for c in res.content:
        if getattr(c, "text", None):
            return json.loads(c.text)
    raise RuntimeError(f"Bad result: {res}")


async def main(base_url: str | None = None):
    base = (base_url or DEFAULT_BASE).rstrip("/")
    async with httpx.AsyncClient(timeout=20.0) as c:
        hr = await c.get(f"{base}/health")
        hr.raise_for_status()
        strict = bool(hr.json().get("strict_eval_only"))

    run_full = f"tier-full-{uuid.uuid4().hex[:8]}"
    run_local = f"local-{uuid.uuid4().hex[:6]}"
    run_perm = f"perm-{uuid.uuid4().hex[:6]}"
    run_blind = f"blind-{uuid.uuid4().hex[:6]}"
    created_runs: list[str] = []

    try:
        hdr_full = await _prepare_run(base, strict, run_id=run_full, eval_mode="full-coverage")
        if strict:
            created_runs.append(run_full)

        async def test_full(s: ClientSession):
            tools = sorted(t.name for t in (await s.list_tools()).tools)
            print(f"[1] Registered {len(tools)} MCP tools: {tools}")
            assert len(tools) == 23, f"Expected 23 tools, got {len(tools)}"

            # --- Tier 1 Permissive Live (MUST cache!) ---
            u1 = parse_res(await s.call_tool("lookup_uniprot", {"query": "P0A799"}))
            assert u1["accession"] == "P0A799" and u1["_provenance"]["cached_locally"] is True
            u2 = parse_res(await s.call_tool("lookup_uniprot", {"query": "P0A799"}))
            assert u2["_telemetry"]["cache_hit"] is True
            print(f"[2] Tier-1 UniProt OK + CACHED: {u1['uniprot_id']} (miss={u1['_telemetry']['served_ms']}ms -> hit={u2['_telemetry']['served_ms']}ms)")

            ip = parse_res(await s.call_tool("lookup_interpro", {"accession": "PF00078"}))
            assert ip["accession"] == "PF00078"
            print(f"[3] Tier-1 InterPro OK: {ip['accession']} ({ip.get('name')})")

            ena = parse_res(await s.call_tool("search_ena_sra", {"query": "ERR6338398", "result_type": "read_run", "limit": 2}))
            assert ena["returned"] >= 1
            print(f"[4] Tier-1 ENA/SRA OK: {ena['records'][0].get('run_accession')} ({ena['records'][0].get('scientific_name')})")

            ncbi = parse_res(await s.call_tool("lookup_ncbi", {"db": "bioproject", "query": "PRJNA13", "limit": 2}))
            assert ncbi["returned"] >= 1
            print(f"[5] Tier-1 NCBI Entrez OK: returned={ncbi['returned']}")

            mgn = parse_res(await s.call_tool("search_mgnify", {"endpoint": "studies", "search": "marine", "limit": 2}))
            assert mgn["returned"] >= 1
            print(f"[6] Tier-1 MGnify OK: returned={mgn['returned']} (total={mgn['total_count']})")

            pr = parse_res(await s.call_tool("search_pride", {"keyword": "soil", "limit": 2}))
            assert pr["returned"] >= 1
            print(f"[7] Tier-1 PRIDE OK: {pr['projects'][0]['accession']}")

            lit = parse_res(await s.call_tool("search_literature", {"query": "TITLE:CRISPR", "limit": 2}))
            assert lit["returned"] >= 1
            print(f"[8] Tier-1 EuropePMC OK: hit_count={lit['hit_count']}, top='{lit['papers'][0]['title'][:60]}'")

            # --- Tier 2 ShareAlike / JGI (MUST NEVER CACHE!) ---
            g1 = parse_res(await s.call_tool("proxy_gtdb", {"query": "Solirubrobacter", "limit": 2}))
            g2 = parse_res(await s.call_tool("proxy_gtdb", {"query": "Solirubrobacter", "limit": 2}))
            assert g1["returned"] >= 1 and g1["_provenance"]["cached_locally"] is False
            assert g1["_telemetry"]["cache_hit"] is False and g2["_telemetry"]["cache_hit"] is False
            print(f"[9] Tier-2 GTDB R232 pass-through OK + VERIFIED UNCACHED (call1_hit={g1['_telemetry']['cache_hit']}, call2_hit={g2['_telemetry']['cache_hit']})")

            sp = parse_res(await s.call_tool("proxy_spire", {"limit": 2}))
            assert sp["returned"] >= 1 and sp["_provenance"]["cached_locally"] is False and sp["_telemetry"]["cache_hit"] is False
            print(f"[10] Tier-2 SPIRE pass-through OK + UNCACHED: returned={sp['returned']}")

            jgi = parse_res(await s.call_tool("proxy_jgi_portal", {"query": "Solirubrobacter", "limit": 2}))
            assert jgi["returned"] >= 1 and jgi["_provenance"]["cached_locally"] is False and jgi["_telemetry"]["cache_hit"] is False
            print(f"[11] Tier-2 JGI Portal pass-through OK + UNCACHED: total_hits={jgi['total_hits']}, top='{jgi['organisms'][0]['name'][:50]}'")

            # Remote Foldseek (ESM Atlas mgnify_esm30) with short conserved domain
            fs = parse_res(await s.call_tool("proxy_foldseek_remote", {
                "query": "1CRN",
                "databases": ["mgnify_esm30"],
                "max_hits": 5,
            }))
            assert fs["hit_count"] >= 1 and fs["_provenance"]["cached_locally"] is False and fs["_telemetry"]["cache_hit"] is False
            print(f"[12] Tier-2 Remote Foldseek (ESM Atlas) pass-through OK + UNCACHED: hits={fs['hit_count']}, top={fs['hits'][0]['target']}")

        await run_session(base, hdr_full, test_full)

        # Verify SQLite cache has ZERO proxy_* entries!
        async with httpx.AsyncClient(headers=_auth_headers(), timeout=20.0) as c:
            r_cs = await c.get(f"{base}/cache/stats")
            r_cs.raise_for_status()
            cs = r_cs.json()
            cached_tools = {x["tool_name"] for x in cs["cache_by_tool"]}
            leaked = [t for t in cached_tools if t.startswith("proxy_")]
            assert not leaked, f"CRITICAL: Tier-2 tools leaked into SQLite cache: {leaked}"
            print(f"[13] SQLite cache purity audit PASSED: zero Tier-2 entries in cache! Cached tools={sorted(cached_tools)}")

        # Verify X-Eval-Mode: local-only blocks Tier 1 & Tier 2
        hdr_local = await _prepare_run(base, strict, run_id=run_local, eval_mode="local-only")
        if strict:
            created_runs.append(run_local)

        async def test_local_only(s: ClientSession):
            r0 = parse_res(await s.call_tool("explore_clusters", {"limit": 1}))
            assert r0["returned"] == 1
            r1 = parse_res(await s.call_tool("lookup_uniprot", {"query": "P0A799"}))
            r2 = parse_res(await s.call_tool("proxy_gtdb", {"query": "Solirubrobacter"}))
            assert r1["error_code"] == "MODE_RESTRICTED" and r2["error_code"] == "MODE_RESTRICTED"
            print("[14] X-Eval-Mode: local-only enforcement PASSED!")

        await run_session(base, hdr_local, test_local_only)

        # Verify X-Eval-Mode: permissive-only allows Tier 1, blocks Tier 2
        hdr_perm = await _prepare_run(base, strict, run_id=run_perm, eval_mode="permissive-only")
        if strict:
            created_runs.append(run_perm)

        async def test_permissive_only(s: ClientSession):
            r1 = parse_res(await s.call_tool("lookup_uniprot", {"query": "P0A799"}))
            r2 = parse_res(await s.call_tool("proxy_gtdb", {"query": "Solirubrobacter"}))
            assert r1["accession"] == "P0A799" and r2["error_code"] == "LICENSE_TIER_RESTRICTED"
            print("[15] X-Eval-Mode: permissive-only enforcement PASSED!")

        await run_session(base, hdr_perm, test_permissive_only)

        # Verify X-Eval-Blind: 1 blocks literature & organism-leaking APIs
        hdr_blind = await _prepare_run(base, strict, run_id=run_blind, eval_mode="full-coverage", blind_mode=True)
        if strict:
            created_runs.append(run_blind)

        async def test_blind(s: ClientSession):
            r_lit = parse_res(await s.call_tool("search_literature", {"query": "CRISPR"}))
            r_uni = parse_res(await s.call_tool("lookup_uniprot", {"query": "P0A799"}))
            r_ipr = parse_res(await s.call_tool("lookup_interpro", {"accession": "PF00078"}))
            assert r_lit["error_code"] == "BLIND_MODE_RESTRICTED"
            assert r_uni["error_code"] == "BLIND_MODE_RESTRICTED"
            assert r_ipr["accession"] == "PF00078"
            print("[16] X-Eval-Blind: 1 leakage-guard enforcement PASSED!")

        await run_session(base, hdr_blind, test_blind)
    finally:
        await _close_runs(base, strict, created_runs)

    print("\nALL 16 LICENSE-TIERED COVERAGE TESTS PASSED!")


if __name__ == "__main__":
    asyncio.run(main())
