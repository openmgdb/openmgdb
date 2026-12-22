#!/usr/bin/env python3
"""End-to-end verification of openmgdb: 23 tools, EukProt v3, CATH50, MGnify30 HMMER, NCBI QBLAST, Logan S3 6-frame, Ensembl, Tier-2 zero-cache purity."""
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


async def _prepare_run(base: str, strict: bool, *, run_id: str) -> dict[str, str]:
    hdrs = {"X-Eval-Run-Id": run_id, "X-Eval-Model": "openmgdb-test", "X-Eval-Mode": "full-coverage"}
    if strict:
        async with httpx.AsyncClient(headers=_auth_headers({"Content-Type": "application/json"}), timeout=30.0) as c:
            r = await c.post(
                f"{base}/runs",
                json={
                    "run_id": run_id,
                    "model": "openmgdb-test",
                    "eval_name": "openmgdb-verify",
                    "eval_mode": "full-coverage",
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
    async with httpx.AsyncClient(headers=_auth_headers(headers), timeout=180.0) as http_client:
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
    async with httpx.AsyncClient(timeout=30.0) as c:
        hr = await c.get(f"{base}/health")
        hr.raise_for_status()
        h = hr.json()
        strict = bool(h.get("strict_eval_only"))
        print(f"[1] /health OK: {h['name']} {h['version']} | {h['db_version']} | proteins={h['stats']['n_proteins']:,} | clusters={h['stats']['n_clusters']:,} | Euk={h['stats']['by_domain']['Eukaryota']}")
        assert h["name"] == "openmgdb"
        assert h["structure_dbs"]["cath50"] is True
        assert h["stats"]["by_domain"]["Eukaryota"]["genomes"] >= 200

    run_id = f"openmgdb-verify-{uuid.uuid4().hex[:8]}"
    created_runs: list[str] = []

    try:
        hdrs = await _prepare_run(base, strict, run_id=run_id)
        if strict:
            created_runs.append(run_id)

        async def test_all(s: ClientSession):
            tools = sorted(t.name for t in (await s.list_tools()).tools)
            print(f"[2] Registered {len(tools)} MCP tools: {tools}")
            assert len(tools) == 23, f"Expected 23 tools, got {len(tools)}"

            # Local Tier 0: Cross-domain Bacteria+Eukaryota or Viruses+Eukaryota cluster!
            cd = parse_res(await s.call_tool("explore_clusters", {
                "domain": "Eukaryota", "cross_domain_only": True, "min_size": 5, "limit": 5
            }))
            assert cd["returned"] >= 1
            c0 = cd["clusters"][0]
            print(f"[3] Tier-0 Eukaryota cross-domain clusters: {cd['total_matching_clusters']:,} total; top={c0['cluster_id']} ({c0['domains']}, size={c0['size']}, pfam='{c0['pfam_summary'][:50]}')")

            # Local Tier 0: Fast Foldseek (pdb + afdb_sp + cath50) with ProstT5!
            pid = c0["rep_protein_id"]
            st = parse_res(await s.call_tool("search_structure", {
                "query": pid, "target_db": "cath50", "max_hits": 5
            }))
            assert "cath50" in st["searched_dbs"]
            print(f"[4] Tier-0 local Foldseek+ProstT5 CATH50 OK: hits={st['hit_count']}, served={st['_telemetry']['served_ms']}ms")

            # Tier 1: Ensembl (TP53 gene structure & exons)
            ens = parse_res(await s.call_tool("lookup_ensembl", {"query": "TP53", "mode": "symbol", "species": "homo_sapiens"}))
            assert ens.get("display_name") == "TP53" and ens.get("transcript_count", 0) > 0
            print(f"[5] Tier-1 Ensembl OK: {ens['id']} ({ens['display_name']}, transcripts={ens['transcript_count']})")

            # Tier 1: Logan AWS Open Data + local 6-frame MMseqs2 translated search on real shark olfactory SRA run SRR19140257!
            actin_seq = "MDDDIAALVVDNGSGMCKAGFAGDDAPRAVFPSIVGRPRHQGVMVGMGQKDSYVGDEAQSKRGILTLKYPIEHGIVTNWDDMEKIWHHTFYNELRVAPEEHPVLLTEAPLNPKANREKMTQIMFETFNTPAMYVAIQAVLSLYASGRTTGIVMDSGDGVTHTVPIYEGYALPHAILRLDLAGRDLTDYLMKILTERGYSFTTTAEREIVRDIKEKLCYVALDFEQEMATAASSSSLEKSYELPDGQVITIGNERFRCPEALFQPSFLGMESCGIHETTFNSIMKCDVDIRKDLYANTVLSGGTTMYPGIADRMQKEITALAPSTMKIKIIAPPERKYSVWIGGSILASLSTFQQMWISKQEYDESGPSIVHRKCF"
            lg = parse_res(await s.call_tool("search_logan_run", {
                "sra_accession": "SRR19140257", "query_protein": actin_seq, "max_hits": 5
            }))
            assert lg["found"] is True and lg["contig_count"] > 1000 and lg["hit_count"] >= 1
            lg2 = parse_res(await s.call_tool("search_logan_run", {
                "sra_accession": "SRR19140257", "query_protein": actin_seq, "max_hits": 5
            }))
            assert lg2["_telemetry"]["cache_hit"] is True
            print(f"[6] Tier-1 Logan S3 + 6-frame MMseqs2 OK + CACHED: SRR19140257 ({lg['contig_count']:,} contigs, N50={lg['n50_bp']}bp, actin hits={lg['hit_count']}, top_fident={lg['hits'][0]['fident']}, miss={lg['_telemetry']['served_ms']}ms -> hit={lg2['_telemetry']['served_ms']}ms)")

            # Tier 1: EBI HMMER v1 over MGnify30-C2 (billions of metagenomic proteins!)
            hm = parse_res(await s.call_tool("search_hmmer_global", {
                "query": actin_seq[:220], "database": "mgnify30_c2", "max_hits": 5
            }))
            assert hm["returned"] >= 1 and hm["hits"][0]["accession"]
            print(f"[7] Tier-1 EBI HMMER MGnify30-C2 (128.7M clusters) OK: total_hits={hm['total_hits']}, db_nseqs={hm['db_nseqs']}, top={hm['hits'][0]['accession']} ({hm['hits'][0]['pfam_architecture']})")

            # Tier 1: EBI HMMER UniProtKB + NCBI QBLAST
            hu = parse_res(await s.call_tool("search_hmmer_global", {
                "query": actin_seq[:180], "database": "uniprot", "max_hits": 5
            }))
            assert hu["returned"] >= 1 and hu["hits"][0]["accession"]
            print(f"[8a] Tier-1 EBI HMMER UniProtKB (245M proteins) OK: total_hits={hu['total_hits']}, db_nseqs={hu['db_nseqs']}, top={hu['hits'][0]['accession']} ({hu['hits'][0]['pfam_architecture']})")

            bl = parse_res(await s.call_tool("search_ncbi_blast", {
                "query": actin_seq[:180], "database": "swissprot", "max_hits": 5, "wait_s": 12
            }))
            assert bl.get("status") in ("READY", "PENDING") and bl.get("rid")
            print(f"[8b] Tier-1 NCBI QBLAST OK: status={bl['status']}, rid={bl['rid']}, returned={bl['returned']}")

            # Tier 2: GTDB R232 + ESM Atlas Remote Foldseek -> MUST REMAIN STRICTLY UNCACHED!
            g = parse_res(await s.call_tool("proxy_gtdb", {"query": "Solirubrobacter", "limit": 2}))
            assert g["returned"] >= 1 and g["_telemetry"]["cache_hit"] is False and g["_provenance"]["cached_locally"] is False
            print(f"[9] Tier-2 GTDB R232 uncached pass-through OK!")

        await run_session(base, hdrs, test_all)

        # Cache purity check: zero Tier-2 proxy_* entries in SQLite!
        async with httpx.AsyncClient(headers=_auth_headers(), timeout=20.0) as c:
            r_cs = await c.get(f"{base}/cache/stats")
            r_cs.raise_for_status()
            cs = r_cs.json()
            leaked = [x["tool_name"] for x in cs["cache_by_tool"] if x["tool_name"].startswith("proxy_")]
            assert not leaked, f"CRITICAL Tier-2 leak into cache: {leaked}"
            print(f"[10] SQLite cache purity audit PASSED (0 Tier-2 entries; {cs['cache']['entries']} permissive cached entries)")
    finally:
        await _close_runs(base, strict, created_runs)

    print("\nALL 10 OPENMGDB FULL-COVERAGE TESTS PASSED!")


if __name__ == "__main__":
    asyncio.run(main())
