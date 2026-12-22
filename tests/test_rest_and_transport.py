"""Full REST endpoint coverage (all 7 routes), stateless HTTP, stdio MCP transport, and CLI tests."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import anyio
import pytest
from mcp import ClientSession
from mcp.client.stdio import StdioServerParameters, stdio_client
from starlette.testclient import TestClient

from conftest import ALL_EXPECTED_TOOLS, build_populated_core, make_settings, mcp_call, mcp_list_tools
from openmgdb.cli import cmd_smoke_test, cmd_stats
from openmgdb.proxies import LiveProxyClient
from openmgdb.server import build_http_app


def test_all_7_rest_endpoints_lifecycle_auth_and_validation(tmp_path: Path):
    s = build_populated_core(tmp_path, api_key="api-secret", admin_token="adm-secret")
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=s)
    bearer = {"Authorization": "Bearer api-secret"}
    adm = {**bearer, "X-Admin-Token": "adm-secret"}
    adm_json = {**adm, "Content-Type": "application/json"}

    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        # 1) GET /health (public, no Bearer required, reports populated Core snapshot)
        rh = client.get("/health")
        assert rh.status_code == 200
        h = rh.json()
        assert h["local_core_ready"] is True
        assert h["db_version"] == "open-mgdb-v0.3-fixture000001"
        assert h["stats"]["n_proteins"] == 10 and h["stats"]["n_clusters"] == 4

        # Auth matrix across ALL 6 protected REST endpoints (401 no Bearer, 403 missing admin token)
        protected = [
            ("GET", "/stats"),
            ("POST", "/runs"),
            ("POST", "/runs/nonexistent/close"),
            ("GET", "/runs/nonexistent"),
            ("GET", "/runs/nonexistent/export.jsonl"),
            ("GET", "/cache/stats"),
        ]
        for method, path in protected:
            r401 = client.request(method, path)
            assert r401.status_code == 401, f"{method} {path} -> {r401.status_code}"
            r403 = client.request(method, path, headers=bearer)
            assert r403.status_code == 403, f"{method} {path} -> {r403.status_code}"

        # 2) POST /runs validation edge cases
        assert client.post("/runs", headers=adm_json, content=b"{bad json").status_code == 400
        assert client.post("/runs", headers=adm_json, json=["not-a-dict"]).status_code == 400
        assert client.post("/runs", headers=adm_json, json={"run_id": ""}).status_code == 400
        assert client.post("/runs", headers=adm_json, json={"run_id": "r-bad-mode", "eval_mode": "chaos"}).status_code == 400
        assert client.post("/runs", headers=adm_json, json={"run_id": "r-bad-ttl", "ttl_seconds": True}).status_code == 400
        assert client.post("/runs", headers=adm_json, json={"run_id": "r-bad-ttl2", "ttl_seconds": -5}).status_code == 400
        assert client.post("/runs", headers=adm_json, json={"run_id": "r-bad-calls", "budget_max_calls": True}).status_code == 400
        assert client.post("/runs", headers=adm_json, json={"run_id": "r-bad-ms", "budget_max_compute_ms": -1}).status_code == 400

        # Create locked run via POST /runs
        r_create = client.post(
            "/runs",
            headers=adm_json,
            json={
                "run_id": "rest-e2e-run",
                "model": "test-model",
                "eval_name": "rest-suite",
                "eval_mode": "full-coverage",
                "budget_max_calls": 10,
                "locked": True,
                "issue_token": True,
                "ttl_seconds": 3600,
                "metadata": {"suite": "ci"},
            },
        )
        assert r_create.status_code == 200
        body = r_create.json()
        tok = body["run_token"]
        assert "run_token_hash" not in body["run"]

        # Duplicate locked run -> HTTP 409 Conflict
        r_dup = client.post("/runs", headers=adm_json, json={"run_id": "rest-e2e-run", "locked": True})
        assert r_dup.status_code == 409

        # Execute a cached Tier 0 tool call + an uncached Tier 2 tool call under this locked run
        mcp_hdr = {**bearer, "X-Eval-Run-Id": "rest-e2e-run", "X-Eval-Run-Token": tok}
        c1 = mcp_call(client, mcp_hdr, "explore_clusters", {"min_size": 1, "limit": 2})
        c2 = mcp_call(client, mcp_hdr, "explore_clusters", {"min_size": 1, "limit": 2})
        assert c1["returned"] == 2 and c2["_telemetry"]["cache_hit"] is True
        with patch.object(LiveProxyClient, "proxy_spire", return_value={"returned": 1, "studies": [{"id": "S1"}]}):
            t2 = mcp_call(client, mcp_hdr, "proxy_spire", {"query": "secret-spire-q"})
        assert t2["returned"] == 1

        # 3) GET /stats
        r_stats = client.get("/stats", headers=adm)
        assert r_stats.status_code == 200
        st = r_stats.json()
        assert st["db"]["local_core_ready"] is True
        assert st["telemetry"]["calls"]["total_calls"] == 3

        # 4) GET /runs/{run_id} (200 + 404)
        assert client.get("/runs/does-not-exist", headers=adm).status_code == 404
        r_run = client.get("/runs/rest-e2e-run", headers=adm)
        assert r_run.status_code == 200
        run_sum = r_run.json()
        assert run_sum["budget"]["calls_used"] == 3
        assert run_sum["totals"]["cache_hits"] == 1
        assert "run_token_hash" not in run_sum["run"]

        # 5) GET /runs/{run_id}/export.jsonl
        r_exp = client.get("/runs/rest-e2e-run/export.jsonl", headers=adm)
        assert r_exp.status_code == 200
        assert "application/x-ndjson" in r_exp.headers.get("content-type", "")
        lines = [json.loads(ln) for ln in r_exp.text.strip().splitlines()]
        assert len(lines) == 3
        assert [ln["tool_name"] for ln in lines] == ["explore_clusters", "explore_clusters", "proxy_spire"]
        assert "secret-spire-q" not in lines[2]["args_json"]
        assert "redacted_tier2_args_sha256" in lines[2]["args_json"]

        # 6) GET /cache/stats
        r_cs = client.get("/cache/stats", headers=adm)
        assert r_cs.status_code == 200
        cs = r_cs.json()
        assert cs["cache"]["entries"] == 1
        assert [row["tool_name"] for row in cs["cache_by_tool"]] == ["explore_clusters"]

        # 7) POST /runs/{run_id}/close (404, 413, 200 idempotent, and immediately blocks further /mcp calls!)
        assert client.post("/runs/does-not-exist/close", headers=adm).status_code == 404
        assert client.post("/runs/rest-e2e-run/close", headers=adm, content=b"x" * 70_000).status_code == 413

        r_close = client.post("/runs/rest-e2e-run/close", headers=adm)
        assert r_close.status_code == 200
        closed_at = r_close.json()["run"]["closed_at"]
        assert closed_at and "run_token_hash" not in r_close.json()["run"]

        # Idempotent second close preserves original timestamp
        r_close2 = client.post("/runs/rest-e2e-run/close", headers=adm)
        assert r_close2.status_code == 200 and r_close2.json()["run"]["closed_at"] == closed_at

        # Closed run rejects subsequent MCP tool calls with RUN_CLOSED
        after_close = mcp_call(client, mcp_hdr, "explore_clusters", {"limit": 1})
        assert after_close.get("ok") is False and after_close.get("error_code") == "RUN_CLOSED"


def test_stateless_streamable_http_mode(core_settings):
    app, _, _, _ = build_http_app(host="127.0.0.1", stateless_http=True, settings=core_settings)
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        tools = mcp_list_tools(client, stateless=True)
        assert tools == ALL_EXPECTED_TOOLS
        res = mcp_call(client, {"X-Eval-Run-Id": "stateless-r1"}, "explore_clusters", {"min_size": 1, "limit": 2}, stateless=True)
        assert res["returned"] == 2


def test_mcp_stdio_transport_end_to_end(core_settings):
    """Spawn a real `openmgdb stdio` subprocess and exercise initialize, list_tools, and call_tool over pipes."""
    env = os.environ.copy()
    env["OPENMGDB_ROOT"] = str(core_settings.root)

    async def _run_stdio():
        params = StdioServerParameters(
            command=sys.executable,
            args=["-m", "openmgdb.cli", "stdio"],
            env=env,
        )
        async with stdio_client(params) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                tools = sorted(t.name for t in (await session.list_tools()).tools)
                assert tools == ALL_EXPECTED_TOOLS

                res = await session.call_tool("explore_clusters", {"unannotated_only": True, "min_size": 5})
                sc = getattr(res, "structured_content", None) or getattr(res, "structuredContent", None)
                payload = sc if sc else json.loads(res.content[0].text)
                assert payload["total_matching_clusters"] == 1
                assert payload["clusters"][0]["cluster_id"] == "MGC0000002"

                det_res = await session.call_tool("get_protein_details", {"protein_id": "MGP00000001", "include_cds": True})
                dsc = getattr(det_res, "structured_content", None) or getattr(det_res, "structuredContent", None)
                det = dsc if dsc else json.loads(det_res.content[0].text)
                assert det["found"] is True and det["cds_nt_seq"] == "ATGGCT" * 25

    anyio.run(_run_stdio)


def test_cli_stats_and_smoke_test(tmp_path: Path, monkeypatch, capsys):
    # 1) smoke-test exits 1 when Core snapshot is not built
    empty_dir = tmp_path / "empty"
    empty_dir.mkdir()
    monkeypatch.setenv("OPENMGDB_ROOT", str(empty_dir))
    with pytest.raises(SystemExit) as exc:
        cmd_smoke_test(SimpleNamespace())
    assert exc.value.code == 1
    capsys.readouterr()

    # 2) smoke-test succeeds end-to-end against populated synthetic Core snapshot + binary shims
    built_dir = tmp_path / "built"
    built_dir.mkdir()
    build_populated_core(built_dir)
    monkeypatch.setenv("OPENMGDB_ROOT", str(built_dir))
    cmd_smoke_test(SimpleNamespace())
    smoke_out = capsys.readouterr().out
    assert "Blind mode redaction PASSED:" in smoke_out
    assert "Foldseek+ProstT5 returned" in smoke_out

    # 3) cmd_stats global, existing run-id, & missing run-id
    cmd_stats(SimpleNamespace(run_id=None))
    gstats = json.loads(capsys.readouterr().out)
    assert "calls" in gstats and "cache" in gstats

    from openmgdb.telemetry import RunSpec, TelemetryCacheStore

    store = TelemetryCacheStore(built_dir / "db/telemetry.sqlite")
    store.create_run(RunSpec(run_id="cli-stat-run", model="m1", eval_name="e1"))
    cmd_stats(SimpleNamespace(run_id="cli-stat-run"))
    rstats = json.loads(capsys.readouterr().out)
    assert rstats["run"]["run_id"] == "cli-stat-run"

    with pytest.raises(SystemExit) as exc2:
        cmd_stats(SimpleNamespace(run_id="no-such-run"))
    assert exc2.value.code == 1
