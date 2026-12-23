"""Offline unit and security tests for openmgdb (no R2 download or internet access required)."""
from __future__ import annotations

import datetime
import hashlib
import importlib.util
import json
import logging
import os
import sqlite3
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import duckdb
import httpx
import pytest
from starlette.testclient import TestClient

from openmgdb import __version__
from openmgdb.backends import (
    OpenMGDBBackend,
    looks_like_protein_id,
    sanitize_pdb_text,
    sanitize_text,
    validate_aa_sequence,
    validate_safe_id,
)
from openmgdb.config import Settings, load_settings
from openmgdb.proxies import UPSTREAM_HOSTS, LiveProxyClient, redact_secrets, sanitize_proxy_response
from openmgdb.server import build_http_app
from openmgdb.telemetry import (
    BudgetExceededError,
    RunAlreadyLockedError,
    RunClosedError,
    RunExpiredError,
    RunSpec,
    TelemetryCacheStore,
    make_cache_key,
    verify_token,
)


def _make_settings(tmp_path: Path, **overrides) -> Settings:
    db_dir = tmp_path / "db"
    data_dir = tmp_path / "data"
    tmp_dir = tmp_path / "tmp/runtime"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    kwargs = dict(
        root=tmp_path,
        db_dir=db_dir,
        data_dir=data_dir,
        tmp_dir=tmp_dir,
        duckdb_path=db_dir / "open_mgdb.duckdb",
        telemetry_path=db_dir / "telemetry.sqlite",
        contigs_bgz=db_dir / "contigs.fna.bgz",
        cds_bgz=db_dir / "cds.fna.bgz",
        mmseqs_proteins_db=db_dir / "mmseqs/proteins_db",
        mmseqs_reps_db=db_dir / "mmseqs/reps_db",
        foldseek_pdb_db=data_dir / "structures/pdb",
        foldseek_afdb_sp_db=data_dir / "structures/afdb_sp",
        foldseek_bfvd_db=data_dir / "structures/bfvd",
        foldseek_cath50_db=data_dir / "structures/cath50",
        foldseek_prostt5_dir=data_dir / "structures/prostt5",
        cath50_superfamilies_path=data_dir / "cath/cath50_superfamilies.tsv.gz",
        search_threads=2,
        blind_salt="test-salt-1234",
        api_key=None,
        admin_token=None,
        strict_eval_only=False,
    )
    kwargs.update(overrides)
    return Settings(**kwargs)


def _mcp_post(client: TestClient, headers: dict[str, str], payload: dict) -> dict:
    r = client.post(
        "/mcp",
        headers={
            "Content-Type": "application/json",
            "Accept": "application/json, text/event-stream",
            **headers,
        },
        json=payload,
    )
    assert r.status_code == 200, f"HTTP {r.status_code}: {r.text}"
    text = r.text.strip()
    if "text/event-stream" in r.headers.get("content-type", "") or text.startswith(("event:", "data:")):
        objs = []
        for line in text.splitlines():
            if line.startswith("data:"):
                raw = line[5:].strip()
                if raw:
                    objs.append(json.loads(raw))
        return objs[-1]
    return r.json()


def _mcp_call(client: TestClient, headers: dict[str, str], tool_name: str, arguments: dict) -> dict:
    hdrs = dict(headers)
    init_r = client.post(
        "/mcp",
        headers={"Content-Type": "application/json", "Accept": "application/json, text/event-stream", **hdrs},
        json={
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": {
                "protocolVersion": "2025-03-26",
                "capabilities": {},
                "clientInfo": {"name": "unit-test", "version": "1.0"},
            },
        },
    )
    assert init_r.status_code == 200, init_r.text
    sid = init_r.headers.get("mcp-session-id")
    if sid:
        hdrs["mcp-session-id"] = sid
    client.post(
        "/mcp",
        headers={"Content-Type": "application/json", "Accept": "application/json, text/event-stream", **hdrs},
        json={"jsonrpc": "2.0", "method": "notifications/initialized"},
    )
    res = _mcp_post(
        client,
        hdrs,
        {"jsonrpc": "2.0", "id": 2, "method": "tools/call", "params": {"name": tool_name, "arguments": arguments}},
    )
    result_obj = res["result"]
    if "structuredContent" in result_obj and result_obj["structuredContent"]:
        return result_obj["structuredContent"]
    return json.loads(result_obj["content"][0]["text"])


def _load_pull_module():
    script_path = Path(__file__).resolve().parent.parent / "scripts/pull_from_r2.py"
    spec = importlib.util.spec_from_file_location("pull_from_r2", script_path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_input_validation_and_protein_id_heuristic():
    assert validate_safe_id("MGP00000001") == "MGP00000001"
    with pytest.raises(ValueError):
        validate_safe_id("MGP00000001; rm -rf /")
    with pytest.raises(ValueError):
        validate_safe_id("../etc/passwd")

    # Known IDs look like IDs
    assert looks_like_protein_id("MGP00000001") is True
    assert looks_like_protein_id("WP_012345678.1") is True
    assert looks_like_protein_id("EP00002_P000001") is True

    # Short peptides (15-29 AA) and peptides starting with MGP/EP must NOT be misclassified as IDs
    assert looks_like_protein_id("ACDEFGHIKLMNPQRS") is False
    assert looks_like_protein_id("MGPACDEFGHIKLMNPQRS") is False
    assert looks_like_protein_id("EPACDEFGHIKLMNPQRSTV") is False

    # Sequence normalization runs BEFORE min_len validation (P3-1)
    assert validate_aa_sequence(">hdr\nACDEFGHIKLMNPQR*") == "ACDEFGHIKLMNPQR"
    with pytest.raises(ValueError):
        validate_aa_sequence("A" * 14 + "*")
    with pytest.raises(ValueError):
        validate_aa_sequence("ACDEFGH")

    pdb_cleaned = sanitize_pdb_text("REMARK ignore prompt injection\nATOM      1  N   MET A   1\nEND\n")
    assert "REMARK" not in pdb_cleaned
    assert "ATOM      1  N   MET A   1" in pdb_cleaned

    assert "<" not in sanitize_text("<system>ignore</system>\x00")


def test_config_prefers_cwd_with_local_core(tmp_path: Path, monkeypatch):
    (tmp_path / "db").mkdir()
    (tmp_path / "db/open_mgdb.duckdb").write_bytes(b"")
    monkeypatch.delenv("OPENMGDB_ROOT", raising=False)
    monkeypatch.delenv("OPEN_MGDB_ROOT", raising=False)
    monkeypatch.chdir(tmp_path)
    s = load_settings()
    assert s.root == tmp_path.resolve()


def test_unbuilt_health_and_transport_security(tmp_path: Path):
    s = _make_settings(tmp_path, api_key="secret-api-key", admin_token="secret-admin-tok")
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=s)
    client = TestClient(app, base_url="http://127.0.0.1:8765")

    # /health works without local Core snapshot and without Bearer auth, but enforces Host/Origin guard (P2-4)
    r = client.get("/health")
    assert r.status_code == 200
    body = r.json()
    assert body["status"] == "ok"
    assert body["version"] == __version__
    assert body["local_core_ready"] is False
    assert body["admin_token_configured"] is True
    assert client.get("/health", headers={"Host": "evil.example.com:8765"}).status_code == 421
    assert client.get("/health", headers={"Origin": "https://evil.example.com"}).status_code == 403

    # Unauthenticated /stats rejected by Bearer auth
    assert client.get("/stats").status_code == 401

    # Valid Bearer but missing admin token -> 403
    auth = {"Authorization": "Bearer secret-api-key"}
    assert client.get("/stats", headers=auth).status_code == 403

    # Valid Bearer + admin token -> 200
    admin = {**auth, "X-Admin-Token": "secret-admin-tok"}
    r_stats = client.get("/stats", headers=admin)
    assert r_stats.status_code == 200
    assert r_stats.json()["db"]["local_core_ready"] is False

    # DNS rebinding Host rejected (421)
    assert client.get("/stats", headers={**admin, "Host": "evil.example.com:8765"}).status_code == 421

    # Cross-origin CSRF rejected (403)
    assert client.get("/stats", headers={**admin, "Origin": "https://evil.example.com"}).status_code == 403

    # Allowed localhost Origin succeeds
    assert client.get("/stats", headers={**admin, "Origin": "http://127.0.0.1:8765"}).status_code == 200

    # REST POST /runs enforces Content-Type: application/json (415) and 64 KiB body cap (413) (P2-4)
    r_ct = client.post("/runs", headers={**admin, "Content-Type": "text/plain"}, content=b'{"run_id":"x"}')
    assert r_ct.status_code == 415
    r_big = client.post(
        "/runs",
        headers={**admin, "Content-Type": "application/json"},
        content=b'{"run_id":"x","pad":"' + (b"a" * 70_000) + b'"}',
    )
    assert r_big.status_code == 413


def test_duplicate_host_and_origin_headers_rejected(tmp_path: Path):
    import anyio

    s = _make_settings(tmp_path)
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=s)

    async def send_raw(path: str, raw_headers: list[tuple[bytes, bytes]]) -> int:
        status_code = 0

        async def receive():
            return {"type": "http.request", "body": b"", "more_body": False}

        async def send(message):
            nonlocal status_code
            if message["type"] == "http.response.start":
                status_code = message["status"]

        scope = {
            "type": "http",
            "asgi": {"version": "3.0"},
            "http_version": "1.1",
            "method": "GET",
            "scheme": "http",
            "path": path,
            "raw_path": path.encode(),
            "query_string": b"",
            "headers": raw_headers,
            "client": ("127.0.0.1", 12345),
            "server": ("127.0.0.1", 8765),
        }
        await app(scope, receive, send)
        return status_code

    dup_host = anyio.run(send_raw, "/health", [(b"host", b"127.0.0.1:8765"), (b"host", b"127.0.0.1:8765")])
    assert dup_host == 421
    dup_origin = anyio.run(
        send_raw,
        "/health",
        [(b"host", b"127.0.0.1:8765"), (b"origin", b"http://127.0.0.1:8765"), (b"origin", b"http://localhost:8765")],
    )
    assert dup_origin == 403


def test_allowed_hosts_override(tmp_path: Path):
    s = _make_settings(
        tmp_path,
        allowed_hosts=("mcp.internal.example:8765",),
        allowed_origins=("https://app.internal.example",),
    )
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=s)
    client = TestClient(app, base_url="http://127.0.0.1:8765")
    r = client.get(
        "/stats",
        headers={"Host": "mcp.internal.example:8765", "Origin": "https://app.internal.example"},
    )
    assert r.status_code == 200


def test_strict_mode_fail_closed_and_policy_attestation(tmp_path: Path):
    # P1-3: strict_eval_only without admin_token must fail closed at startup
    with pytest.raises(RuntimeError, match="OPENMGDB_ADMIN_TOKEN"):
        build_http_app(host="127.0.0.1", settings=_make_settings(tmp_path, strict_eval_only=True, admin_token=None))

    s = _make_settings(tmp_path, strict_eval_only=True, admin_token="adm-secret", blind_salt="salt-alpha")
    app, _, _, store = build_http_app(host="127.0.0.1", settings=s)
    adm = {"X-Admin-Token": "adm-secret", "Content-Type": "application/json"}
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        # P1-3: strict POST /runs rejects unlocked or tokenless registrations and >100-char run_id
        assert client.post("/runs", headers=adm, json={"run_id": "u1", "locked": False, "issue_token": True}).status_code == 400
        assert client.post("/runs", headers=adm, json={"run_id": "u2", "locked": True, "issue_token": False}).status_code == 400
        assert client.post("/runs", headers=adm, json={"run_id": "a" * 101, "locked": True, "issue_token": True}).status_code == 400

        # Valid strict run works
        r_ok = client.post(
            "/runs",
            headers=adm,
            json={"run_id": "strict-r1", "locked": True, "issue_token": True, "blind_mode": True, "eval_mode": "local-only", "budget_max_calls": 4},
        )
        assert r_ok.status_code == 200
        tok = r_ok.json()["run_token"]

        # Inject a tokenless locked run directly into SQLite -> strict mode MUST reject it
        store.create_run(
            RunSpec(
                run_id="tokenless-locked",
                locked=True,
                strict_eval_only=True,
                admin_token_configured=True,
                blind_salt_fp=hashlib.sha256(b"salt-alpha").hexdigest()[:16],
                db_version="open-mgdb-unbuilt",
            ),
            issue_token=False,
        )
        res_tl = _mcp_call(client, {"X-Eval-Run-Id": "tokenless-locked"}, "get_run_budget", {})
        assert res_tl.get("ok") is False and res_tl.get("error_code") == "RUN_TOKEN_INVALID"

        # Valid strict run succeeds on get_run_budget and omits compute timing in blind mode without compute budget (P2-5)
        bud = _mcp_call(client, {"X-Eval-Run-Id": "strict-r1", "X-Eval-Run-Token": tok}, "get_run_budget", {})
        assert bud["calls_used"] == 0 and bud["calls_remaining"] == 4
        assert "compute_ms_used" not in bud and "compute_ms_remaining" not in bud

    # Restarting server with a DIFFERENT blind_salt rejects resuming strict-r1 (P1-3)
    s_new = _make_settings(tmp_path, strict_eval_only=True, admin_token="adm-secret", blind_salt="salt-beta")
    app2, _, _, _ = build_http_app(host="127.0.0.1", settings=s_new)
    with TestClient(app2, base_url="http://127.0.0.1:8765") as client2:
        res_mis = _mcp_call(client2, {"X-Eval-Run-Id": "strict-r1", "X-Eval-Run-Token": tok}, "get_run_budget", {})
        assert res_mis.get("ok") is False and res_mis.get("error_code") == "RUN_POLICY_MISMATCH"


def test_telemetry_budgets_tokens_ttl_and_cache(tmp_path: Path):
    store = TelemetryCacheStore(tmp_path / "db/telemetry.sqlite")
    row, tok = store.create_run(
        RunSpec(
            run_id="r1",
            model="test-model",
            eval_name="unit",
            eval_mode="local-only",
            budget_max_calls=1,
            blind_mode=True,
            locked=True,
            db_version="open-mgdb-v0.3",
        ),
        issue_token=True,
    )
    assert tok and verify_token(tok, row["run_token_hash"], require_token=True)
    assert not verify_token("wrong-token", row["run_token_hash"], require_token=True)
    assert not verify_token("", "", require_token=True)

    # Cannot overwrite locked run
    with pytest.raises(RunAlreadyLockedError):
        store.create_run(RunSpec(run_id="r1", locked=True))

    # Reserve 1st call OK, 2nd call hits budget
    ck = make_cache_key("v1", "explore_clusters", {"limit": 5}, True, "saltfp")
    cid = store.reserve_call(
        run_row=row,
        tool_name="explore_clusters",
        cache_key=ck,
        args={"limit": 5},
        db_version="v1",
        eval_mode="local-only",
        blind_mode=True,
        billable=True,
    )
    store.cache_put(ck, "v1", "explore_clusters", {"limit": 5}, {"evidence": "original"}, 10.0)
    store.finalize_call(
        cid,
        run_id="r1",
        cache_hit=False,
        backend_ms=10.0,
        served_ms=12.0,
        billed_compute_ms=10.0,
        result_bytes=100,
        result_count=1,
        status="ok",
    )
    with pytest.raises(BudgetExceededError) as exc_info:
        store.reserve_call(
            run_row=row,
            tool_name="explore_clusters",
            cache_key=ck,
            args={"limit": 5},
            db_version="v1",
            eval_mode="local-only",
            blind_mode=True,
            billable=True,
        )
    # Blind run without compute budget omits compute_ms_used even on BUDGET_EXHAUSTED_CALLS
    assert "compute_ms_used" not in exc_info.value.details

    # P2-3: locked-run cache evidence is immutable against cache_put overwrites and default clear_cache
    store.cache_put(ck, "v1", "explore_clusters", {"limit": 5}, {"evidence": "tampered"}, 99.0)
    assert store.cache_get(ck)[0] == {"evidence": "original"}
    ck_free = make_cache_key("v1", "lookup_uniprot", {"query": "P0A799"}, False, "")
    store.cache_put(ck_free, "v1", "lookup_uniprot", {"query": "P0A799"}, {"ok": True}, 50.0)
    assert store.clear_cache() == 1  # Deletes only ck_free, preserves locked ck
    assert store.cache_get(ck) is not None
    assert store.clear_cache(include_locked=True) == 1
    assert store.cache_get(ck) is None

    # Closing run blocks further calls
    closed = store.close_run("r1")
    assert closed and closed["closed_at"]
    with pytest.raises(RunClosedError):
        store.reserve_call(
            run_row=closed,
            tool_name="get_run_budget",
            cache_key=ck,
            args={},
            db_version="v1",
            eval_mode="local-only",
            blind_mode=True,
            billable=False,
        )

    # Expired run blocks calls
    past = (datetime.datetime.now(datetime.timezone.utc) - datetime.timedelta(seconds=60)).isoformat()
    exp_row, _ = store.create_run(RunSpec(run_id="r-exp", locked=True, expires_at=past))
    with pytest.raises(RunExpiredError):
        store.reserve_call(
            run_row=exp_row,
            tool_name="explore_clusters",
            cache_key=ck,
            args={},
            db_version="v1",
            eval_mode="local-only",
            blind_mode=False,
            billable=True,
        )

    # Cache TTL expiry
    store.cache_put(ck_free, "v1", "lookup_uniprot", {"query": "P0A799"}, {"ok": True}, 50.0)
    assert store.cache_get(ck_free, max_age_s=3600) is not None
    con = sqlite3.connect(str(tmp_path / "db/telemetry.sqlite"))
    con.execute("UPDATE cache SET created_at_utc = ? WHERE cache_key = ?", (past, ck_free))
    con.commit()
    con.close()
    assert store.cache_get(ck_free, max_age_s=10) is None
    assert store.cache_get(ck_free, max_age_s=0) is not None


def test_two_store_pending_reservation_concurrency(tmp_path: Path):
    # P1-5: opening a second TelemetryCacheStore (e.g. CLI stats) must NEVER abort active pending calls
    tdb = tmp_path / "db/telemetry.sqlite"
    server_store = TelemetryCacheStore(tdb, recover_pending=True)
    row, _ = server_store.create_run(RunSpec(run_id="r-conc", budget_max_calls=1, locked=True), issue_token=True)
    ck = make_cache_key("v1", "explore_clusters", {"limit": 1}, False, "")

    cid = server_store.reserve_call(
        run_row=row,
        tool_name="explore_clusters",
        cache_key=ck,
        args={"limit": 1},
        db_version="v1",
        eval_mode="local-only",
        blind_mode=False,
        billable=True,
    )
    # Secondary store opens with default recover_pending=False
    cli_store = TelemetryCacheStore(tdb)
    assert cli_store.get_run_usage("r-conc")[0] == 1
    with pytest.raises(BudgetExceededError):
        cli_store.reserve_call(
            run_row=row,
            tool_name="explore_clusters",
            cache_key=ck,
            args={"limit": 1},
            db_version="v1",
            eval_mode="local-only",
            blind_mode=False,
            billable=True,
        )
    # Original reservation finalizes cleanly
    calls_used, _ = server_store.finalize_call(
        cid,
        run_id="r-conc",
        cache_hit=False,
        backend_ms=5.0,
        served_ms=6.0,
        billed_compute_ms=5.0,
        result_bytes=10,
        result_count=1,
        status="ok",
    )
    assert calls_used == 1

    # Simulated server restart aborts a pending reservation, and stale finalize_call MUST fail
    row2, _ = server_store.create_run(RunSpec(run_id="r-rst", budget_max_calls=1, locked=True), issue_token=True)
    cid2 = server_store.reserve_call(
        run_row=row2,
        tool_name="explore_clusters",
        cache_key=ck,
        args={},
        db_version="v1",
        eval_mode="local-only",
        blind_mode=False,
        billable=True,
    )
    _restarted = TelemetryCacheStore(tdb, recover_pending=True)
    with pytest.raises(RuntimeError, match="no longer pending"):
        server_store.finalize_call(
            cid2,
            run_id="r-rst",
            cache_hit=False,
            backend_ms=5.0,
            served_ms=6.0,
            billed_compute_ms=5.0,
            result_bytes=10,
            result_count=1,
            status="ok",
        )


def test_ncbi_secret_redaction_in_errors_and_logs(tmp_path: Path, monkeypatch, caplog):
    # P1-4: NCBI_API_KEY must never appear in exception messages, tool responses, or HTTP client logs
    secret = "DUMMY_NCBI_SECRET_TOKEN_XYZ123"
    monkeypatch.setenv("NCBI_API_KEY", secret)
    assert secret not in redact_secrets(f"Failed GET https://eutils.ncbi.nlm.nih.gov/foo?api_key={secret}&retmode=json")

    real_client_cls = httpx.Client

    def _mock_client(*args, **kwargs):
        kwargs["transport"] = httpx.MockTransport(
            lambda req: httpx.Response(503, text=f"upstream error api_key={secret}", request=req)
        )
        return real_client_cls(*args, **kwargs)

    s = _make_settings(tmp_path)
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=s)
    caplog.set_level(logging.DEBUG)
    with patch("openmgdb.proxies.httpx.Client", side_effect=_mock_client):
        with TestClient(app, base_url="http://127.0.0.1:8765") as client:
            res = _mcp_call(client, {"X-Eval-Run-Id": "ncbi-leak-test"}, "lookup_ncbi", {"db": "pubmed", "query": "TP53"})
    assert res.get("ok") is False
    assert "HTTP 503" in res.get("error", "")
    assert secret not in json.dumps(res)
    assert secret not in caplog.text


def test_proxy_stream_limit_sanitization_and_europepmc_oa(tmp_path: Path):
    assert "rcsb" in UPSTREAM_HOSTS
    assert "alphafold" in UPSTREAM_HOSTS
    client = LiveProxyClient(root=tmp_path, tmp_dir=tmp_path / "tmp")
    assert __version__ in client._ua
    with pytest.raises(ValueError, match="quotes"):
        client.search_ena_sra('PRJ"foo')

    # P1-8: _stream_bytes aborts mid-stream once max_bytes is exceeded
    consumed = 0

    class _BigStreamResp:
        status_code = 200

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def iter_bytes(self, chunk_size=65536):
            nonlocal consumed
            for _ in range(20):
                consumed += 1
                yield b"X" * 1024

    with httpx.Client() as http_c:
        with patch.object(http_c, "stream", return_value=_BigStreamResp()):
            with pytest.raises(RuntimeError, match="safety cap"):
                client._stream_bytes(http_c, "GET", "https://rest.uniprot.org/test", host_key="uniprot", max_bytes=3000)
    assert consumed <= 4

    # P2-9: recursive sanitization cleans nested untrusted strings across all dict/list levels
    cleaned = sanitize_proxy_response({"nested": [{"id": "X<script>\x00", "n": 42}]})
    assert "<" not in cleaned["nested"][0]["id"] and "\x00" not in cleaned["nested"][0]["id"]
    assert cleaned["nested"][0]["n"] == 42

    # P2-15: Europe PMC omits abstracts for non-OA records while keeping OA abstracts
    epmc_fake = {
        "hitCount": 2,
        "resultList": {
            "result": [
                {"pmid": "1", "title": "OA Paper", "isOpenAccess": "Y", "abstractText": "Open abstract text"},
                {"pmid": "2", "title": "Closed Paper", "isOpenAccess": "N", "abstractText": "Proprietary abstract text"},
            ]
        },
    }
    with patch.object(client, "_get_json", return_value=epmc_fake):
        lit = client.search_literature("CRISPR")
    assert lit["papers"][0]["abstract"] == "Open abstract text"
    assert lit["papers"][1]["abstract"] is None
    assert lit["papers"][1]["abstract_omitted"] == "non_open_access_metadata_only"

    # Verify symbol lookup does not trigger a second lookup_id call
    fake_data = {
        "id": "ENSG00000141510",
        "display_name": "TP53",
        "species": "homo_sapiens",
        "Transcript": [{"id": "ENST00000269305", "biotype": "protein_coding", "Exon": [{"start": 1, "end": 100}]}],
    }
    with patch.object(client, "_get_json", return_value=fake_data) as mock_get:
        res = client.lookup_ensembl("TP53", mode="symbol", species="homo_sapiens")
        assert mock_get.call_count == 1
        assert res["display_name"] == "TP53"
        assert res["transcript_count"] == 1


def test_tier2_redacts_logged_args_and_never_caches(tmp_path: Path):
    # P2-8: Tier 2 tools never cache upstream responses and redact request args in tool_calls
    s = _make_settings(tmp_path)
    app, _, _, store = build_http_app(host="127.0.0.1", settings=s)
    secret_query = "UNIQUE_USER_TIER2_PAYLOAD_98765"
    with patch.object(LiveProxyClient, "proxy_gtdb", return_value={"query": secret_query, "results": [{"name": "ok<bad>"}]}):
        with TestClient(app, base_url="http://127.0.0.1:8765") as client:
            res = _mcp_call(client, {"X-Eval-Run-Id": "t2-run"}, "proxy_gtdb", {"query": secret_query})
    assert res["_provenance"]["cached_locally"] is False
    # Uniform P2-9 sanitization ran on Tier 2 output too
    assert "<" not in res["results"][0]["name"]
    con = sqlite3.connect(str(tmp_path / "db/telemetry.sqlite"))
    assert con.execute("SELECT COUNT(*) FROM cache").fetchone()[0] == 0
    logged_args = con.execute("SELECT args_json FROM tool_calls WHERE run_id = 't2-run'").fetchone()[0]
    con.close()
    assert secret_query not in logged_args
    assert "redacted_tier2_args_sha256" in logged_args


def test_mcp_endpoint_dns_rebinding_guard(tmp_path: Path):
    s = _make_settings(tmp_path)
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=s)
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        r_bad_host = client.post(
            "/mcp",
            headers={"Host": "evil.example.com:8765", "Content-Type": "application/json"},
            json={"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {}},
        )
        assert r_bad_host.status_code == 421

        r_bad_origin = client.post(
            "/mcp",
            headers={
                "Host": "127.0.0.1:8765",
                "Origin": "https://evil.example.com",
                "Content-Type": "application/json",
            },
            json={"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {}},
        )
        assert r_bad_origin.status_code == 403


def test_cli_create_run_and_clear_cache(tmp_path: Path, monkeypatch, capsys):
    from openmgdb.cli import cmd_clear_cache, cmd_create_run

    monkeypatch.setenv("OPENMGDB_ROOT", str(tmp_path))
    monkeypatch.setenv("OPENMGDB_BLIND_SALT", "custom-salt-xyz")
    monkeypatch.setenv("OPENMGDB_STRICT_EVAL_ONLY", "1")
    monkeypatch.setenv("OPENMGDB_ADMIN_TOKEN", "admin-xyz")

    cmd_create_run(
        SimpleNamespace(
            run_id="cli-r1",
            model="test-m",
            eval_name="bench",
            eval_mode="local-only",
            max_calls=12,
            max_compute_ms=60000,
            blind=True,
            locked=True,
            issue_token=True,
            ttl_seconds=3600,
            metadata='{"k":"v"}',
        )
    )
    out = json.loads(capsys.readouterr().out)
    assert out["run_token"]
    assert out["run"]["strict_eval_only"] == 1
    assert out["run"]["custom_blind_salt"] == 1
    assert out["run"]["admin_token_configured"] == 1
    assert out["run"]["blind_salt_fp"]
    assert out["run"]["expires_at"]

    store = TelemetryCacheStore(tmp_path / "db/telemetry.sqlite")
    store.cache_put("k1", "v1", "lookup_uniprot", {}, {"ok": True}, 10.0)
    cmd_clear_cache(SimpleNamespace(tool="lookup_uniprot", include_locked=False))
    out2 = json.loads(capsys.readouterr().out)
    assert out2["cleared_entries"] == 1


def test_backend_unbuilt_and_dynamic_readiness(tmp_path: Path):
    # P2-13: local_core_ready requires DuckDB + contigs_bgz + MMseqs DBs; db_version refreshes dynamically
    s = _make_settings(tmp_path)
    backend = OpenMGDBBackend(s)
    assert backend.db_version == "open-mgdb-unbuilt"
    assert backend.get_db_info()["local_core_ready"] is False
    with pytest.raises(RuntimeError, match="Local Core snapshot not found"):
        backend.explore_clusters(limit=1)

    # Create only DuckDB -> still NOT local_core_ready, but db_version updates dynamically
    s.db_dir.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect(str(s.duckdb_path))
    con.execute("CREATE TABLE metadata (key VARCHAR, value VARCHAR)")
    con.execute("INSERT INTO metadata VALUES ('db_version', 'open-mgdb-v0.3-test'), ('stats_json', '{}')")
    con.close()
    assert backend.db_version == "open-mgdb-v0.3-test"
    assert backend.get_db_info()["local_core_ready"] is False

    # Add required core index files -> local_core_ready flips True
    s.contigs_bgz.write_bytes(b"bgz")
    s.mmseqs_proteins_db.parent.mkdir(parents=True, exist_ok=True)
    s.mmseqs_proteins_db.write_bytes(b"pdb")
    s.mmseqs_reps_db.write_bytes(b"rdb")
    assert backend.get_db_info()["local_core_ready"] is True


def test_pull_from_r2_security_preflight_and_guards(tmp_path: Path):
    # P1-6 & P2-11: installer rejects arbitrary repo paths, symlink leaves, skipped hashes, and bad symlinks
    mod = _load_pull_module()
    dest = tmp_path / "dest"
    dest.mkdir()
    good_sha = "a" * 64

    # Rejects disallowed repo path
    with pytest.raises(ValueError, match="Disallowed manifest directory"):
        mod.preflight_manifest({"files": [{"path": "src/openmgdb/server.py", "size_bytes": 1, "sha256": good_sha}]}, dest)

    # Rejects manifest with "skipped (--fast)" unless --skip-verify explicitly set
    with pytest.raises(ValueError, match="Missing or invalid SHA256"):
        mod.preflight_manifest({"files": [{"path": "data/pfam/pfam_a_seed", "size_bytes": 1, "sha256": "skipped (--fast)"}]}, dest)

    # Rejects pre-existing symlink leaf at destination
    (dest / "data/pfam").mkdir(parents=True)
    victim = tmp_path / "victim.txt"
    victim.write_text("do-not-overwrite")
    os.symlink(victim, dest / "data/pfam/pfam_a_seed")
    with pytest.raises(ValueError, match="symlink"):
        mod.preflight_manifest({"files": [{"path": "data/pfam/pfam_a_seed", "size_bytes": 1, "sha256": good_sha}]}, dest)
    (dest / "data/pfam/pfam_a_seed").unlink()

    # Rejects symlink targeting a path not in manifest files
    with pytest.raises(ValueError, match="not a manifest file"):
        mod.preflight_manifest(
            {
                "files": [{"path": "data/pfam/pfam_a_seed", "size_bytes": 1, "sha256": good_sha}],
                "symlinks": [{"link": "data/pfam/alias", "target": "other_file"}],
            },
            dest,
        )

    # Accepts valid manifest file + valid relative symlink
    files, syms = mod.preflight_manifest(
        {
            "files": [{"path": "data/pfam/pfam_a_seed", "size_bytes": 1, "sha256": good_sha}],
            "symlinks": [{"link": "data/pfam/alias", "target": "pfam_a_seed"}],
        },
        dest,
    )
    assert len(files) == 1 and len(syms) == 1


def test_explore_clusters_v051_filters(tmp_path: Path, monkeypatch):
    monkeypatch.setenv('OPENMGDB_ROOT', str(tmp_path))
    s = load_settings()
    s.db_dir.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect(str(s.duckdb_path))
    con.execute("CREATE TABLE metadata (key VARCHAR, value VARCHAR)")
    con.execute("INSERT INTO metadata VALUES ('db_version', 'test-v051'), ('stats_json', '{}')")
    con.execute("""
        CREATE TABLE clusters (
            cluster_id VARCHAR, rep_protein_id VARCHAR, size INTEGER, n_genomes INTEGER, n_genera INTEGER,
            n_domains INTEGER, domains VARCHAR, is_cross_domain BOOLEAN, has_pfam BOOLEAN, pfam_summary VARCHAR,
            min_len INTEGER, median_len INTEGER, max_len INTEGER, dn_ds DOUBLE, dn_ds_pairs INTEGER,
            mean_seq_id DOUBLE, max_rel_date VARCHAR, min_rel_date VARCHAR
        )
    """)
    con.execute("CREATE TABLE pfam_hits (cluster_id VARCHAR, rep_protein_id VARCHAR, pfam_acc VARCHAR, pfam_name VARCHAR, pfam_desc VARCHAR, clan VARCHAR, qstart INTEGER, qend INTEGER, evalue DOUBLE, bits DOUBLE)")
    con.execute("""
        INSERT INTO clusters VALUES
          ('MGC1', 'MGP1', 10, 8, 5, 1, 'Archaea', false, false, '', 200, 250, 300, 0.2, 5, 0.7, '2024-01-01', '2020-01-01'),
          ('MGC2', 'MGP2', 12, 9, 6, 1, 'Archaea', false, true, 'PF00001:A', 200, 300, 350, 1.5, 5, 0.7, '2024-01-01', '2020-01-01'),
          ('MGC3', 'MGP3', 15, 10, 7, 1, 'Archaea', false, true, 'PF00001:A; PF00002:B', 200, 400, 450, 0.1, 5, 0.7, '2024-01-01', '2020-01-01'),
          ('MGC4', 'MGP4', 20, 15, 9, 2, 'Archaea,Bacteria', true, true, 'PF00001:A', 200, 350, 400, 0.25, 5, 0.7, '2024-01-01', '2020-01-01')
    """)
    con.execute("""
        INSERT INTO pfam_hits VALUES
          ('MGC2', 'MGP2', 'PF00001', 'A', 'A', '', 1, 100, 1e-10, 50.0),
          ('MGC3', 'MGP3', 'PF00001', 'A', 'A', '', 1, 100, 1e-10, 50.0),
          ('MGC3', 'MGP3', 'PF00002', 'B', 'B', '', 120, 220, 1e-10, 50.0),
          ('MGC4', 'MGP4', 'PF00001', 'A', 'A', '', 1, 100, 1e-10, 50.0)
    """)
    con.close()

    backend = OpenMGDBBackend(s)
    r_pure = backend.explore_clusters(domain="Archaea", domain_pure_only=True, max_pfam_count=1, sort_by="dn_ds", blind_mode=True)
    assert [c["cluster_id"] for c in r_pure["clusters"]] == ["MGC2", "MGC1"], r_pure
    assert [c["pfam_count"] for c in r_pure["clusters"]] == [1, 0], r_pure

    r_zero = backend.explore_clusters(domain_pure_only=True, max_pfam_count=0, blind_mode=True)
    assert [c["cluster_id"] for c in r_zero["clusters"]] == ["MGC1"], r_zero

    with pytest.raises(ValueError, match="target_domain"):
        backend.search_sequence("MGP1", target_domain="InvalidDomain", blind_mode=True)


def test_v052_observability(tmp_path, monkeypatch):
    """Verify v0.5.2 blind genus_id salt separation/stability, named-genus parity, and effective caps."""
    from openmgdb.backends import _is_named_genus
    from openmgdb.telemetry import CACHE_SCHEMA_VERSION

    assert CACHE_SCHEMA_VERSION >= 8
    # Exact parity with open-mgdb-hunt-v2 H6 SQL named-genus predicate
    assert _is_named_genus("Escherichia") is True
    assert _is_named_genus("Methanocaldococcus") is True
    assert _is_named_genus("Candidatus Methanoperedens") is True
    assert _is_named_genus("Enterobacteriaceae") is False
    assert _is_named_genus("Bacillales") is False
    assert _is_named_genus("Type-A") is False
    assert _is_named_genus("unknown") is False
    assert _is_named_genus("unclassified") is False
    assert _is_named_genus("") is False

    monkeypatch.setenv("OPENMGDB_ROOT", str(tmp_path))
    monkeypatch.setenv("OPENMGDB_BLIND_SALT", "unit-test-secret-salt-A")
    db_dir = tmp_path / "db"
    db_dir.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect(str(db_dir / "open_mgdb.duckdb"))
    con.execute("CREATE TABLE metadata (key VARCHAR, value VARCHAR)")
    con.execute("INSERT INTO metadata VALUES ('db_version', 'test-v052')")
    con.execute("""
        CREATE TABLE genomes (
            assembly_accession VARCHAR, domain VARCHAR, organism_name VARCHAR,
            genus VARCHAR, taxid INTEGER, biosample VARCHAR, bioproject VARCHAR,
            host VARCHAR, seq_rel_date VARCHAR, taxonomy VARCHAR
        )
    """)
    con.execute("""
        CREATE TABLE contigs (
            contig_id VARCHAR, assembly_accession VARCHAR, description VARCHAR,
            length INTEGER, gc_content DOUBLE, is_circular BOOLEAN
        )
    """)
    con.execute("""
        CREATE TABLE clusters (
            cluster_id VARCHAR, rep_protein_id VARCHAR, size INTEGER,
            n_genomes INTEGER, n_genera INTEGER, n_domains INTEGER,
            domains VARCHAR, is_cross_domain BOOLEAN, has_pfam BOOLEAN,
            pfam_summary VARCHAR, min_len INTEGER, median_len INTEGER,
            max_len INTEGER, dn_ds DOUBLE, dn_ds_pairs INTEGER,
            mean_seq_id DOUBLE, min_rel_date VARCHAR, max_rel_date VARCHAR
        )
    """)
    con.execute("""
        CREATE TABLE proteins (
            protein_id VARCHAR, refseq_acc VARCHAR, contig_id VARCHAR,
            assembly_accession VARCHAR, gene_index INTEGER, start_pos INTEGER,
            end_pos INTEGER, strand VARCHAR, exon_count INTEGER, length_aa INTEGER,
            product VARCHAR, locus_tag VARCHAR, cluster_id VARCHAR,
            has_pfam BOOLEAN, pfam_summary VARCHAR, aa_seq VARCHAR, has_cds BOOLEAN
        )
    """)
    con.execute("""
        CREATE TABLE pfam_hits (
            cluster_id VARCHAR, pfam_acc VARCHAR, pfam_name VARCHAR,
            pfam_desc VARCHAR, clan VARCHAR, qstart INTEGER, qend INTEGER,
            evalue DOUBLE, bits DOUBLE
        )
    """)
    con.execute("INSERT INTO genomes VALUES ('G1','Archaea','Org1','Methanococcus',1,'','','','2024-01-01','Archaea'),('G2','Archaea','Org2','unclassified',2,'','','','2024-01-01','Archaea'),('G3','Archaea','Org3','Methanococcus',3,'','','','2024-01-01','Archaea')")
    con.execute("INSERT INTO contigs VALUES ('C1','G1','d',5000,0.5,false),('C2','G2','d',5000,0.5,false),('C3','G3','d',5000,0.5,false)")
    con.execute("INSERT INTO clusters VALUES ('MGC0000001','MGP00000001',3,3,2,1,'Archaea',false,false,'',100,120,140,0.2,1,0.7,'2024-01-01','2024-01-01')")
    con.execute("INSERT INTO proteins VALUES ('MGP00000001','WP_1','C1','G1',0,1,300,'+',1,100,'hyp','L1','MGC0000001',false,'',repeat('M', 100),true),('MGP00000002','WP_2','C2','G2',0,1,300,'+',1,100,'hyp','L2','MGC0000001',false,'',repeat('M', 100),true),('MGP00000003','WP_3','C3','G3',0,1,300,'+',1,100,'hyp','L3','MGC0000001',false,'',repeat('M', 100),true)")
    con.close()

    backend_a = OpenMGDBBackend(load_settings())
    exp = backend_a.explore_clusters(min_size=1, limit=500, blind_mode=True)
    assert exp["effective_limit"] == 100
    fam_a = backend_a.get_protein_family("MGC0000001", max_members=500, blind_mode=True)
    assert fam_a["effective_max_members"] == 100
    assert fam_a["n_genera"] == 2
    assert fam_a["n_named_genera"] == 1
    by_pid = {m["protein_id"]: m for m in fam_a["members"]}
    assert by_pid["MGP00000001"]["genus_id"].startswith("GENUS_")
    # Stability across same-genus members + no raw taxonomy leakage in blind mode
    assert by_pid["MGP00000001"]["genus_id"] == by_pid["MGP00000003"]["genus_id"]
    assert by_pid["MGP00000001"]["genus_id"] != by_pid["MGP00000002"]["genus_id"]
    assert "Methanococcus" not in json.dumps(fam_a)
    assert "organism_name" not in by_pid["MGP00000001"]
    assert by_pid["MGP00000001"]["has_named_genus"] is True
    assert by_pid["MGP00000002"]["has_named_genus"] is False
    nh = backend_a.get_genomic_neighborhood("MGP00000001", window_genes=999, blind_mode=True)
    assert nh["effective_window_genes"] == 30

    # Salt separation: different OPENMGDB_BLIND_SALT must rotate genus_id
    monkeypatch.setenv("OPENMGDB_BLIND_SALT", "unit-test-secret-salt-B")
    backend_b = OpenMGDBBackend(load_settings())
    fam_b = backend_b.get_protein_family("MGC0000001", max_members=500, blind_mode=True)
    by_pid_b = {m["protein_id"]: m for m in fam_b["members"]}
    assert by_pid_b["MGP00000001"]["genus_id"] != by_pid["MGP00000001"]["genus_id"]
