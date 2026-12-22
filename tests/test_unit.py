"""Offline unit and security tests for openmgdb (no R2 download or internet access required)."""
from __future__ import annotations

import datetime
import sqlite3
from pathlib import Path
from unittest.mock import patch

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
from openmgdb.proxies import UPSTREAM_HOSTS, LiveProxyClient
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

    assert validate_aa_sequence(">hdr\nACDEFGHIKLMNPQR*") == "ACDEFGHIKLMNPQR"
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

    # /health works without local Core snapshot and without Bearer auth
    r = client.get("/health")
    assert r.status_code == 200
    body = r.json()
    assert body["status"] == "ok"
    assert body["version"] == __version__
    assert body["local_core_ready"] is False
    assert body["admin_token_configured"] is True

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
    assert tok and verify_token(tok, row["run_token_hash"])
    assert not verify_token("wrong-token", row["run_token_hash"])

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
    with pytest.raises(BudgetExceededError):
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

    # Cache TTL expiry + clear_cache
    store.cache_put(ck, "v1", "lookup_uniprot", {"query": "P0A799"}, {"ok": True}, 50.0)
    assert store.cache_get(ck, max_age_s=3600) is not None
    # Backdate cache entry to test TTL expiry
    con = sqlite3.connect(str(tmp_path / "db/telemetry.sqlite"))
    con.execute("UPDATE cache SET created_at_utc = ? WHERE cache_key = ?", (past, ck))
    con.commit()
    con.close()
    assert store.cache_get(ck, max_age_s=10) is None
    assert store.cache_get(ck, max_age_s=0) is not None
    assert store.clear_cache("lookup_uniprot") == 1
    assert store.cache_get(ck) is None


def test_proxy_allowlist_and_ena_quote_guard(tmp_path: Path):
    assert "rcsb" in UPSTREAM_HOSTS
    assert "alphafold" in UPSTREAM_HOSTS
    client = LiveProxyClient(root=tmp_path, tmp_dir=tmp_path / "tmp")
    assert __version__ in client._ua
    with pytest.raises(ValueError, match="quotes"):
        client.search_ena_sra('PRJ"foo')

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


def test_mcp_endpoint_dns_rebinding_guard(tmp_path: Path):
    s = _make_settings(tmp_path)
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=s)
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        # Invalid Host on /mcp must be rejected by MCP TransportSecurityMiddleware (421)
        r_bad_host = client.post(
            "/mcp",
            headers={"Host": "evil.example.com:8765", "Content-Type": "application/json"},
            json={"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {}},
        )
        assert r_bad_host.status_code == 421

        # Invalid Origin on /mcp must be rejected (403)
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
    import json
    from types import SimpleNamespace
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
    cmd_clear_cache(SimpleNamespace(tool="lookup_uniprot"))
    out2 = json.loads(capsys.readouterr().out)
    assert out2["cleared_entries"] == 1


def test_backend_unbuilt_error_message(tmp_path: Path):
    backend = OpenMGDBBackend(_make_settings(tmp_path))
    assert backend.db_version == "open-mgdb-unbuilt"
    with pytest.raises(RuntimeError, match="Local Core snapshot not found"):
        backend.explore_clusters(limit=1)
