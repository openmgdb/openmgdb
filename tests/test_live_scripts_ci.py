"""Run all 3 live integration scripts verbatim over real Uvicorn Streamable HTTP in CI."""
from __future__ import annotations

import asyncio
import importlib.util
import json
import socket
import threading
import time
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

import duckdb
import httpx
import uvicorn

from conftest import build_populated_core
from openmgdb.server import build_http_app
from test_mcp_tiers_live_mocked import _make_upstream_router, _patched_httpx_client


SCRIPTS_DIR = Path(__file__).resolve().parent.parent / "scripts"


def _load_script(name: str):
    path = SCRIPTS_DIR / name
    spec = importlib.util.spec_from_file_location(f"openmgdb_script_{path.stem}", path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("127.0.0.1", 0))
        return int(sock.getsockname()[1])


@contextmanager
def _running_uvicorn(app):
    port = _free_port()
    config = uvicorn.Config(app, host="127.0.0.1", port=port, log_level="error")
    server = uvicorn.Server(config)
    server.install_signal_handlers = lambda: None  # type: ignore[method-assign]
    thread = threading.Thread(target=server.run, daemon=True)
    thread.start()
    base_url = f"http://127.0.0.1:{port}"
    deadline = time.monotonic() + 10.0
    while time.monotonic() < deadline:
        if server.started:
            try:
                r = httpx.get(f"{base_url}/health", timeout=1.0)
                if r.status_code == 200:
                    break
            except Exception:
                pass
        time.sleep(0.05)
    else:
        server.should_exit = True
        thread.join(timeout=3.0)
        raise RuntimeError("Uvicorn test server failed to start within 10s.")
    try:
        yield base_url
    finally:
        server.should_exit = True
        thread.join(timeout=5.0)


def test_script_mcp_http_standard_and_strict_mode(tmp_path: Path, monkeypatch):
    mod = _load_script("test_mcp_http.py")

    # 1) Standard ad-hoc mode (strict_eval_only=False)
    monkeypatch.delenv("OPENMGDB_API_KEY", raising=False)
    monkeypatch.delenv("OPENMGDB_ADMIN_TOKEN", raising=False)
    s_std = build_populated_core(tmp_path / "std")
    app_std, _, _, _ = build_http_app(host="127.0.0.1", settings=s_std)
    with _running_uvicorn(app_std) as base_url:
        asyncio.run(mod.main(base_url))

    # 2) Strict eval mode (strict_eval_only=True + Bearer API key + Admin token + auto POST /runs + POST /runs/{id}/close)
    monkeypatch.setenv("OPENMGDB_API_KEY", "ci-api-key")
    monkeypatch.setenv("OPENMGDB_ADMIN_TOKEN", "ci-admin-tok")
    s_strict = build_populated_core(
        tmp_path / "strict",
        api_key="ci-api-key",
        admin_token="ci-admin-tok",
        strict_eval_only=True,
        blind_salt="ci-custom-salt",
    )
    app_strict, _, _, store = build_http_app(host="127.0.0.1", settings=s_strict)
    with _running_uvicorn(app_strict) as base_url:
        asyncio.run(mod.main(base_url))

    # Confirm strict runs were properly registered and closed on teardown
    runs = store.get_global_stats()["recent_runs"]
    assert len(runs) == 2
    for r in runs:
        full = store.get_run(r["run_id"])
        assert full and int(full["locked"]) == 1 and (full["closed_at"] or "").strip()


def test_script_tiered_coverage_and_openmgdb_verbatim(tmp_path: Path, monkeypatch):
    monkeypatch.setenv("OPENMGDB_API_KEY", "ci-api-key")
    monkeypatch.setenv("OPENMGDB_ADMIN_TOKEN", "ci-admin-tok")
    s = build_populated_core(
        tmp_path / "full",
        api_key="ci-api-key",
        admin_token="ci-admin-tok",
        strict_eval_only=True,
        blind_salt="ci-custom-salt",
    )

    # Satisfy test_openmgdb.py's Eukaryota snapshot scale assertions on our synthetic DB
    con = duckdb.connect(str(s.duckdb_path))
    stats = json.loads(con.execute("SELECT value FROM metadata WHERE key = 'stats_json'").fetchone()[0])
    stats["by_domain"]["Eukaryota"]["genomes"] = 211
    con.execute("UPDATE metadata SET value = ? WHERE key = 'stats_json'", [json.dumps(stats)])
    con.execute("UPDATE clusters SET size = 5 WHERE cluster_id = 'MGC0000001'")
    con.close()

    base_router, _ = _make_upstream_router()
    big_logan_fasta = "".join(
        f">contig_{i}\nATGCGATCGATCGATCGATCGATCGATCGATCGATCGATC\n" for i in range(1, 1005)
    ).encode("utf-8")

    def router(req: httpx.Request) -> httpx.Response:
        if req.url.host == "logan-pub.s3.amazonaws.com" and "SRR19140257" in req.url.path:
            if req.method == "HEAD":
                return httpx.Response(200, headers={"content-length": str(len(big_logan_fasta))}, request=req)
            return httpx.Response(200, content=big_logan_fasta, request=req)
        return base_router(req)

    app, _, _, _ = build_http_app(host="127.0.0.1", settings=s)
    mod_tiered = _load_script("test_tiered_coverage.py")
    mod_full = _load_script("test_openmgdb.py")

    with (
        patch("openmgdb.proxies.httpx.Client", side_effect=_patched_httpx_client(router)),
        patch("openmgdb.proxies.time.sleep", return_value=None),
        _running_uvicorn(app) as base_url,
    ):
        asyncio.run(mod_tiered.main(base_url))
        asyncio.run(mod_full.main(base_url))
