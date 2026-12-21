from __future__ import annotations

import datetime
import hashlib
import json
import sqlite3
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional


@dataclass
class RunSpec:
    run_id: str
    model: str = "unknown"
    eval_name: str = "ad-hoc"
    budget_max_calls: int = 0          # 0 = unlimited
    budget_max_compute_ms: int = 0     # 0 = unlimited
    blind_mode: bool = False


class BudgetExceededError(Exception):
    def __init__(self, reason: str, details: dict[str, Any]):
        super().__init__(reason)
        self.reason = reason
        self.details = details


def canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def make_cache_key(db_version: str, tool_name: str, args: dict[str, Any], blind_mode: bool) -> str:
    payload = canonical_json({
        "v": db_version,
        "t": tool_name,
        "a": args,
        "b": bool(blind_mode),
    })
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


class TelemetryCacheStore:
    """Thread-safe SQLite WAL store for deterministic tool caching, call telemetry, and hard budgets."""

    def __init__(self, sqlite_path: Path):
        self.path = sqlite_path
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._lock = threading.Lock()
        self._init_schema()

    def _connect(self) -> sqlite3.Connection:
        con = sqlite3.connect(str(self.path), timeout=30.0, check_same_thread=False)
        con.row_factory = sqlite3.Row
        con.execute("PRAGMA journal_mode=WAL;")
        con.execute("PRAGMA synchronous=NORMAL;")
        con.execute("PRAGMA busy_timeout=30000;")
        return con

    def _init_schema(self) -> None:
        with self._lock, self._connect() as con:
            con.executescript(
                """
                CREATE TABLE IF NOT EXISTS eval_runs (
                    run_id TEXT PRIMARY KEY,
                    model TEXT NOT NULL,
                    eval_name TEXT NOT NULL,
                    budget_max_calls INTEGER NOT NULL DEFAULT 0,
                    budget_max_compute_ms INTEGER NOT NULL DEFAULT 0,
                    blind_mode INTEGER NOT NULL DEFAULT 0,
                    created_at_utc TEXT NOT NULL,
                    metadata_json TEXT NOT NULL DEFAULT '{}'
                );

                CREATE TABLE IF NOT EXISTS cache (
                    cache_key TEXT PRIMARY KEY,
                    db_version TEXT NOT NULL,
                    tool_name TEXT NOT NULL,
                    args_json TEXT NOT NULL,
                    response_json TEXT NOT NULL,
                    original_backend_ms REAL NOT NULL,
                    created_at_utc TEXT NOT NULL,
                    hit_count INTEGER NOT NULL DEFAULT 0
                );
                CREATE INDEX IF NOT EXISTS idx_cache_tool ON cache(tool_name);

                CREATE TABLE IF NOT EXISTS tool_calls (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    run_id TEXT NOT NULL,
                    model TEXT NOT NULL,
                    timestamp_utc TEXT NOT NULL,
                    tool_name TEXT NOT NULL,
                    args_hash TEXT NOT NULL,
                    args_json TEXT NOT NULL,
                    cache_hit INTEGER NOT NULL,
                    backend_ms REAL NOT NULL,
                    served_ms REAL NOT NULL,
                    billed_compute_ms REAL NOT NULL,
                    result_bytes INTEGER NOT NULL,
                    result_count INTEGER NOT NULL,
                    status TEXT NOT NULL,
                    error_code TEXT,
                    calls_used INTEGER NOT NULL,
                    compute_ms_used REAL NOT NULL
                );
                CREATE INDEX IF NOT EXISTS idx_calls_run ON tool_calls(run_id);
                CREATE INDEX IF NOT EXISTS idx_calls_tool ON tool_calls(tool_name);
                """
            )

    def ensure_run(self, spec: RunSpec, metadata: Optional[dict[str, Any]] = None) -> dict[str, Any]:
        now = datetime.datetime.now(datetime.timezone.utc).isoformat()
        with self._lock, self._connect() as con:
            row = con.execute("SELECT * FROM eval_runs WHERE run_id = ?", (spec.run_id,)).fetchone()
            if row is None:
                con.execute(
                    """
                    INSERT INTO eval_runs
                    (run_id, model, eval_name, budget_max_calls, budget_max_compute_ms, blind_mode, created_at_utc, metadata_json)
                    VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        spec.run_id,
                        spec.model,
                        spec.eval_name,
                        int(spec.budget_max_calls),
                        int(spec.budget_max_compute_ms),
                        1 if spec.blind_mode else 0,
                        now,
                        json.dumps(metadata or {}),
                    ),
                )
                row = con.execute("SELECT * FROM eval_runs WHERE run_id = ?", (spec.run_id,)).fetchone()
            return dict(row)

    def get_run_usage(self, run_id: str) -> tuple[int, float]:
        with self._lock, self._connect() as con:
            row = con.execute(
                """
                SELECT
                    COUNT(*) AS calls_used,
                    COALESCE(SUM(billed_compute_ms), 0.0) AS compute_ms_used
                FROM tool_calls
                WHERE run_id = ? AND status = 'ok' AND tool_name != 'get_run_budget'
                """,
                (run_id,),
            ).fetchone()
            return int(row["calls_used"]), float(row["compute_ms_used"])

    def check_budget(self, run_row: dict[str, Any]) -> dict[str, Any]:
        run_id = run_row["run_id"]
        max_calls = int(run_row["budget_max_calls"])
        max_compute = float(run_row["budget_max_compute_ms"])
        calls_used, compute_used = self.get_run_usage(run_id)

        if max_calls > 0 and calls_used >= max_calls:
            raise BudgetExceededError(
                f"Call budget exhausted for run '{run_id}' ({calls_used}/{max_calls} calls used).",
                {
                    "error_code": "BUDGET_EXHAUSTED_CALLS",
                    "run_id": run_id,
                    "calls_used": calls_used,
                    "budget_max_calls": max_calls,
                    "compute_ms_used": round(compute_used, 2),
                    "budget_max_compute_ms": max_compute,
                },
            )
        if max_compute > 0 and compute_used >= max_compute:
            raise BudgetExceededError(
                f"Compute budget exhausted for run '{run_id}' ({compute_used:.1f}/{max_compute:.1f} ms used).",
                {
                    "error_code": "BUDGET_EXHAUSTED_COMPUTE",
                    "run_id": run_id,
                    "calls_used": calls_used,
                    "budget_max_calls": max_calls,
                    "compute_ms_used": round(compute_used, 2),
                    "budget_max_compute_ms": max_compute,
                },
            )
        return {
            "calls_used": calls_used,
            "calls_remaining": (max_calls - calls_used) if max_calls > 0 else None,
            "compute_ms_used": round(compute_used, 2),
            "compute_ms_remaining": round(max(0.0, max_compute - compute_used), 2) if max_compute > 0 else None,
            "budget_max_calls": max_calls,
            "budget_max_compute_ms": max_compute,
        }

    def cache_get(self, cache_key: str) -> Optional[tuple[dict[str, Any], float]]:
        with self._lock, self._connect() as con:
            row = con.execute(
                "SELECT response_json, original_backend_ms FROM cache WHERE cache_key = ?",
                (cache_key,),
            ).fetchone()
            if row is None:
                return None
            con.execute("UPDATE cache SET hit_count = hit_count + 1 WHERE cache_key = ?", (cache_key,))
            return json.loads(row["response_json"]), float(row["original_backend_ms"])

    def cache_put(
        self,
        cache_key: str,
        db_version: str,
        tool_name: str,
        args: dict[str, Any],
        response: dict[str, Any],
        backend_ms: float,
    ) -> None:
        now = datetime.datetime.now(datetime.timezone.utc).isoformat()
        with self._lock, self._connect() as con:
            con.execute(
                """
                INSERT OR REPLACE INTO cache
                (cache_key, db_version, tool_name, args_json, response_json, original_backend_ms, created_at_utc, hit_count)
                VALUES (?, ?, ?, ?, ?, ?, ?, COALESCE((SELECT hit_count FROM cache WHERE cache_key = ?), 0))
                """,
                (
                    cache_key,
                    db_version,
                    tool_name,
                    canonical_json(args),
                    json.dumps(response, ensure_ascii=True),
                    float(backend_ms),
                    now,
                    cache_key,
                ),
            )

    def log_call(
        self,
        *,
        run_id: str,
        model: str,
        tool_name: str,
        args_hash: str,
        args: dict[str, Any],
        cache_hit: bool,
        backend_ms: float,
        served_ms: float,
        billed_compute_ms: float,
        result_bytes: int,
        result_count: int,
        status: str,
        error_code: Optional[str] = None,
    ) -> tuple[int, float]:
        now = datetime.datetime.now(datetime.timezone.utc).isoformat()
        with self._lock, self._connect() as con:
            row = con.execute(
                """
                SELECT COUNT(*) AS c, COALESCE(SUM(billed_compute_ms), 0.0) AS ms
                FROM tool_calls
                WHERE run_id = ? AND status = 'ok' AND tool_name != 'get_run_budget'
                """,
                (run_id,),
            ).fetchone()
            calls_used = int(row["c"]) + (1 if status == "ok" and tool_name != "get_run_budget" else 0)
            compute_used = float(row["ms"]) + (billed_compute_ms if status == "ok" and tool_name != "get_run_budget" else 0.0)
            con.execute(
                """
                INSERT INTO tool_calls
                (run_id, model, timestamp_utc, tool_name, args_hash, args_json, cache_hit,
                 backend_ms, served_ms, billed_compute_ms, result_bytes, result_count,
                 status, error_code, calls_used, compute_ms_used)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    run_id, model, now, tool_name, args_hash, canonical_json(args),
                    1 if cache_hit else 0, round(backend_ms, 3), round(served_ms, 3),
                    round(billed_compute_ms, 3), int(result_bytes), int(result_count),
                    status, error_code, calls_used, round(compute_used, 3),
                ),
            )
            return calls_used, compute_used

    def get_run_summary(self, run_id: str) -> Optional[dict[str, Any]]:
        with self._lock, self._connect() as con:
            run = con.execute("SELECT * FROM eval_runs WHERE run_id = ?", (run_id,)).fetchone()
            if run is None:
                return None
            totals = con.execute(
                """
                SELECT
                    COUNT(*) AS total_logged_calls,
                    SUM(CASE WHEN status='ok' AND tool_name != 'get_run_budget' THEN 1 ELSE 0 END) AS billed_calls,
                    SUM(CASE WHEN cache_hit=1 THEN 1 ELSE 0 END) AS cache_hits,
                    SUM(CASE WHEN status!='ok' THEN 1 ELSE 0 END) AS errors,
                    COALESCE(SUM(backend_ms), 0.0) AS total_backend_ms,
                    COALESCE(SUM(served_ms), 0.0) AS total_served_ms,
                    COALESCE(SUM(CASE WHEN status='ok' AND tool_name != 'get_run_budget' THEN billed_compute_ms ELSE 0.0 END), 0.0) AS billed_compute_ms,
                    COALESCE(SUM(result_bytes), 0) AS total_result_bytes,
                    MIN(timestamp_utc) AS first_call_utc,
                    MAX(timestamp_utc) AS last_call_utc
                FROM tool_calls
                WHERE run_id = ?
                """,
                (run_id,),
            ).fetchone()
            by_tool = [
                dict(r)
                for r in con.execute(
                    """
                    SELECT
                        tool_name,
                        COUNT(*) AS calls,
                        SUM(cache_hit) AS cache_hits,
                        ROUND(AVG(served_ms), 2) AS avg_served_ms,
                        ROUND(SUM(billed_compute_ms), 2) AS total_billed_compute_ms,
                        SUM(result_bytes) AS total_bytes,
                        SUM(CASE WHEN status!='ok' THEN 1 ELSE 0 END) AS errors
                    FROM tool_calls
                    WHERE run_id = ?
                    GROUP BY tool_name
                    ORDER BY calls DESC
                    """,
                    (run_id,),
                ).fetchall()
            ]
            run_d = dict(run)
            tot_d = dict(totals)
            bc = int(tot_d["billed_calls"] or 0)
            bm = float(tot_d["billed_compute_ms"] or 0.0)
            max_c = int(run_d["budget_max_calls"])
            max_m = float(run_d["budget_max_compute_ms"])
            return {
                "run": run_d,
                "totals": tot_d,
                "budget": {
                    "max_calls": max_c,
                    "calls_used": bc,
                    "calls_remaining": (max_c - bc) if max_c > 0 else None,
                    "max_compute_ms": max_m,
                    "compute_ms_used": round(bm, 2),
                    "compute_ms_remaining": round(max(0.0, max_m - bm), 2) if max_m > 0 else None,
                },
                "by_tool": by_tool,
            }

    def export_run_calls(self, run_id: str) -> list[dict[str, Any]]:
        with self._lock, self._connect() as con:
            rows = con.execute(
                "SELECT * FROM tool_calls WHERE run_id = ? ORDER BY id ASC",
                (run_id,),
            ).fetchall()
            return [dict(r) for r in rows]

    def get_global_stats(self) -> dict[str, Any]:
        with self._lock, self._connect() as con:
            cache_s = dict(con.execute(
                """
                SELECT
                    COUNT(*) AS entries,
                    COALESCE(SUM(hit_count), 0) AS total_hits,
                    COALESCE(SUM(LENGTH(response_json)), 0) AS payload_bytes
                FROM cache
                """
            ).fetchone())
            calls_s = dict(con.execute(
                """
                SELECT
                    COUNT(*) AS total_calls,
                    COALESCE(SUM(cache_hit), 0) AS total_cache_hits,
                    COALESCE(SUM(backend_ms), 0.0) AS total_backend_ms,
                    COALESCE(SUM(served_ms), 0.0) AS total_served_ms,
                    COALESCE(SUM(billed_compute_ms), 0.0) AS total_billed_compute_ms
                FROM tool_calls
                """
            ).fetchone())
            runs = [
                dict(r)
                for r in con.execute(
                    """
                    SELECT r.run_id, r.model, r.eval_name, r.budget_max_calls, r.budget_max_compute_ms,
                           r.blind_mode, r.created_at_utc,
                           COUNT(c.id) AS calls,
                           COALESCE(SUM(c.cache_hit), 0) AS cache_hits,
                           ROUND(COALESCE(SUM(c.billed_compute_ms), 0.0), 1) AS billed_compute_ms
                    FROM eval_runs r
                    LEFT JOIN tool_calls c ON r.run_id = c.run_id AND c.status = 'ok' AND c.tool_name != 'get_run_budget'
                    GROUP BY r.run_id
                    ORDER BY r.created_at_utc DESC
                    LIMIT 50
                    """
                ).fetchall()
            ]
            cache_by_tool = [
                dict(r)
                for r in con.execute(
                    """
                    SELECT tool_name, COUNT(*) AS entries, SUM(hit_count) AS hits,
                           ROUND(AVG(original_backend_ms), 1) AS avg_backend_ms
                    FROM cache
                    GROUP BY tool_name
                    ORDER BY entries DESC
                    """
                ).fetchall()
            ]
            return {
                "cache": cache_s,
                "cache_by_tool": cache_by_tool,
                "calls": calls_s,
                "recent_runs": runs,
            }
