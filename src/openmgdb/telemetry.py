from __future__ import annotations

import datetime
import hashlib
import hmac
import json
import secrets
import sqlite3
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional


CACHE_SCHEMA_VERSION = 8


@dataclass
class RunSpec:
    run_id: str
    model: str = "unknown"
    eval_name: str = "ad-hoc"
    eval_mode: str = "full-coverage"
    budget_max_calls: int = 0          # 0 = unlimited
    budget_max_compute_ms: int = 0     # 0 = unlimited
    blind_mode: bool = False
    locked: bool = False
    db_version: str = ""
    strict_eval_only: bool = False
    custom_blind_salt: bool = False
    admin_token_configured: bool = False
    blind_salt_fp: str = ""
    expires_at: str = ""


class BudgetExceededError(Exception):
    def __init__(self, reason: str, details: dict[str, Any]):
        super().__init__(reason)
        self.reason = reason
        self.details = details


class RunClosedError(RuntimeError):
    """Raised when attempting to call a tool on a closed run."""


class RunExpiredError(RuntimeError):
    """Raised when attempting to call a tool on an expired run."""


class RunAlreadyLockedError(Exception):
    pass


def canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def hash_token(raw_token: str) -> str:
    return hashlib.sha256(raw_token.encode("utf-8")).hexdigest()


def verify_token(raw_token: str, stored_hash: str, *, require_token: bool = False) -> bool:
    if not stored_hash:
        return not require_token
    if not raw_token:
        return False
    return hmac.compare_digest(hash_token(raw_token), stored_hash)


def make_cache_key(
    db_version: str,
    tool_name: str,
    args: dict[str, Any],
    blind_mode: bool,
    blind_salt_fp: str = "",
) -> str:
    payload = canonical_json({
        "s": CACHE_SCHEMA_VERSION,
        "v": db_version,
        "t": tool_name,
        "a": args,
        "b": bool(blind_mode),
        "sf": blind_salt_fp if blind_mode else "",
    })
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


class TelemetryCacheStore:
    """Thread-safe SQLite WAL store for deterministic tool caching, call telemetry, and atomic hard budgets."""

    def __init__(
        self,
        sqlite_path: Path,
        *,
        recover_pending: bool = False,
        max_cache_bytes: int = 0,
    ):
        self.path = sqlite_path
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.max_cache_bytes = max(0, int(max_cache_bytes))
        self._lock = threading.Lock()
        self._init_schema(recover_pending=recover_pending)

    def _connect(self) -> sqlite3.Connection:
        con = sqlite3.connect(str(self.path), timeout=30.0, check_same_thread=False, isolation_level=None)
        con.row_factory = sqlite3.Row
        con.execute("PRAGMA journal_mode=WAL;")
        con.execute("PRAGMA synchronous=NORMAL;")
        con.execute("PRAGMA busy_timeout=30000;")
        return con

    def _ensure_column(self, con: sqlite3.Connection, table: str, col: str, ddl: str) -> None:
        existing = {r["name"] for r in con.execute(f"PRAGMA table_info({table})").fetchall()}
        if col not in existing:
            con.execute(f"ALTER TABLE {table} ADD COLUMN {col} {ddl}")

    def _init_schema(self, *, recover_pending: bool = False) -> None:
        with self._lock:
            con = self._connect()
            try:
                con.executescript(
                    """
                    CREATE TABLE IF NOT EXISTS eval_runs (
                        run_id TEXT PRIMARY KEY,
                        model TEXT NOT NULL,
                        eval_name TEXT NOT NULL,
                        eval_mode TEXT NOT NULL DEFAULT 'full-coverage',
                        budget_max_calls INTEGER NOT NULL DEFAULT 0,
                        budget_max_compute_ms INTEGER NOT NULL DEFAULT 0,
                        blind_mode INTEGER NOT NULL DEFAULT 0,
                        locked INTEGER NOT NULL DEFAULT 0,
                        run_token_hash TEXT NOT NULL DEFAULT '',
                        db_version TEXT NOT NULL DEFAULT '',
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
                        cache_key TEXT NOT NULL DEFAULT '',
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
                        compute_ms_used REAL NOT NULL,
                        db_version TEXT NOT NULL DEFAULT '',
                        eval_mode TEXT NOT NULL DEFAULT '',
                        blind_mode INTEGER NOT NULL DEFAULT 0
                    );
                    CREATE INDEX IF NOT EXISTS idx_calls_run ON tool_calls(run_id);
                    CREATE INDEX IF NOT EXISTS idx_calls_tool ON tool_calls(tool_name);
                    """
                )
                # Idempotent migrations for pre-existing databases
                self._ensure_column(con, "eval_runs", "eval_mode", "TEXT NOT NULL DEFAULT 'full-coverage'")
                self._ensure_column(con, "eval_runs", "locked", "INTEGER NOT NULL DEFAULT 0")
                self._ensure_column(con, "eval_runs", "run_token_hash", "TEXT NOT NULL DEFAULT ''")
                self._ensure_column(con, "eval_runs", "db_version", "TEXT NOT NULL DEFAULT ''")
                self._ensure_column(con, "eval_runs", "closed_at", "TEXT NOT NULL DEFAULT ''")
                self._ensure_column(con, "eval_runs", "strict_eval_only", "INTEGER NOT NULL DEFAULT 0")
                self._ensure_column(con, "eval_runs", "custom_blind_salt", "INTEGER NOT NULL DEFAULT 0")
                self._ensure_column(con, "eval_runs", "admin_token_configured", "INTEGER NOT NULL DEFAULT 0")
                self._ensure_column(con, "eval_runs", "blind_salt_fp", "TEXT NOT NULL DEFAULT ''")
                self._ensure_column(con, "eval_runs", "expires_at", "TEXT NOT NULL DEFAULT ''")
                self._ensure_column(con, "tool_calls", "cache_key", "TEXT NOT NULL DEFAULT ''")
                self._ensure_column(con, "tool_calls", "db_version", "TEXT NOT NULL DEFAULT ''")
                self._ensure_column(con, "tool_calls", "eval_mode", "TEXT NOT NULL DEFAULT ''")
                self._ensure_column(con, "tool_calls", "blind_mode", "INTEGER NOT NULL DEFAULT 0")
                self._ensure_column(con, "cache", "payload_bytes", "INTEGER NOT NULL DEFAULT 0")
                self._ensure_column(con, "cache", "last_accessed_utc", "TEXT NOT NULL DEFAULT ''")
                con.execute(
                    "UPDATE cache SET payload_bytes = LENGTH(CAST(response_json AS BLOB)) WHERE payload_bytes = 0"
                )
                con.execute(
                    "UPDATE cache SET last_accessed_utc = created_at_utc WHERE last_accessed_utc = ''"
                )
                con.execute("CREATE INDEX IF NOT EXISTS idx_cache_lru ON cache(last_accessed_utc)")
                # Only release stale pending slots on explicit server startup, never on CLI/secondary store reads
                if recover_pending:
                    con.execute("UPDATE tool_calls SET status = 'aborted', error_code = 'SERVER_RESTART' WHERE status = 'pending'")
            finally:
                con.close()

    def get_run(self, run_id: str) -> Optional[dict[str, Any]]:
        with self._lock:
            con = self._connect()
            try:
                row = con.execute("SELECT * FROM eval_runs WHERE run_id = ?", (run_id,)).fetchone()
                return dict(row) if row is not None else None
            finally:
                con.close()


    def close_run(self, run_id: str) -> Optional[dict[str, Any]]:
        """Permanently close a run so its token can no longer execute tool calls."""
        now = datetime.datetime.now(datetime.timezone.utc).isoformat()
        with self._lock:
            con = self._connect()
            try:
                con.execute("BEGIN IMMEDIATE")
                row = con.execute("SELECT * FROM eval_runs WHERE run_id = ?", (run_id,)).fetchone()
                if row is None:
                    con.execute("ROLLBACK")
                    return None
                if not (row["closed_at"] or "").strip():
                    con.execute("UPDATE eval_runs SET closed_at = ? WHERE run_id = ?", (now, run_id))
                updated = con.execute("SELECT * FROM eval_runs WHERE run_id = ?", (run_id,)).fetchone()
                con.execute("COMMIT")
                return dict(updated) if updated is not None else None
            except Exception:
                con.execute("ROLLBACK")
                raise
            finally:
                con.close()

    def create_run(
        self,
        spec: RunSpec,
        metadata: Optional[dict[str, Any]] = None,
        issue_token: bool = False,
    ) -> tuple[dict[str, Any], Optional[str]]:
        """Register a run explicitly. Refuses to overwrite an existing locked run."""
        now = datetime.datetime.now(datetime.timezone.utc).isoformat()
        raw_token = secrets.token_hex(24) if issue_token else None
        tok_hash = hash_token(raw_token) if raw_token else ""
        with self._lock:
            con = self._connect()
            try:
                con.execute("BEGIN IMMEDIATE")
                existing = con.execute("SELECT * FROM eval_runs WHERE run_id = ?", (spec.run_id,)).fetchone()
                if existing is not None:
                    con.execute("ROLLBACK")
                    if int(existing["locked"] or 0):
                        raise RunAlreadyLockedError(f"Run '{spec.run_id}' already exists and is locked.")
                    return dict(existing), None
                con.execute(
                    """
                    INSERT INTO eval_runs
                    (run_id, model, eval_name, eval_mode, budget_max_calls, budget_max_compute_ms,
                     blind_mode, locked, run_token_hash, db_version, closed_at,
                     strict_eval_only, custom_blind_salt, admin_token_configured,
                     blind_salt_fp, expires_at, created_at_utc, metadata_json)
                    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, '', ?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        spec.run_id,
                        spec.model,
                        spec.eval_name,
                        spec.eval_mode,
                        int(spec.budget_max_calls),
                        int(spec.budget_max_compute_ms),
                        1 if spec.blind_mode else 0,
                        1 if spec.locked else 0,
                        tok_hash,
                        spec.db_version,
                        1 if spec.strict_eval_only else 0,
                        1 if spec.custom_blind_salt else 0,
                        1 if spec.admin_token_configured else 0,
                        spec.blind_salt_fp,
                        spec.expires_at,
                        now,
                        json.dumps(metadata or {}, sort_keys=True),
                    ),
                )
                row = con.execute("SELECT * FROM eval_runs WHERE run_id = ?", (spec.run_id,)).fetchone()
                con.execute("COMMIT")
                return dict(row), raw_token
            except Exception:
                try:
                    con.execute("ROLLBACK")
                except Exception:
                    pass
                raise
            finally:
                con.close()

    def ensure_run(self, spec: RunSpec, metadata: Optional[dict[str, Any]] = None) -> dict[str, Any]:
        """Return existing run (preserving locked policy) or create an unlocked ad-hoc run."""
        now = datetime.datetime.now(datetime.timezone.utc).isoformat()
        with self._lock:
            con = self._connect()
            try:
                con.execute("BEGIN IMMEDIATE")
                row = con.execute("SELECT * FROM eval_runs WHERE run_id = ?", (spec.run_id,)).fetchone()
                if row is None:
                    con.execute(
                        """
                        INSERT INTO eval_runs
                        (run_id, model, eval_name, eval_mode, budget_max_calls, budget_max_compute_ms,
                         blind_mode, locked, run_token_hash, db_version, created_at_utc, metadata_json)
                        VALUES (?, ?, ?, ?, ?, ?, ?, ?, '', ?, ?, ?)
                        """,
                        (
                            spec.run_id,
                            spec.model,
                            spec.eval_name,
                            spec.eval_mode,
                            int(spec.budget_max_calls),
                            int(spec.budget_max_compute_ms),
                            1 if spec.blind_mode else 0,
                            1 if spec.locked else 0,
                            spec.db_version,
                            now,
                            json.dumps(metadata or {}, sort_keys=True),
                        ),
                    )
                    row = con.execute("SELECT * FROM eval_runs WHERE run_id = ?", (spec.run_id,)).fetchone()
                con.execute("COMMIT")
                return dict(row)
            except Exception:
                try:
                    con.execute("ROLLBACK")
                except Exception:
                    pass
                raise
            finally:
                con.close()

    def get_run_error_count(self, run_id: str) -> int:
        with self._lock:
            con = self._connect()
            try:
                row = con.execute(
                    "SELECT COUNT(*) FROM tool_calls WHERE run_id = ? AND status IN ('error', 'blocked') "
                    "AND COALESCE(error_code, '') NOT IN ('RUN_TOKEN_INVALID', 'RUN_NOT_REGISTERED', 'RUN_CLOSED', 'RUN_EXPIRED')",
                    (run_id,),
                ).fetchone()
                return int(row[0] or 0) if row else 0
            finally:
                con.close()

    def get_run_usage(self, run_id: str) -> tuple[int, float]:
        with self._lock:
            con = self._connect()
            try:
                row = con.execute(
                    """
                    SELECT
                        COUNT(*) AS calls_used,
                        COALESCE(SUM(billed_compute_ms), 0.0) AS compute_ms_used
                    FROM tool_calls
                    WHERE run_id = ? AND status IN ('ok', 'pending') AND tool_name != 'get_run_budget'
                    """,
                    (run_id,),
                ).fetchone()
                return int(row["calls_used"]), float(row["compute_ms_used"])
            finally:
                con.close()

    def reserve_call(
        self,
        *,
        run_row: dict[str, Any],
        tool_name: str,
        cache_key: str,
        args: dict[str, Any],
        db_version: str,
        eval_mode: str,
        blind_mode: bool,
        billable: bool,
    ) -> int:
        """Atomically verify budgets and reserve a call slot inside a single BEGIN IMMEDIATE transaction."""
        run_id = run_row["run_id"]
        model = run_row["model"]
        max_calls = int(run_row["budget_max_calls"] or 0)
        max_compute = float(run_row["budget_max_compute_ms"] or 0)
        locked = bool(run_row.get("locked"))
        now = datetime.datetime.now(datetime.timezone.utc).isoformat()
        args_str = canonical_json(args)
        args_hash = cache_key[:16]

        with self._lock:
            con = self._connect()
            try:
                con.execute("BEGIN IMMEDIATE")
                rchk = con.execute("SELECT closed_at, expires_at FROM eval_runs WHERE run_id = ?", (run_id,)).fetchone()
                if rchk is not None and (rchk["closed_at"] or "").strip():
                    con.execute("ROLLBACK")
                    raise RunClosedError(f"Run '{run_id}' is closed and no longer accepts tool calls.")
                if rchk is not None and (rchk["expires_at"] or "").strip() and now > rchk["expires_at"]:
                    con.execute("ROLLBACK")
                    raise RunExpiredError(f"Run '{run_id}' has expired.")
                row = con.execute(
                    """
                    SELECT
                        SUM(CASE WHEN status IN ('ok', 'pending') AND tool_name != 'get_run_budget' THEN 1 ELSE 0 END) AS calls_used,
                        COALESCE(SUM(CASE WHEN status IN ('ok', 'pending') AND tool_name != 'get_run_budget' THEN billed_compute_ms ELSE 0.0 END), 0.0) AS compute_used,
                        SUM(CASE WHEN status IN ('error', 'blocked') AND COALESCE(error_code, '') NOT IN ('RUN_TOKEN_INVALID', 'RUN_NOT_REGISTERED', 'RUN_CLOSED', 'RUN_EXPIRED') THEN 1 ELSE 0 END) AS err_count
                    FROM tool_calls
                    WHERE run_id = ?
                    """,
                    (run_id,),
                ).fetchone()
                calls_used = int(row["calls_used"] or 0)
                compute_used = float(row["compute_used"] or 0.0)
                err_count = int(row["err_count"] or 0)

                if billable:
                    if locked and max_calls > 0 and err_count >= max_calls * 2:
                        details = {
                            "error_code": "BUDGET_EXHAUSTED_ERRORS",
                            "run_id": run_id,
                            "errors": err_count,
                            "max_errors": max_calls * 2,
                        }
                        con.execute(
                            """
                            INSERT INTO tool_calls
                            (run_id, model, timestamp_utc, tool_name, args_hash, cache_key, args_json, cache_hit,
                             backend_ms, served_ms, billed_compute_ms, result_bytes, result_count,
                             status, error_code, calls_used, compute_ms_used, db_version, eval_mode, blind_mode)
                            VALUES (?, ?, ?, ?, ?, ?, ?, 0, 0.0, 0.0, 0.0, 0, 0, 'budget_exceeded', 'BUDGET_EXHAUSTED_ERRORS', ?, ?, ?, ?, ?)
                            """,
                            (run_id, model, now, tool_name, args_hash, cache_key, args_str, calls_used, round(compute_used, 3), db_version, eval_mode, 1 if blind_mode else 0),
                        )
                        con.execute("COMMIT")
                        raise BudgetExceededError(f"Error cap exhausted for run '{run_id}' ({err_count}/{max_calls * 2}).", details)

                    if max_calls > 0 and calls_used >= max_calls:
                        details = {
                            "error_code": "BUDGET_EXHAUSTED_CALLS",
                            "run_id": run_id,
                            "calls_used": calls_used,
                            "budget_max_calls": max_calls,
                            "budget_max_compute_ms": max_compute,
                        }
                        if not blind_mode:
                            details["compute_ms_used"] = round(compute_used, 2)
                        elif max_compute > 0:
                            details["compute_ms_used"] = round(compute_used / 100.0) * 100.0
                        con.execute(
                            """
                            INSERT INTO tool_calls
                            (run_id, model, timestamp_utc, tool_name, args_hash, cache_key, args_json, cache_hit,
                             backend_ms, served_ms, billed_compute_ms, result_bytes, result_count,
                             status, error_code, calls_used, compute_ms_used, db_version, eval_mode, blind_mode)
                            VALUES (?, ?, ?, ?, ?, ?, ?, 0, 0.0, 0.0, 0.0, 0, 0, 'budget_exceeded', 'BUDGET_EXHAUSTED_CALLS', ?, ?, ?, ?, ?)
                            """,
                            (run_id, model, now, tool_name, args_hash, cache_key, args_str, calls_used, round(compute_used, 3), db_version, eval_mode, 1 if blind_mode else 0),
                        )
                        con.execute("COMMIT")
                        raise BudgetExceededError(f"Call budget exhausted for run '{run_id}' ({calls_used}/{max_calls} calls used).", details)

                    if max_compute > 0 and compute_used >= max_compute:
                        details = {
                            "error_code": "BUDGET_EXHAUSTED_COMPUTE",
                            "run_id": run_id,
                            "calls_used": calls_used,
                            "budget_max_calls": max_calls,
                            "compute_ms_used": round(compute_used, 2),
                            "budget_max_compute_ms": max_compute,
                        }
                        con.execute(
                            """
                            INSERT INTO tool_calls
                            (run_id, model, timestamp_utc, tool_name, args_hash, cache_key, args_json, cache_hit,
                             backend_ms, served_ms, billed_compute_ms, result_bytes, result_count,
                             status, error_code, calls_used, compute_ms_used, db_version, eval_mode, blind_mode)
                            VALUES (?, ?, ?, ?, ?, ?, ?, 0, 0.0, 0.0, 0.0, 0, 0, 'budget_exceeded', 'BUDGET_EXHAUSTED_COMPUTE', ?, ?, ?, ?, ?)
                            """,
                            (run_id, model, now, tool_name, args_hash, cache_key, args_str, calls_used, round(compute_used, 3), db_version, eval_mode, 1 if blind_mode else 0),
                        )
                        con.execute("COMMIT")
                        raise BudgetExceededError(f"Compute budget exhausted for run '{run_id}' ({compute_used:.1f}/{max_compute:.1f} ms used).", details)

                next_calls = calls_used + (1 if billable and tool_name != "get_run_budget" else 0)
                cur = con.execute(
                    """
                    INSERT INTO tool_calls
                    (run_id, model, timestamp_utc, tool_name, args_hash, cache_key, args_json, cache_hit,
                     backend_ms, served_ms, billed_compute_ms, result_bytes, result_count,
                     status, error_code, calls_used, compute_ms_used, db_version, eval_mode, blind_mode)
                    VALUES (?, ?, ?, ?, ?, ?, ?, 0, 0.0, 0.0, 0.0, 0, 0, 'pending', NULL, ?, ?, ?, ?, ?)
                    """,
                    (run_id, model, now, tool_name, args_hash, cache_key, args_str, next_calls, round(compute_used, 3), db_version, eval_mode, 1 if blind_mode else 0),
                )
                call_id = int(cur.lastrowid)
                con.execute("COMMIT")
                return call_id
            except BudgetExceededError:
                raise
            except Exception:
                try:
                    con.execute("ROLLBACK")
                except Exception:
                    pass
                raise
            finally:
                con.close()

    def finalize_call(
        self,
        call_id: int,
        *,
        run_id: str,
        cache_hit: bool,
        backend_ms: float,
        served_ms: float,
        billed_compute_ms: float,
        result_bytes: int,
        result_count: int,
        status: str,
        error_code: Optional[str] = None,
    ) -> tuple[int, float]:
        with self._lock:
            con = self._connect()
            try:
                con.execute("BEGIN IMMEDIATE")
                cur = con.execute(
                    """
                    UPDATE tool_calls
                    SET cache_hit = ?, backend_ms = ?, served_ms = ?, billed_compute_ms = ?,
                        result_bytes = ?, result_count = ?, status = ?, error_code = ?
                    WHERE id = ? AND status = 'pending'
                    """,
                    (
                        1 if cache_hit else 0,
                        round(backend_ms, 3),
                        round(served_ms, 3),
                        round(billed_compute_ms, 3),
                        int(result_bytes),
                        int(result_count),
                        status,
                        error_code,
                        int(call_id),
                    ),
                )
                if cur.rowcount != 1:
                    con.execute("ROLLBACK")
                    raise RuntimeError(f"Call reservation {call_id} is no longer pending.")
                row = con.execute(
                    """
                    SELECT COUNT(*) AS c, COALESCE(SUM(billed_compute_ms), 0.0) AS ms
                    FROM tool_calls
                    WHERE run_id = ? AND status IN ('ok', 'pending') AND tool_name != 'get_run_budget'
                    """,
                    (run_id,),
                ).fetchone()
                calls_used = int(row["c"])
                compute_used = float(row["ms"])
                con.execute(
                    "UPDATE tool_calls SET calls_used = ?, compute_ms_used = ? WHERE id = ?",
                    (calls_used, round(compute_used, 3), int(call_id)),
                )
                con.execute("COMMIT")
                return calls_used, compute_used
            except Exception:
                try:
                    con.execute("ROLLBACK")
                except Exception:
                    pass
                raise
            finally:
                con.close()

    def log_event(
        self,
        *,
        run_id: str,
        model: str,
        tool_name: str,
        cache_key: str,
        args: dict[str, Any],
        served_ms: float,
        result_bytes: int,
        status: str,
        error_code: Optional[str],
        db_version: str,
        eval_mode: str,
        blind_mode: bool,
    ) -> None:
        now = datetime.datetime.now(datetime.timezone.utc).isoformat()
        with self._lock:
            con = self._connect()
            try:
                con.execute("BEGIN IMMEDIATE")
                row = con.execute(
                    """
                    SELECT COUNT(*) AS c, COALESCE(SUM(billed_compute_ms), 0.0) AS ms
                    FROM tool_calls
                    WHERE run_id = ? AND status IN ('ok', 'pending') AND tool_name != 'get_run_budget'
                    """,
                    (run_id,),
                ).fetchone()
                con.execute(
                    """
                    INSERT INTO tool_calls
                    (run_id, model, timestamp_utc, tool_name, args_hash, cache_key, args_json, cache_hit,
                     backend_ms, served_ms, billed_compute_ms, result_bytes, result_count,
                     status, error_code, calls_used, compute_ms_used, db_version, eval_mode, blind_mode)
                    VALUES (?, ?, ?, ?, ?, ?, ?, 0, 0.0, ?, 0.0, ?, 0, ?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        run_id, model, now, tool_name, cache_key[:16], cache_key, canonical_json(args),
                        round(served_ms, 3), int(result_bytes), status, error_code,
                        int(row["c"]), round(float(row["ms"]), 3), db_version, eval_mode, 1 if blind_mode else 0,
                    ),
                )
                con.execute("COMMIT")
            finally:
                con.close()

    def cache_get(self, cache_key: str, max_age_s: int = 0) -> Optional[tuple[dict[str, Any], float]]:
        with self._lock:
            con = self._connect()
            try:
                row = con.execute(
                    "SELECT response_json, original_backend_ms, created_at_utc FROM cache WHERE cache_key = ?",
                    (cache_key,),
                ).fetchone()
                if row is None:
                    return None
                if max_age_s > 0:
                    try:
                        created = datetime.datetime.fromisoformat(row["created_at_utc"])
                        if created.tzinfo is None:
                            created = created.replace(tzinfo=datetime.timezone.utc)
                        age_s = (datetime.datetime.now(datetime.timezone.utc) - created).total_seconds()
                        if age_s > max_age_s:
                            return None
                    except ValueError:
                        return None
                now = datetime.datetime.now(datetime.timezone.utc).isoformat()
                con.execute(
                    "UPDATE cache SET hit_count = hit_count + 1, last_accessed_utc = ? WHERE cache_key = ?",
                    (now, cache_key),
                )
                return json.loads(row["response_json"]), float(row["original_backend_ms"])
            finally:
                con.close()

    def clear_cache(self, tool_name: Optional[str] = None, *, include_locked: bool = False) -> int:
        with self._lock:
            con = self._connect()
            try:
                con.execute("BEGIN IMMEDIATE")
                locked_guard = (
                    ""
                    if include_locked
                    else "cache_key NOT IN ("
                    "SELECT DISTINCT tc.cache_key FROM tool_calls tc "
                    "JOIN eval_runs r ON tc.run_id = r.run_id "
                    "WHERE r.locked = 1 AND tc.cache_key != '')"
                )
                if tool_name and locked_guard:
                    cur = con.execute(f"DELETE FROM cache WHERE tool_name = ? AND {locked_guard}", (tool_name,))
                elif tool_name:
                    cur = con.execute("DELETE FROM cache WHERE tool_name = ?", (tool_name,))
                elif locked_guard:
                    cur = con.execute(f"DELETE FROM cache WHERE {locked_guard}")
                else:
                    cur = con.execute("DELETE FROM cache")
                deleted = int(cur.rowcount or 0)
                con.execute("COMMIT")
                return deleted
            except Exception:
                try:
                    con.execute("ROLLBACK")
                except Exception:
                    pass
                raise
            finally:
                con.close()

    def _evict_lru_locked(self, con: sqlite3.Connection, *, protect_key: str) -> int:
        """Evict least-recently-used unlocked cache rows until total payload_bytes <= max_cache_bytes."""
        if self.max_cache_bytes <= 0:
            return 0
        tot_row = con.execute("SELECT COALESCE(SUM(payload_bytes), 0) FROM cache").fetchone()
        total_bytes = int(tot_row[0] or 0) if tot_row else 0
        if total_bytes <= self.max_cache_bytes:
            return 0

        candidates = con.execute(
            """
            SELECT c.cache_key, c.payload_bytes
            FROM cache c
            WHERE c.cache_key != ?
              AND c.cache_key NOT IN (
                  SELECT DISTINCT tc.cache_key
                  FROM tool_calls tc
                  JOIN eval_runs r ON tc.run_id = r.run_id
                  WHERE r.locked = 1 AND tc.cache_key != ''
              )
            ORDER BY c.last_accessed_utc ASC, c.created_at_utc ASC
            """,
            (protect_key,),
        ).fetchall()
        evicted = 0
        for row in candidates:
            if total_bytes <= self.max_cache_bytes:
                break
            con.execute("DELETE FROM cache WHERE cache_key = ?", (row["cache_key"],))
            total_bytes -= int(row["payload_bytes"] or 0)
            evicted += 1
        return evicted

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
        resp_str = json.dumps(response, ensure_ascii=True)
        resp_bytes = len(resp_str.encode("utf-8"))
        with self._lock:
            con = self._connect()
            try:
                con.execute("BEGIN IMMEDIATE")
                # Never overwrite cache evidence already referenced by a locked eval run
                locked_ref = con.execute(
                    """
                    SELECT 1 FROM tool_calls tc
                    JOIN eval_runs r ON tc.run_id = r.run_id
                    WHERE r.locked = 1 AND tc.cache_key = ?
                    LIMIT 1
                    """,
                    (cache_key,),
                ).fetchone()
                stmt = "INSERT OR IGNORE" if locked_ref is not None else "INSERT OR REPLACE"
                con.execute(
                    f"""
                    {stmt} INTO cache
                    (cache_key, db_version, tool_name, args_json, response_json, original_backend_ms,
                     created_at_utc, hit_count, payload_bytes, last_accessed_utc)
                    VALUES (?, ?, ?, ?, ?, ?, ?, COALESCE((SELECT hit_count FROM cache WHERE cache_key = ?), 0), ?, ?)
                    """,
                    (
                        cache_key,
                        db_version,
                        tool_name,
                        canonical_json(args),
                        resp_str,
                        float(backend_ms),
                        now,
                        cache_key,
                        resp_bytes,
                        now,
                    ),
                )
                self._evict_lru_locked(con, protect_key=cache_key)
                con.execute("COMMIT")
            except Exception:
                try:
                    con.execute("ROLLBACK")
                except Exception:
                    pass
                raise
            finally:
                con.close()

    def get_run_summary(self, run_id: str) -> Optional[dict[str, Any]]:
        with self._lock:
            con = self._connect()
            try:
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
                            ROUND(SUM(backend_ms), 2) AS total_backend_ms,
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
                run_d.pop("run_token_hash", None)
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
            finally:
                con.close()

    def export_run_calls(self, run_id: str) -> list[dict[str, Any]]:
        with self._lock:
            con = self._connect()
            try:
                rows = con.execute(
                    "SELECT * FROM tool_calls WHERE run_id = ? ORDER BY id ASC",
                    (run_id,),
                ).fetchall()
                return [dict(r) for r in rows]
            finally:
                con.close()

    def get_global_stats(self) -> dict[str, Any]:
        with self._lock:
            con = self._connect()
            try:
                cache_s = dict(con.execute(
                    """
                    SELECT
                        COUNT(*) AS entries,
                        COALESCE(SUM(hit_count), 0) AS total_hits,
                        COALESCE(SUM(payload_bytes), 0) AS payload_bytes
                    FROM cache
                    """
                ).fetchone())
                cache_s["max_bytes"] = self.max_cache_bytes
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
                        SELECT r.run_id, r.model, r.eval_name, r.eval_mode, r.locked,
                               r.budget_max_calls, r.budget_max_compute_ms,
                               r.blind_mode, r.created_at_utc,
                               COUNT(c.id) AS calls,
                               COALESCE(SUM(c.cache_hit), 0) AS cache_hits,
                               ROUND(COALESCE(SUM(c.backend_ms), 0.0), 1) AS actual_backend_ms,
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
            finally:
                con.close()
