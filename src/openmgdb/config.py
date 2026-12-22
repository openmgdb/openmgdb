from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Settings:
    root: Path
    db_dir: Path
    data_dir: Path
    tmp_dir: Path
    duckdb_path: Path
    telemetry_path: Path
    contigs_bgz: Path
    cds_bgz: Path
    mmseqs_proteins_db: Path
    mmseqs_reps_db: Path
    foldseek_pdb_db: Path
    foldseek_afdb_sp_db: Path
    foldseek_bfvd_db: Path
    foldseek_cath50_db: Path
    foldseek_prostt5_dir: Path
    cath50_superfamilies_path: Path
    search_threads: int
    blind_salt: str
    api_key: str | None
    admin_token: str | None
    strict_eval_only: bool = False
    allowed_hosts: tuple[str, ...] = ()
    allowed_origins: tuple[str, ...] = ()
    max_concurrent_heavy: int = 2
    heavy_wait_timeout_s: float = 30.0
    tier1_cache_ttl_s: int = 604800
    cache_max_bytes: int = 512 * 1024 * 1024


def env(name: str, default: str | None = None) -> str | None:
    """Read OPENMGDB_<name>, falling back to the legacy OPEN_MGDB_<name>."""
    return os.environ.get(f"OPENMGDB_{name}", os.environ.get(f"OPEN_MGDB_{name}", default))


def _parse_csv_env(name: str) -> tuple[str, ...]:
    raw = env(name) or ""
    return tuple(item.strip() for item in raw.split(",") if item.strip())


def _default_root() -> Path:
    cwd = Path.cwd()
    if (cwd / "db/open_mgdb.duckdb").exists() or (
        (cwd / "pyproject.toml").exists() and (cwd / "src/openmgdb").exists()
    ):
        return cwd
    new, legacy = Path.home() / "src/openmgdb", Path.home() / "src/open-mgdb"
    return legacy if legacy.exists() and not new.exists() else new


def load_settings() -> Settings:
    root = Path(env("ROOT") or str(_default_root())).resolve()
    db_dir = root / "db"
    data_dir = root / "data"
    tmp_dir = root / "tmp/runtime"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    max_heavy = max(1, min(16, int(env("MAX_CONCURRENT_HEAVY", "2") or "2")))
    heavy_wait = max(1.0, min(300.0, float(env("HEAVY_WAIT_TIMEOUT_S", "30") or "30")))
    tier1_ttl = max(0, int(env("TIER1_CACHE_TTL_S", "604800") or "604800"))
    cache_max_mb = max(0, min(1_048_576, int(env("CACHE_MAX_MB", "512") or "512")))
    cache_max_bytes = cache_max_mb * 1024 * 1024
    return Settings(
        root=root,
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
        search_threads=max(1, int(env("SEARCH_THREADS", "16") or "16")),
        blind_salt=env("BLIND_SALT", "open-mgdb-blind-v1") or "open-mgdb-blind-v1",
        api_key=env("API_KEY") or None,
        admin_token=env("ADMIN_TOKEN") or None,
        strict_eval_only=((env("STRICT_EVAL_ONLY", "") or "").strip().lower() in ("1", "true", "yes")),
        allowed_hosts=_parse_csv_env("ALLOWED_HOSTS"),
        allowed_origins=_parse_csv_env("ALLOWED_ORIGINS"),
        max_concurrent_heavy=max_heavy,
        heavy_wait_timeout_s=heavy_wait,
        tier1_cache_ttl_s=tier1_ttl,
        cache_max_bytes=cache_max_bytes,
    )
