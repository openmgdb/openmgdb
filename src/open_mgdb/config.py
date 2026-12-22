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


def load_settings() -> Settings:
    root = Path(os.environ.get("OPEN_MGDB_ROOT", str(Path.home() / "src/open-mgdb"))).resolve()
    db_dir = root / "db"
    data_dir = root / "data"
    tmp_dir = root / "tmp/runtime"
    tmp_dir.mkdir(parents=True, exist_ok=True)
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
        search_threads=int(os.environ.get("OPEN_MGDB_SEARCH_THREADS", "16")),
        blind_salt=os.environ.get("OPEN_MGDB_BLIND_SALT", "open-mgdb-blind-v1"),
        api_key=os.environ.get("OPEN_MGDB_API_KEY") or None,
        admin_token=os.environ.get("OPEN_MGDB_ADMIN_TOKEN") or None,
        strict_eval_only=(os.environ.get("OPEN_MGDB_STRICT_EVAL_ONLY", "").strip().lower() in ("1", "true", "yes")),
    )
