#!/usr/bin/env python3
"""Verify license purity, compute parallel SHA256 checksums, capture relative symlinks,
and generate CF R2 Core manifests for openmgdb (permissive-only)."""
from __future__ import annotations

import concurrent.futures as cf
import datetime
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import duckdb

ROOT = Path(
    os.environ.get("OPENMGDB_ROOT")
    or os.environ.get("OPEN_MGDB_ROOT")
    or Path(__file__).resolve().parent.parent
).resolve()
OUT_DIR = ROOT / "dist/r2_core"

ALLOWLIST = [
    ("ATTRIBUTION.md", "CC BY 4.0 / notices"),
    ("LICENSE", "LicenseRef-MITNC-1.0"),
    ("THIRD_PARTY_LICENSES.md", "MIT / AFL-3.0 / CC BY 4.0 / CC0 notices"),
    ("data/manifest.json", "CC0 / build manifest"),
    ("data/cath/cath50_superfamilies.tsv.gz", "CATH structural domain superfamilies (CC BY 4.0)"),
    ("data/eukprot/TCS.txt", "EukProt v3 TCS species list (CC BY 4.0)"),
    ("db/open_mgdb.duckdb", "CC BY 4.0 (derived from RefSeq PD + EukProt v3 TCS CC BY 4.0 + Pfam CC0)"),
    ("db/contigs.fna.bgz", "NCBI RefSeq (U.S. Gov PD)"),
    ("db/contigs.fna.bgz.fai", "NCBI RefSeq (U.S. Gov PD)"),
    ("db/contigs.fna.bgz.gzi", "NCBI RefSeq (U.S. Gov PD)"),
    ("db/cds.fna.bgz", "NCBI RefSeq (U.S. Gov PD)"),
    ("db/cds.fna.bgz.fai", "NCBI RefSeq (U.S. Gov PD)"),
    ("db/cds.fna.bgz.gzi", "NCBI RefSeq (U.S. Gov PD)"),
    ("db/proteins.faa", "NCBI RefSeq (PD) + EukProt v3 TCS (CC BY 4.0)"),
]

ALLOWLIST_DIRS = [
    (
        "db/mmseqs",
        ("proteins_db", "reps_db", "clusters_db"),
        "RefSeq + EukProt v3 TCS MMseqs2 index (PD / CC BY 4.0)",
    ),
    (
        "data/pfam",
        ("Pfam-A.", "pfam_a_seed"),
        "Pfam-A.seed + clans (CC0 1.0)",
    ),
    (
        "data/structures",
        ("pdb", "afdb_sp", "cath50", "bfvd", "prostt5"),
        "PDB (CC0) + AFDB/Swiss-Prot (CC BY 4.0) + CATH50 (CC BY 4.0) + BFVD (CC BY 4.0) + ProstT5 (MIT) / ProtT5-XL-U50 base weights (AFL-3.0)",
    ),
]

FORBIDDEN_SUBSTRINGS = ("telemetry", "esmatlas", "esm30", "gtdb", "spire", "jgi", "img_vr", ".env", "secret", "token")


def check_safe(rel: str) -> None:
    low = rel.lower()
    for bad in FORBIDDEN_SUBSTRINGS:
        if bad in low:
            raise RuntimeError(f"SAFETY ABORT: forbidden/non-permissive path matched '{bad}': {rel}")


def hash_one(item: tuple[str, str]) -> dict:
    rel, lic = item
    p = ROOT / rel
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return {
        "path": rel,
        "size_bytes": p.stat().st_size,
        "license": lic,
        "sha256": h.hexdigest(),
    }


def main():
    t0 = time.time()
    con = duckdb.connect(str(ROOT / "db/open_mgdb.duckdb"), read_only=True)
    meta = dict(con.execute("SELECT key, value FROM metadata").fetchall())
    con.close()
    db_version = meta.get("db_version", "open-mgdb-v0.3")
    stats = json.loads(meta.get("stats_json", "{}"))

    file_queue: list[tuple[str, str]] = []
    symlinks: list[dict[str, str]] = []
    seen = set()

    def consider(p: Path, lic: str):
        rel = str(p.relative_to(ROOT))
        check_safe(rel)
        if rel in seen:
            return
        seen.add(rel)
        if p.is_symlink():
            raw_target = os.readlink(p)
            target_path = (p.parent / raw_target).resolve() if not os.path.isabs(raw_target) else Path(raw_target).resolve()
            if not target_path.is_relative_to(ROOT):
                raise RuntimeError(f"Symlink escapes ROOT: {rel} -> {raw_target}")
            rel_target = os.path.relpath(target_path, p.parent)
            symlinks.append({"link": rel, "target": rel_target, "_resolved_rel": target_path.relative_to(ROOT).as_posix()})
        elif p.is_file():
            file_queue.append((rel, lic))

    for rel, lic in ALLOWLIST:
        p = ROOT / rel
        if not (p.exists() or p.is_symlink()):
            raise RuntimeError(f"SAFETY ABORT: required Core artifact missing: {rel}")
        consider(p, lic)

    for drel, allowed_prefixes, lic in ALLOWLIST_DIRS:
        d = ROOT / drel
        if not d.exists():
            raise RuntimeError(f"SAFETY ABORT: required Core directory missing: {drel}")
        matched_any = False
        for p in sorted(d.rglob("*")):
            if p.is_symlink() or p.is_file():
                rel_in_dir = p.relative_to(d).as_posix()
                if not rel_in_dir.startswith(allowed_prefixes):
                    raise RuntimeError(
                        f"SAFETY ABORT: unexpected unprovenanced file in {drel}: {rel_in_dir}"
                    )
                consider(p, lic)
                matched_any = True
        if not matched_any:
            raise RuntimeError(f"SAFETY ABORT: required Core directory has no allowlisted artifacts: {drel}")

    packaged_files = {rel for rel, _ in file_queue}
    for sym in symlinks:
        t_rel = sym.pop("_resolved_rel")
        if t_rel not in packaged_files:
            raise RuntimeError(f"SAFETY ABORT: symlink {sym['link']} targets non-packaged path {t_rel}")

    print(f"Hashing {len(file_queue)} strictly permissive files across 16 workers...", flush=True)
    if "--fast" in sys.argv:
        entries = [
            {"path": rel, "size_bytes": (ROOT / rel).stat().st_size, "license": lic, "sha256": "skipped (--fast)"}
            for rel, lic in file_queue
        ]
    else:
        with cf.ThreadPoolExecutor(max_workers=16) as ex:
            entries = list(ex.map(hash_one, file_queue))

    entries.sort(key=lambda e: e["path"])
    symlinks.sort(key=lambda s: s["link"])
    total_bytes = sum(e["size_bytes"] for e in entries)

    manifest = {
        "name": "openmgdb",
        "db_version": db_version,
        "tier": "tier0_local_permissive_core",
        "licenses_summary": [
            "U.S. Gov Public Domain (NCBI RefSeq)",
            "CC0 1.0 (Pfam, PDB)",
            "CC BY 4.0 (EukProt v3 TCS, AFDB/Swiss-Prot, CATH50, BFVD, derived indexes)",
            "MIT (ProstT5); MITNC-1.0 (openmgdb software)",
            "AFL-3.0 (ProtT5-XL-U50 base weights)",
        ],
        "contains_by_sa": False,
        "contains_non_commercial": False,
        "contains_jgi": False,
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "stats": stats,
        "total_files": len(entries),
        "total_symlinks": len(symlinks),
        "total_bytes": total_bytes,
        "total_gib": round(total_bytes / (1024**3), 2),
        "files": entries,
        "symlinks": symlinks,
    }

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    mpath = OUT_DIR / f"r2-core-manifest-{db_version}.json"
    mpath.write_text(json.dumps(manifest, indent=2) + "\n")

    files_list = OUT_DIR / f"files-{db_version}.txt"
    files_list.write_text("\n".join(e["path"] for e in entries) + "\n")

    latest = {
        "name": "openmgdb",
        "latest_version": db_version,
        "manifest_path": f"core/{db_version}/manifest.json",
        "prefix": f"core/{db_version}/",
        "total_files": len(entries),
        "total_gib": manifest["total_gib"],
        "updated_utc": manifest["generated_utc"],
        "stats": stats,
        "contains_by_sa": False,
    }
    (OUT_DIR / "LATEST.json").write_text(json.dumps(latest, indent=2) + "\n")

    print(f"Verified {len(entries)} files + {len(symlinks)} relative symlinks ({manifest['total_gib']} GiB) in {time.time()-t0:.1f}s.", flush=True)
    print(f"Manifest: {mpath}", flush=True)


if __name__ == "__main__":
    main()
