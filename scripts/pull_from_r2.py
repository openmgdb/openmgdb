#!/usr/bin/env python3
"""Download and SHA256-verify an openmgdb Core permissive snapshot from a public/signed R2 base URL."""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import os
import re
import time
from pathlib import Path

import httpx

DEFAULT_BASE_URL = "https://data.openmgdb.com"
ALLOWED_ROOT_FILES = frozenset({"LICENSE", "ATTRIBUTION.md", "THIRD_PARTY_LICENSES.md"})
ALLOWED_TOP_DIRS = frozenset({"data", "db"})
RE_SHA256 = re.compile(r"^[0-9a-f]{64}$")
LITE_PROFILE_PREFIXES = (
    "LICENSE",
    "ATTRIBUTION.md",
    "THIRD_PARTY_LICENSES.md",
    "db/open_mgdb.duckdb",
    "db/contigs.fna.bgz",
    "db/cds.fna.bgz",
)


def select_manifest_subset(
    all_files: list[dict],
    all_symlinks: list[dict],
    dest: Path,
    *,
    profile: str = "full",
    only_prefixes: tuple[str, ...] = (),
) -> tuple[list[dict], list[dict]]:
    """Filter manifest files & symlinks by download profile and optional --only-prefix."""
    if profile not in ("full", "lite"):
        raise ValueError(f"Unsupported profile '{profile}'. Expected 'full' or 'lite'.")
    files = list(all_files)
    if profile == "lite":
        files = [e for e in files if e["path"].startswith(LITE_PROFILE_PREFIXES)]
    if only_prefixes:
        files = [e for e in files if e["path"].startswith(only_prefixes)]

    selected_paths = {e["path"] for e in files}
    dest = dest.resolve()
    symlinks: list[dict] = []
    for sym in all_symlinks:
        if only_prefixes and not sym["link"].startswith(only_prefixes):
            continue
        if profile == "lite" and not sym["link"].startswith(LITE_PROFILE_PREFIXES):
            continue
        link_path = safe_dest_path(dest, sym["link"], allow_symlink_leaf=True)
        target_rel = (link_path.parent / sym["target"]).resolve().relative_to(dest).as_posix()
        if target_rel in selected_paths:
            symlinks.append(sym)
    return files, symlinks


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def safe_dest_path(dest: Path, rel: str, *, allow_symlink_leaf: bool = False) -> Path:
    dest = dest.resolve()
    if not isinstance(rel, str) or not rel or rel.startswith(("/", "\\")) or "\\" in rel:
        raise ValueError(f"Unsafe manifest path: {rel!r}")
    parts = Path(rel).parts
    if not parts or any(part in ("..", ".", "") or ":" in part for part in parts):
        raise ValueError(f"Unsafe manifest path traversal: {rel!r}")
    if len(parts) == 1:
        if parts[0] not in ALLOWED_ROOT_FILES:
            raise ValueError(f"Disallowed root manifest path: {rel!r}")
    elif parts[0] not in ALLOWED_TOP_DIRS:
        raise ValueError(f"Disallowed manifest directory '{parts[0]}' in path: {rel!r}")

    cur = dest
    for part in parts[:-1]:
        cur = cur / part
        if cur.is_symlink():
            raise ValueError(f"Refusing symlink directory along path: {cur}")
    out = cur / parts[-1]
    if not out.parent.resolve().is_relative_to(dest):
        raise ValueError(f"Manifest path escapes destination: {rel!r}")
    if not allow_symlink_leaf and out.is_symlink():
        raise ValueError(f"Refusing pre-existing symlink at destination file: {out}")
    return out


def preflight_manifest(manifest: dict, dest: Path, *, skip_verify: bool = False) -> tuple[list[dict], list[dict]]:
    dest = dest.resolve()
    raw_files = manifest.get("files")
    raw_symlinks = manifest.get("symlinks", [])
    if not isinstance(raw_files, list) or not raw_files:
        raise ValueError("Manifest 'files' must be a non-empty list")
    if not isinstance(raw_symlinks, list):
        raise ValueError("Manifest 'symlinks' must be a list")

    file_paths: set[str] = set()
    validated_files: list[dict] = []
    for entry in raw_files:
        if not isinstance(entry, dict):
            raise ValueError("Manifest file entry must be an object")
        rel = entry.get("path")
        size_bytes = entry.get("size_bytes")
        expected = entry.get("sha256")
        if not isinstance(rel, str):
            raise ValueError(f"Invalid manifest entry path: {rel!r}")
        if rel in file_paths:
            raise ValueError(f"Duplicate manifest file path: {rel!r}")
        safe_dest_path(dest, rel)
        if isinstance(size_bytes, bool) or not isinstance(size_bytes, int) or size_bytes < 0:
            raise ValueError(f"Invalid size_bytes for {rel!r}: {size_bytes!r}")
        if not skip_verify:
            if not isinstance(expected, str) or not RE_SHA256.match(expected):
                raise ValueError(
                    f"Missing or invalid SHA256 digest for {rel!r}: {expected!r} "
                    "(pass --skip-verify explicitly only if you intend to skip digest verification)"
                )
        file_paths.add(rel)
        validated_files.append(entry)

    sym_paths: set[str] = set()
    validated_symlinks: list[dict] = []
    for sym in raw_symlinks:
        if not isinstance(sym, dict):
            raise ValueError("Manifest symlink entry must be an object")
        link_rel = sym.get("link")
        target = sym.get("target")
        if not isinstance(link_rel, str) or not isinstance(target, str) or not target:
            raise ValueError(f"Invalid symlink entry: {sym!r}")
        if link_rel in file_paths or link_rel in sym_paths:
            raise ValueError(f"Conflicting or duplicate symlink path: {link_rel!r}")
        if os.path.isabs(target) or "\\" in target:
            raise ValueError(f"Refusing unsafe symlink target: {target!r}")
        link_path = safe_dest_path(dest, link_rel, allow_symlink_leaf=True)
        resolved_target = (link_path.parent / target).resolve()
        if not resolved_target.is_relative_to(dest):
            raise ValueError(f"Symlink target escapes destination: {link_rel} -> {target}")
        target_rel = resolved_target.relative_to(dest).as_posix()
        if target_rel not in file_paths:
            raise ValueError(f"Symlink target {target_rel!r} is not a manifest file: {link_rel} -> {target}")
        sym_paths.add(link_rel)
        validated_symlinks.append(sym)

    return validated_files, validated_symlinks


def _open_nofollow(path: Path, *, append: bool) -> int:
    if path.is_symlink():
        raise ValueError(f"Refusing symlink staging file: {path}")
    flags = os.O_WRONLY | os.O_CREAT | (os.O_APPEND if append else os.O_TRUNC)
    flags |= getattr(os, "O_NOFOLLOW", 0)
    return os.open(str(path), flags, 0o644)


def download_and_verify(
    url: str,
    out: Path,
    expected_size: int,
    expected_sha256: str,
    *,
    skip_verify: bool = False,
    max_attempts: int = 4,
) -> None:
    tmp = out.with_name(out.name + ".part")
    timeout = httpx.Timeout(connect=30.0, read=180.0, write=30.0, pool=30.0)
    for attempt in range(1, max_attempts + 1):
        try:
            if out.is_symlink():
                raise ValueError(f"Refusing symlink destination: {out}")
            if tmp.is_symlink():
                raise ValueError(f"Refusing symlink staging file: {tmp}")
            offset = tmp.stat().st_size if tmp.exists() else 0
            if offset > expected_size:
                tmp.unlink(missing_ok=True)
                offset = 0
            if offset != expected_size or expected_size == 0:
                headers = {"Range": f"bytes={offset}-"} if offset > 0 else {}
                with httpx.stream("GET", url, headers=headers, timeout=timeout, follow_redirects=True) as r:
                    if r.status_code in (429, 500, 502, 503, 504):
                        raise httpx.HTTPStatusError(f"Transient HTTP {r.status_code}", request=r.request, response=r)
                    r.raise_for_status()
                    resume_ok = False
                    if offset > 0 and r.status_code == 206:
                        cr = r.headers.get("content-range", "")
                        if cr.startswith(f"bytes {offset}-"):
                            resume_ok = True
                    if not resume_ok:
                        offset = 0
                    written = offset
                    fd = _open_nofollow(tmp, append=resume_ok)
                    with os.fdopen(fd, "ab" if resume_ok else "wb") as f:
                        for chunk in r.iter_bytes(4 * 1024 * 1024):
                            written += len(chunk)
                            if written > expected_size:
                                raise RuntimeError(
                                    f"Downloaded bytes exceeded expected_size ({written} > {expected_size}) for {out.name}"
                                )
                            f.write(chunk)
            actual_size = tmp.stat().st_size
            if actual_size != expected_size:
                tmp.unlink(missing_ok=True)
                raise RuntimeError(f"Size mismatch for {out.name}: got {actual_size}, expected {expected_size}")
            if not skip_verify:
                actual_sha = sha256_file(tmp)
                if actual_sha != expected_sha256:
                    tmp.unlink(missing_ok=True)
                    raise RuntimeError(f"SHA256 mismatch for {out.name}: got {actual_sha}, expected {expected_sha256}")
            if out.is_symlink():
                raise ValueError(f"Refusing symlink destination: {out}")
            tmp.replace(out)
            return
        except (httpx.HTTPError, OSError, RuntimeError) as exc:
            if isinstance(exc, RuntimeError):
                tmp.unlink(missing_ok=True)
            if attempt == max_attempts:
                raise
            time.sleep(min(2.0 ** attempt, 15.0))


def main():
    p = argparse.ArgumentParser(description="Pull openmgdb Core snapshot from Cloudflare R2 HTTPS URL")
    p.add_argument(
        "--base-url",
        default=DEFAULT_BASE_URL,
        help=f"Public R2 base URL (default: {DEFAULT_BASE_URL})",
    )
    default_dest = os.environ.get("OPENMGDB_ROOT") or os.environ.get("OPEN_MGDB_ROOT") or "."
    p.add_argument("--dest", default=default_dest, help="Destination openmgdb directory (default: OPENMGDB_ROOT or current directory)")
    p.add_argument("--version", default=None, help="Specific db_version (defaults to LATEST.json)")
    p.add_argument("--workers", type=int, default=4, help="Parallel download workers (default: 4)")
    p.add_argument("--skip-verify", action="store_true", help="Skip SHA256 verification (size check only)")
    p.add_argument("--dry-run", action="store_true", help="Show what would be downloaded without writing files")
    p.add_argument(
        "--profile",
        choices=["full", "lite"],
        default="full",
        help="Snapshot profile: 'full' (69.88 GiB with MMseqs2 + Foldseek + ProstT5) or 'lite' (~5.1 GiB DuckDB + BGZF contigs/CDS; sequence/structure queries use live proxy fallback)",
    )
    p.add_argument(
        "--only-prefix",
        action="append",
        default=[],
        help="Optional relative path prefix filter (repeatable), e.g. --only-prefix data/pfam/",
    )
    args = p.parse_args()

    base = args.base_url.rstrip("/")
    dest = Path(args.dest).resolve()
    if not args.dry_run:
        dest.mkdir(parents=True, exist_ok=True)

    with httpx.Client(timeout=60.0, follow_redirects=True) as c:
        if args.version:
            prefix = f"core/{args.version}"
        else:
            r = c.get(f"{base}/LATEST.json")
            r.raise_for_status()
            latest = r.json()
            prefix = latest["prefix"].rstrip("/")
            print(f"Resolved latest version: {latest['latest_version']} ({latest['total_gib']} GiB)")
        mr = c.get(f"{base}/{prefix}/manifest.json")
        mr.raise_for_status()
        manifest = mr.json()

    all_files, all_symlinks = preflight_manifest(manifest, dest, skip_verify=args.skip_verify)

    files, symlinks = select_manifest_subset(
        all_files,
        all_symlinks,
        dest,
        profile=args.profile,
        only_prefixes=tuple(args.only_prefix),
    )

    if args.dry_run:
        cached = 0
        need = 0
        need_bytes = 0
        for entry in files:
            out = safe_dest_path(dest, entry["path"])
            if out.exists() and not out.is_symlink() and out.stat().st_size == entry["size_bytes"]:
                cached += 1
            else:
                need += 1
                need_bytes += entry["size_bytes"]
        print(
            f"Dry run: {len(files)} matched files ({cached} present with matching size, "
            f"{need} to download totaling {need_bytes / (1024**3):.2f} GiB), "
            f"{len(symlinks)} symlinks."
        )
        return

    def fetch_one(entry: dict):
        rel = entry["path"]
        out = safe_dest_path(dest, rel)
        out.parent.mkdir(parents=True, exist_ok=True)
        expected = entry["sha256"]
        if out.exists() and not out.is_symlink() and out.stat().st_size == entry["size_bytes"]:
            if args.skip_verify or sha256_file(out) == expected:
                return f"CACHED {rel}"
        url = f"{base}/{prefix}/{rel}"
        download_and_verify(url, out, entry["size_bytes"], expected, skip_verify=args.skip_verify)
        return f"OK     {rel}"

    with cf.ThreadPoolExecutor(max_workers=args.workers) as ex:
        for msg in ex.map(fetch_one, files):
            print(msg, flush=True)

    for sym in symlinks:
        link = safe_dest_path(dest, sym["link"], allow_symlink_leaf=True)
        target = sym["target"]
        resolved_target = (link.parent / target).resolve()
        if not resolved_target.is_relative_to(dest):
            raise ValueError(f"Symlink target escapes destination: {sym['link']} -> {target}")
        link.parent.mkdir(parents=True, exist_ok=True)
        if link.exists() or link.is_symlink():
            if not link.is_symlink() and link.is_dir():
                raise ValueError(f"Refusing to replace directory with symlink: {link}")
            link.unlink()
        os.symlink(target, link)
    print(f"Restored {len(symlinks)} relative symlinks. Done!")


if __name__ == "__main__":
    main()
