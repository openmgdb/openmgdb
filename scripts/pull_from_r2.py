#!/usr/bin/env python3
"""Download and SHA256-verify an openmgdb Core permissive snapshot from a public/signed R2 base URL."""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import os
import time
from pathlib import Path

import httpx

DEFAULT_BASE_URL = "https://data.openmgdb.com"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def safe_dest_path(dest: Path, rel: str) -> Path:
    if not rel or rel.startswith("/") or rel.startswith("\\"):
        raise ValueError(f"Unsafe manifest path: {rel!r}")
    parts = Path(rel).parts
    if any(part in ("..", "") for part in parts):
        raise ValueError(f"Unsafe manifest path traversal: {rel!r}")
    out = dest.joinpath(*parts)
    if not out.parent.resolve().is_relative_to(dest):
        raise ValueError(f"Manifest path escapes destination: {rel!r}")
    return out


def download_with_retry(url: str, tmp: Path, expected_size: int, max_attempts: int = 4) -> None:
    timeout = httpx.Timeout(connect=30.0, read=180.0, write=30.0, pool=30.0)
    for attempt in range(1, max_attempts + 1):
        try:
            offset = tmp.stat().st_size if tmp.exists() else 0
            if offset == expected_size and expected_size > 0:
                return
            if offset > expected_size:
                tmp.unlink(missing_ok=True)
                offset = 0
            headers = {"Range": f"bytes={offset}-"} if offset > 0 else {}
            with httpx.stream("GET", url, headers=headers, timeout=timeout, follow_redirects=True) as r:
                if r.status_code in (429, 500, 502, 503, 504):
                    raise httpx.HTTPStatusError(f"Transient HTTP {r.status_code}", request=r.request, response=r)
                r.raise_for_status()
                if offset > 0 and r.status_code == 206:
                    mode = "ab"
                else:
                    mode = "wb"
                with tmp.open(mode) as f:
                    for chunk in r.iter_bytes(4 * 1024 * 1024):
                        f.write(chunk)
            return
        except (httpx.HTTPError, OSError) as exc:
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

    prefixes = tuple(args.only_prefix)
    files = [
        e for e in manifest["files"]
        if not prefixes or e["path"].startswith(prefixes)
    ]
    symlinks = [
        s for s in manifest.get("symlinks", [])
        if not prefixes or s["link"].startswith(prefixes)
    ]

    if args.dry_run:
        cached = 0
        need = 0
        need_bytes = 0
        for entry in files:
            out = safe_dest_path(dest, entry["path"])
            if out.exists() and out.stat().st_size == entry["size_bytes"]:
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
        if out.exists() and out.stat().st_size == entry["size_bytes"]:
            if args.skip_verify or expected.startswith("skipped") or sha256_file(out) == expected:
                return f"CACHED {rel}"
        url = f"{base}/{prefix}/{rel}"
        tmp = out.with_name(out.name + ".part")
        download_with_retry(url, tmp, entry["size_bytes"])
        actual_size = tmp.stat().st_size
        if actual_size != entry["size_bytes"]:
            tmp.unlink(missing_ok=True)
            raise RuntimeError(f"Size mismatch for {rel}: got {actual_size}, expected {entry['size_bytes']}")
        if not args.skip_verify and not expected.startswith("skipped"):
            actual_sha = sha256_file(tmp)
            if actual_sha != expected:
                tmp.unlink(missing_ok=True)
                raise RuntimeError(f"SHA256 mismatch for {rel}: got {actual_sha}, expected {expected}")
        tmp.replace(out)
        return f"OK     {rel}"

    with cf.ThreadPoolExecutor(max_workers=args.workers) as ex:
        for msg in ex.map(fetch_one, files):
            print(msg, flush=True)

    for sym in symlinks:
        link = safe_dest_path(dest, sym["link"])
        target = sym["target"]
        if os.path.isabs(target):
            raise ValueError(f"Refusing absolute symlink target: {target!r}")
        resolved_target = (link.parent / target).resolve()
        if not resolved_target.is_relative_to(dest):
            raise ValueError(f"Symlink target escapes destination: {sym['link']} -> {target}")
        link.parent.mkdir(parents=True, exist_ok=True)
        if link.exists() or link.is_symlink():
            link.unlink()
        os.symlink(target, link)
    print(f"Restored {len(symlinks)} relative symlinks. Done!")


if __name__ == "__main__":
    main()
