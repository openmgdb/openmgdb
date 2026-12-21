#!/usr/bin/env python3
"""Download and SHA256-verify an open-mgdb Core permissive snapshot from a public/signed R2 base URL."""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import os
from pathlib import Path

import httpx


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description="Pull open-mgdb Core snapshot from Cloudflare R2 HTTPS URL")
    p.add_argument("--base-url", required=True, help="Public R2 base URL, e.g. https://pub-xxx.r2.dev")
    p.add_argument("--dest", default=str(Path.home() / "src/open-mgdb"), help="Destination open-mgdb directory")
    p.add_argument("--version", default=None, help="Specific db_version (defaults to LATEST.json)")
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--skip-verify", action="store_true")
    args = p.parse_args()

    base = args.base_url.rstrip("/")
    dest = Path(args.dest).resolve()
    dest.mkdir(parents=True, exist_ok=True)

    with httpx.Client(timeout=60.0, follow_redirects=True) as c:
        if args.version:
            prefix = f"core/{args.version}"
        else:
            latest = c.get(f"{base}/LATEST.json").json()
            prefix = latest["prefix"].rstrip("/")
            print(f"Resolved latest version: {latest['latest_version']} ({latest['total_gib']} GiB)")
        manifest = c.get(f"{base}/{prefix}/manifest.json").json()

    def fetch_one(entry: dict):
        rel = entry["path"]
        out = dest / rel
        out.parent.mkdir(parents=True, exist_ok=True)
        expected = entry["sha256"]
        if out.exists() and out.stat().st_size == entry["size_bytes"]:
            if args.skip_verify or expected.startswith("skipped") or sha256_file(out) == expected:
                return f"CACHED {rel}"
        url = f"{base}/{prefix}/{rel}"
        tmp = out.with_suffix(out.suffix + ".part")
        with httpx.stream("GET", url, timeout=300.0, follow_redirects=True) as r:
            r.raise_for_status()
            h = hashlib.sha256()
            with tmp.open("wb") as f:
                for chunk in r.iter_bytes(4 * 1024 * 1024):
                    f.write(chunk)
                    h.update(chunk)
        if not args.skip_verify and not expected.startswith("skipped") and h.hexdigest() != expected:
            tmp.unlink(missing_ok=True)
            raise RuntimeError(f"SHA256 mismatch for {rel}")
        tmp.replace(out)
        return f"OK     {rel}"

    with cf.ThreadPoolExecutor(max_workers=args.workers) as ex:
        for msg in ex.map(fetch_one, manifest["files"]):
            print(msg, flush=True)

    for sym in manifest.get("symlinks", []):
        link = dest / sym["link"]
        link.parent.mkdir(parents=True, exist_ok=True)
        if link.exists() or link.is_symlink():
            link.unlink()
        os.symlink(sym["target"], link)
    print(f"Restored {len(manifest.get('symlinks', []))} relative symlinks. Done!")


if __name__ == "__main__":
    main()
