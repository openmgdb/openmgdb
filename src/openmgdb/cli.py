from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import sys
import time

import uvicorn

from .config import load_settings
from .server import build_http_app, create_server
from .telemetry import RunSpec, TelemetryCacheStore


def cmd_serve(args):
    app, _, _, _ = build_http_app(host=args.host, stateless_http=args.stateless)
    uvicorn.run(app, host=args.host, port=args.port, log_level=args.log_level)


def cmd_stdio(args):
    mcp, _, _ = create_server()
    mcp.run(transport="stdio")


def cmd_stats(args):
    s = load_settings()
    store = TelemetryCacheStore(s.telemetry_path)
    if args.run_id:
        res = store.get_run_summary(args.run_id)
        if res is None:
            print(f"Run '{args.run_id}' not found.", file=sys.stderr)
            sys.exit(1)
        print(json.dumps(res, indent=2))
    else:
        print(json.dumps(store.get_global_stats(), indent=2))


def cmd_create_run(args):
    s = load_settings()
    run_id = (args.run_id or "").strip()
    if not run_id or len(run_id) > 100:
        print("Error: --run-id must be 1..100 characters.", file=sys.stderr)
        sys.exit(2)
    if s.strict_eval_only:
        if not s.admin_token:
            print("Error: OPENMGDB_STRICT_EVAL_ONLY=1 requires OPENMGDB_ADMIN_TOKEN.", file=sys.stderr)
            sys.exit(2)
        if not args.locked or not args.issue_token:
            print("Error: OPENMGDB_STRICT_EVAL_ONLY=1 requires --locked and --issue-token.", file=sys.stderr)
            sys.exit(2)
    from .backends import OpenMGDBBackend
    db_v = OpenMGDBBackend(s).db_version
    store = TelemetryCacheStore(s.telemetry_path)
    meta = json.loads(args.metadata) if args.metadata else {}
    ttl_s = max(0, min(31536000, int(args.ttl_seconds)))
    expires_at = (
        (datetime.datetime.now(datetime.timezone.utc) + datetime.timedelta(seconds=ttl_s)).isoformat()
        if ttl_s > 0
        else ""
    )
    blind_salt_fp = hashlib.sha256(s.blind_salt.encode("utf-8")).hexdigest()[:16]
    row, tok = store.create_run(
        RunSpec(
            run_id=run_id,
            model=args.model,
            eval_name=args.eval_name,
            eval_mode=args.eval_mode,
            budget_max_calls=args.max_calls,
            budget_max_compute_ms=args.max_compute_ms,
            blind_mode=args.blind,
            locked=args.locked,
            db_version=db_v,
            strict_eval_only=bool(s.strict_eval_only),
            custom_blind_salt=bool(s.blind_salt and s.blind_salt != "open-mgdb-blind-v1"),
            admin_token_configured=bool(s.admin_token),
            blind_salt_fp=blind_salt_fp,
            expires_at=expires_at,
        ),
        metadata=meta,
        issue_token=args.issue_token,
    )
    row.pop("run_token_hash", None)
    out = {"run": row}
    if tok is not None:
        out["run_token"] = tok
    print(json.dumps(out, indent=2))


def cmd_clear_cache(args):
    s = load_settings()
    store = TelemetryCacheStore(s.telemetry_path)
    include_locked = bool(getattr(args, "include_locked", False))
    deleted = store.clear_cache(tool_name=args.tool, include_locked=include_locked)
    print(json.dumps({"cleared_entries": deleted, "tool": args.tool, "include_locked": include_locked}))


def cmd_smoke_test(args):
    s = load_settings()
    _, backend, store = create_server(s)
    print("=== 1. DB INFO ===")
    info = backend.get_db_info()
    print(json.dumps(info, indent=2))
    if not info.get("local_core_ready"):
        print(
            f"\nLocal Core snapshot not found under {s.root}. "
            "Pull it with `scripts/pull_from_r2.py --dest .` or set OPENMGDB_ROOT.",
            file=sys.stderr,
        )
        sys.exit(1)

    print("\n=== 2. EXPLORE DARK-MATTER CLUSTERS (unannotated, size>=5, dN/dS<=0.4) ===")
    t0 = time.perf_counter()
    dm = backend.explore_clusters(unannotated_only=True, min_size=5, max_dn_ds=0.4, sort_by="size", limit=5)
    print(f"Found {dm['total_matching_clusters']} matching dark-matter clusters in {(time.perf_counter()-t0)*1000:.1f}ms")
    for c in dm["clusters"]:
        print(" ", c["cluster_id"], "size=", c["size"], "domains=", c["domains"], "dN/dS=", c["dn_ds"], "rep=", c["rep_protein_id"])

    if not dm["clusters"]:
        dm = backend.explore_clusters(min_size=3, limit=5)
    sample_cid = dm["clusters"][0]["cluster_id"]
    sample_pid = dm["clusters"][0]["rep_protein_id"]

    print(f"\n=== 3. FAMILY DETAILS ({sample_cid}) ===")
    t0 = time.perf_counter()
    fam = backend.get_protein_family(sample_cid, max_members=5)
    print(f"Loaded family in {(time.perf_counter()-t0)*1000:.1f}ms: size={fam['size']}, domains={fam['domains']}, dN/dS={fam['selection']['dn_ds']}")

    print(f"\n=== 4. GENOMIC NEIGHBORHOOD ({sample_pid}) ===")
    t0 = time.perf_counter()
    nb = backend.get_genomic_neighborhood(sample_pid, window_genes=4, include_dna=True, dna_flank_bp=200)
    print(f"Loaded {nb['neighbor_count']} neighbors + {nb.get('dna_window', {}).get('length_bp', 0)}bp DNA in {(time.perf_counter()-t0)*1000:.1f}ms")

    print(f"\n=== 5. MMSEQS2 SEQUENCE SEARCH ({sample_pid}) ===")
    t0 = time.perf_counter()
    sr = backend.search_sequence(sample_pid, max_hits=5)
    print(f"MMseqs2 returned {sr['hit_count']} hits in {(time.perf_counter()-t0)*1000:.1f}ms")
    for h in sr["hits"][:3]:
        print(" ", h["protein_id"], h["cluster_id"], "fident=", h["fident"], "evalue=", h["evalue"], h.get("organism_name", ""))

    print(f"\n=== 6. FOLDSEEK + PROSTT5 3D STRUCTURE SEARCH ({sample_pid}) ===")
    t0 = time.perf_counter()
    st = backend.search_structure(sample_pid, target_db="all", max_hits=5)
    print(f"Foldseek+ProstT5 returned {st['hit_count']} hits across {st['searched_dbs']} in {(time.perf_counter()-t0)*1000:.1f}ms")
    for h in st["hits"][:5]:
        print(" ", h["target_db"], h["target_id"], "TM=", h["alntmscore"], "prob=", h["prob"], "evalue=", h["evalue"])

    print("\n=== 7. BLIND MODE CHECK ===")
    blind_det = backend.get_protein_details(sample_pid, blind_mode=True)
    assert "organism_name" not in blind_det and "product" not in blind_det and blind_det["contig_id"].startswith("CONTIG_")
    print("Blind mode redaction PASSED:", blind_det["protein_id"], blind_det["contig_id"], blind_det["assembly_accession"])


def main():
    p = argparse.ArgumentParser(prog="openmgdb")
    sub = p.add_subparsers(dest="cmd", required=True)

    ps = sub.add_parser("serve", help="Run Streamable HTTP MCP + REST telemetry server")
    ps.add_argument("--host", default="127.0.0.1")
    ps.add_argument("--port", type=int, default=8765)
    ps.add_argument("--stateless", action="store_true")
    ps.add_argument("--log-level", default="info")
    ps.set_defaults(func=cmd_serve)

    pst = sub.add_parser("stdio", help="Run MCP server over stdio")
    pst.set_defaults(func=cmd_stdio)

    pstat = sub.add_parser("stats", help="Show telemetry & cache stats")
    pstat.add_argument("--run-id", default=None)
    pstat.set_defaults(func=cmd_stats)

    pcr = sub.add_parser("create-run", help="Pre-register an eval run with fixed budgets")
    pcr.add_argument("--run-id", required=True)
    pcr.add_argument("--model", default="unknown")
    pcr.add_argument("--eval-name", default="eval")
    pcr.add_argument("--max-calls", type=int, default=0)
    pcr.add_argument("--max-compute-ms", type=int, default=0)
    pcr.add_argument("--blind", action="store_true")
    pcr.add_argument("--eval-mode", default="local-only", choices=["local-only", "permissive-only", "full-coverage"])
    pcr.add_argument("--locked", action="store_true")
    pcr.add_argument("--issue-token", action="store_true")
    pcr.add_argument("--ttl-seconds", type=int, default=0)
    pcr.add_argument("--metadata", default="{}")
    pcr.set_defaults(func=cmd_create_run)

    pcc = sub.add_parser("clear-cache", help="Clear cached tool responses from telemetry.sqlite (preserves locked eval provenance by default)")
    pcc.add_argument("--tool", default=None, help="Optional single tool name to clear")
    pcc.add_argument("--include-locked", action="store_true", help="Also delete cache entries referenced by locked eval runs")
    pcc.set_defaults(func=cmd_clear_cache)

    psm = sub.add_parser("smoke-test", help="Run end-to-end backend smoke tests")
    psm.set_defaults(func=cmd_smoke_test)

    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
