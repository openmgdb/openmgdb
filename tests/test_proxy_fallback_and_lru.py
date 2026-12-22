"""Offline CI tests for zero-download proxy fallbacks, lite-profile hybrid mode, bounded LRU cache, and R2 profiles."""
from __future__ import annotations

import importlib.util
from pathlib import Path
from unittest.mock import patch

import httpx
from starlette.testclient import TestClient

from conftest import build_populated_core, make_settings, mcp_call
from openmgdb.server import build_http_app
from openmgdb.telemetry import RunSpec, TelemetryCacheStore, make_cache_key
from test_mcp_tiers_live_mocked import _make_upstream_router, _patched_httpx_client


def _make_fallback_router():
    base_router, state = _make_upstream_router()
    outbound_calls: list[str] = []

    sample_ft = (
        ">Feature ref|NC_000913.3|\n"
        "10\t129\tCDS\n"
        "\t\t\tproduct\tupstream enzyme <bad>\n"
        "\t\t\tlocus_tag\tb0001\n"
        "\t\t\tprotein_id\tref|NP_414541.1|\n"
        "150\t329\tCDS\n"
        "\t\t\tproduct\tthr operon leader peptide\n"
        "\t\t\tlocus_tag\tb0002\n"
        "\t\t\tprotein_id\tref|NP_414542.1|\n"
        "500\t381\tCDS\n"
        "\t\t\tproduct\treverse strand protein\n"
        "\t\t\tlocus_tag\tb0003\n"
        "\t\t\tprotein_id\tref|NP_414543.1|\n"
    )
    sample_ipg = (
        "Id\tSource\tNucleotide Accession\tStart\tStop\tStrand\tProtein\tProtein Name\tOrganism\tStrain\tAssembly\n"
        "1\tINSDC\tU00096.3\t150\t329\t+\tAAC73112.1\tthrL\tEscherichia coli\tK-12\tGCA_000005845.2\n"
        "1\tRefSeq\tNC_000913.3\t150\t329\t+\tNP_414542.1\tthr operon leader peptide\tEscherichia coli K-12\tK-12\tGCF_000005845.2\n"
    )

    def router(req: httpx.Request) -> httpx.Response:
        outbound_calls.append(f"{req.method} {req.url}")
        host = req.url.host
        path = req.url.path

        if host == "eutils.ncbi.nlm.nih.gov" and path.endswith("/efetch.fcgi"):
            db = req.url.params.get("db")
            rettype = req.url.params.get("rettype")
            ident = req.url.params.get("id", "")
            if db == "protein" and rettype == "fasta":
                if ident == "MISSING_PROT":
                    return httpx.Response(200, text="", request=req)
                return httpx.Response(
                    200,
                    text=">NP_414542.1 thr operon leader peptide <tag> [Escherichia coli K-12]\nMKRISTTITTTITITTGNGAG\n",
                    request=req,
                )
            if db == "protein" and rettype == "ipg":
                return httpx.Response(200, text=sample_ipg, request=req)
            if db == "nuccore" and rettype == "fasta":
                dna = "ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGA" * 12  # 600 bp
                return httpx.Response(200, text=f">NC_000913.3:1-600 Escherichia coli K-12\n{dna}\n", request=req)
            if db == "nuccore" and rettype == "ft":
                return httpx.Response(200, text=sample_ft, request=req)

        if host == "rest.uniprot.org" and path.startswith("/uniref"):
            uniref_entry = {
                "id": "UniRef50_P0A799",
                "name": "Cluster: Phosphoglycerate kinase",
                "memberCount": 42,
                "commonTaxon": {"scientificName": "Bacteria"},
                "representativeMember": {
                    "memberId": "P0A799",
                    "organismName": "Escherichia coli",
                    "sequenceLength": 30,
                    "proteinName": "Phosphoglycerate kinase",
                    "sequence": {"value": "MSVIKMTDLDLAGKRVFIRADLNVPVKDGK"},
                },
                "members": [
                    {
                        "memberId": "P0A799",
                        "organismName": "Escherichia coli",
                        "sequenceLength": 30,
                        "proteinName": "Phosphoglycerate kinase",
                    },
                    {
                        "memberId": "Q8Z2Z1",
                        "organismName": "Salmonella enterica",
                        "sequenceLength": 30,
                        "proteinName": "Phosphoglycerate kinase",
                    },
                ],
            }
            if path == "/uniref/UniRef50_P0A799.json":
                return httpx.Response(200, json=uniref_entry, request=req)
            if path == "/uniref/search":
                return httpx.Response(200, json={"results": [uniref_entry]}, request=req)

        if host == "search.foldseek.com" and path == "/api/ticket":
            # Assert Tier 0 fallback NEVER requests ShareAlike mgnify_esm30
            body_txt = req.content.decode("utf-8", errors="replace")
            assert "mgnify_esm30" not in body_txt, f"Tier 0 permissive fallback must not request CC BY-SA DB: {body_txt}"
            return httpx.Response(200, json={"id": "TICKET_01", "status": "PENDING"}, request=req)

        return base_router(req)

    return router, outbound_calls


def test_zero_download_proxy_fallbacks_and_fail_closed_eval_modes(tmp_path: Path):
    # Completely empty OPENMGDB_ROOT (0 GiB downloaded)
    s = make_settings(tmp_path, cache_max_bytes=16 * 1024 * 1024)
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=s)
    router, outbound = _make_fallback_router()
    hdr = {"X-Eval-Run-Id": "zero-dl-run", "X-Eval-Mode": "permissive-only"}

    with (
        patch("openmgdb.proxies.httpx.Client", side_effect=_patched_httpx_client(router)),
        patch("openmgdb.proxies.time.sleep", return_value=None),
    ):
        with TestClient(app, base_url="http://127.0.0.1:8765") as client:
            h = client.get("/health").json()
            assert h["local_core_ready"] is False
            assert h["lite_core_ready"] is False
            assert h["proxy_fallback_ready"] is True
            assert h["cache_max_bytes"] == 16 * 1024 * 1024

            # 1) search_sequence falls back to EBI HMMER (resolves UniProt accession first) + caches
            s1 = mcp_call(client, hdr, "search_sequence", {"query": "P0A799", "max_hits": 5})
            assert s1["resolved_from"] == "P0A799" and s1["hit_count"] == 1
            assert s1["fallback_backend"] == "ebi_hmmer"
            assert "<" not in s1["hits"][0]["description"]
            assert s1["_provenance"]["execution_mode"] == "live_proxy_fallback"
            assert s1["_provenance"]["tier"] == "tier1_permissive_live"
            assert s1["_provenance"]["cached_locally"] is True
            assert s1["_provenance"]["redistributable_in_core_r2"] is False
            s2 = mcp_call(client, hdr, "search_sequence", {"query": "P0A799", "max_hits": 5})
            assert s2["_telemetry"]["cache_hit"] is True

            # 2) search_structure falls back to permissive-only remote Foldseek (works even in permissive-only!)
            st1 = mcp_call(client, hdr, "search_structure", {"query": "1CRN", "target_db": "fast", "max_hits": 5})
            assert st1["fallback_backend"] == "foldseek_remote_permissive"
            assert st1["searched_dbs"] == ["pdb100", "afdb_swissprot", "cath50"]
            assert st1["hit_count"] == 1 and st1["_provenance"]["execution_mode"] == "live_proxy_fallback"
            assert st1["_provenance"]["cached_locally"] is True
            st2 = mcp_call(client, hdr, "search_structure", {"query": "1CRN", "target_db": "fast", "max_hits": 5})
            assert st2["_telemetry"]["cache_hit"] is True

            # 3) get_protein_details falls back to UniProt & NCBI efetch (and explains MGP IDs cleanly)
            du = mcp_call(client, hdr, "get_protein_details", {"protein_id": "P0A799"})
            assert du["found"] is True and du["fallback_backend"] == "uniprot" and du["has_pfam"] is True
            dn = mcp_call(client, hdr, "get_protein_details", {"protein_id": "NP_414542.1"})
            assert dn["found"] is True and dn["fallback_backend"] == "ncbi_efetch"
            assert dn["organism_name"] == "Escherichia coli K-12" and "<" not in dn["product"]
            dm = mcp_call(client, hdr, "get_protein_details", {"protein_id": "MGP00000001"})
            assert dm["found"] is False and "--profile lite" in dm["error"]

            # 4) get_contig_dna falls back to NCBI nuccore efetch (fasta + feature table)
            cd = mcp_call(client, hdr, "get_contig_dna", {"contig_id": "NC_000913.3", "start": 1, "end": 600})
            assert cd["found"] is True and cd["fallback_backend"] == "ncbi_efetch_nuccore"
            assert cd["window_length_bp"] == 600 and len(cd["genes_in_window"]) == 3
            assert cd["genes_in_window"][1]["protein_id"] == "NP_414542.1"
            assert cd["genes_in_window"][2]["strand"] == "-"

            # 5) get_genomic_neighborhood falls back to NCBI IPG (prefers RefSeq) + nuccore ft + DNA
            nb = mcp_call(client, hdr, "get_genomic_neighborhood", {"protein_id": "NP_414542.1", "include_dna": True})
            assert nb["found"] is True and nb["fallback_backend"] == "ncbi_ipg_nuccore"
            assert nb["contig"]["contig_id"] == "NC_000913.3"
            assert nb["neighbor_count"] == 3 and nb["neighbors"][1]["is_query"] is True
            assert nb["dna_window"]["length_bp"] == 600

            # 6) get_protein_family falls back to UniRef50 (direct & by UniProt acc) and InterPro
            f1 = mcp_call(client, hdr, "get_protein_family", {"cluster_or_protein_id": "UniRef50_P0A799", "include_sequences": True})
            assert f1["found"] is True and f1["size"] == 42 and f1["members"][0]["aa_seq"].startswith("MSVIK")
            f2 = mcp_call(client, hdr, "get_protein_family", {"cluster_or_protein_id": "P0A799"})
            assert f2["found"] is True and f2["cluster_id"] == "UniRef50_P0A799"
            f3 = mcp_call(client, hdr, "get_protein_family", {"cluster_or_protein_id": "PF00078"})
            assert f3["found"] is True and f3["fallback_backend"] == "interpro"

            # 7) explore_clusters has no live REST equivalent -> returns clear --profile lite error
            ex = mcp_call(client, hdr, "explore_clusters", {"limit": 1})
            assert ex.get("ok") is False and "--profile lite" in ex.get("error", "")

            # --- FAIL-CLOSED INVARIANT: local-only and blind_mode=1 MUST NOT make external HTTP calls ---
            before = len(outbound)
            h_local = {"X-Eval-Run-Id": "fail-closed-local", "X-Eval-Mode": "local-only"}
            assert mcp_call(client, h_local, "get_protein_details", {"protein_id": "P0A799"}).get("ok") is False
            assert mcp_call(client, h_local, "search_sequence", {"query": "P0A799"}).get("ok") is False
            assert mcp_call(client, h_local, "search_structure", {"query": "1CRN"}).get("ok") is False

            h_blind = {"X-Eval-Run-Id": "fail-closed-blind", "X-Eval-Mode": "full-coverage", "X-Eval-Blind": "1"}
            b_ext = mcp_call(client, h_blind, "get_protein_details", {"protein_id": "P0A799"})
            assert b_ext.get("found") is False and b_ext["_provenance"]["execution_mode"] == "local_core"
            assert mcp_call(client, h_blind, "get_protein_details", {"protein_id": "MGP00000001"}).get("ok") is False
            assert mcp_call(client, h_blind, "search_sequence", {"query": "P0A799"}).get("ok") is False
            assert len(outbound) == before, f"Unexpected outbound calls in local-only/blind mode: {outbound[before:]}"


def test_lite_profile_hybrid_local_plus_proxy_cache_isolation(tmp_path: Path):
    """With lite core (DuckDB + contigs, no MMseqs2/Foldseek), DB tools run locally while search falls back cleanly."""
    s = build_populated_core(tmp_path)
    # Remove MMseqs2 & Foldseek indexes to simulate --profile lite
    s.mmseqs_proteins_db.unlink()
    s.mmseqs_reps_db.unlink()
    for p in (s.foldseek_pdb_db, s.foldseek_afdb_sp_db, s.foldseek_cath50_db, s.foldseek_bfvd_db):
        p.unlink()

    app, _, _, _ = build_http_app(host="127.0.0.1", settings=s)
    router, _ = _make_fallback_router()
    hdr = {"X-Eval-Run-Id": "lite-hybrid"}

    with (
        patch("openmgdb.proxies.httpx.Client", side_effect=_patched_httpx_client(router)),
        patch("openmgdb.proxies.time.sleep", return_value=None),
    ):
        with TestClient(app, base_url="http://127.0.0.1:8765") as client:
            h = client.get("/health").json()
            assert h["lite_core_ready"] is True and h["local_core_ready"] is False

            # DuckDB tool runs locally
            det = mcp_call(client, hdr, "get_protein_details", {"protein_id": "MGP00000001"})
            assert det["found"] is True and det["_provenance"]["execution_mode"] == "local_core"

            # search_sequence runs via live proxy fallback and caches under :proxy_fallback version
            seq_fb = mcp_call(client, hdr, "search_sequence", {"query": "ACDEFGHIKLMNPQRSTVWY"})
            assert seq_fb["fallback_backend"] == "ebi_hmmer"
            assert seq_fb["_provenance"]["execution_mode"] == "live_proxy_fallback"

            # Now user installs local MMseqs2 index -> MUST immediately serve local MMseqs2, NOT stale proxy cache!
            s.mmseqs_proteins_db.write_bytes(b"mock-mmseqs-proteins")
            seq_local = mcp_call(client, hdr, "search_sequence", {"query": "ACDEFGHIKLMNPQRSTVWY"})
            assert "fallback_backend" not in seq_local
            assert seq_local["_provenance"]["execution_mode"] == "local_core"
            assert seq_local["hit_count"] == 3


def test_bounded_lru_cache_eviction_and_locked_run_protection(tmp_path: Path):
    # Tiny 500-byte cache cap to deterministically verify LRU eviction & locked-run protection
    store = TelemetryCacheStore(tmp_path / "db/telemetry.sqlite", max_cache_bytes=500)

    # Register a locked run referencing k_locked
    locked_row, _ = store.create_run(RunSpec(run_id="locked-r1", locked=True, budget_max_calls=5), issue_token=True)
    k_locked = make_cache_key("v1", "explore_clusters", {"k": "locked"}, False, "")
    cid = store.reserve_call(
        run_row=locked_row, tool_name="explore_clusters", cache_key=k_locked, args={"k": "locked"},
        db_version="v1", eval_mode="local-only", blind_mode=False, billable=True,
    )
    store.cache_put(k_locked, "v1", "explore_clusters", {"k": "locked"}, {"data": "L" * 180}, 10.0)
    store.finalize_call(cid, run_id="locked-r1", cache_hit=False, backend_ms=10.0, served_ms=11.0, billed_compute_ms=10.0, result_bytes=200, result_count=1, status="ok")

    k_a = make_cache_key("v1", "lookup_uniprot", {"k": "a"}, False, "")
    k_b = make_cache_key("v1", "lookup_uniprot", {"k": "b"}, False, "")
    k_c = make_cache_key("v1", "lookup_uniprot", {"k": "c"}, False, "")

    store.cache_put(k_a, "v1", "lookup_uniprot", {"k": "a"}, {"data": "A" * 140}, 5.0)
    store.cache_put(k_b, "v1", "lookup_uniprot", {"k": "b"}, {"data": "B" * 140}, 5.0)
    # Touch k_a so k_b becomes the least-recently-used unlocked key
    assert store.cache_get(k_a) is not None

    # Adding k_c pushes total > 500 bytes -> MUST evict k_b (LRU) while keeping k_locked and k_a!
    store.cache_put(k_c, "v1", "lookup_uniprot", {"k": "c"}, {"data": "C" * 140}, 5.0)
    assert store.cache_get(k_locked) is not None, "Locked eval cache evidence must NEVER be evicted!"
    assert store.cache_get(k_c) is not None
    assert store.cache_get(k_a) is not None
    assert store.cache_get(k_b) is None, "LRU unlocked entry k_b should have been evicted"

    g = store.get_global_stats()
    assert g["cache"]["max_bytes"] == 500
    assert g["cache"]["payload_bytes"] <= 500


def test_pull_from_r2_lite_and_full_profiles(tmp_path: Path):
    script_path = Path(__file__).resolve().parent.parent / "scripts/pull_from_r2.py"
    spec = importlib.util.spec_from_file_location("pull_from_r2_prof", script_path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    good_sha = "b" * 64
    manifest = {
        "files": [
            {"path": "LICENSE", "size_bytes": 10, "sha256": good_sha},
            {"path": "db/open_mgdb.duckdb", "size_bytes": 100, "sha256": good_sha},
            {"path": "db/contigs.fna.bgz", "size_bytes": 50, "sha256": good_sha},
            {"path": "db/contigs.fna.bgz.fai", "size_bytes": 10, "sha256": good_sha},
            {"path": "db/mmseqs/proteins_db", "size_bytes": 500, "sha256": good_sha},
            {"path": "data/structures/pdb", "size_bytes": 400, "sha256": good_sha},
        ],
        "symlinks": [
            {"link": "data/structures/pdb_alias", "target": "pdb"},
        ],
    }
    all_files, all_syms = mod.preflight_manifest(manifest, tmp_path)

    full_f, full_s = mod.select_manifest_subset(all_files, all_syms, tmp_path, profile="full")
    assert len(full_f) == 6 and len(full_s) == 1

    lite_f, lite_s = mod.select_manifest_subset(all_files, all_syms, tmp_path, profile="lite")
    assert {e["path"] for e in lite_f} == {"LICENSE", "db/open_mgdb.duckdb", "db/contigs.fna.bgz", "db/contigs.fna.bgz.fai"}
    assert lite_s == []  # No dangling symlink into excluded data/structures/
