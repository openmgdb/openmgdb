"""Comprehensive offline CI tests for all 8 Tier 0 MCP tools, blind redaction, caching, and budgets."""
from __future__ import annotations

from pathlib import Path

from starlette.testclient import TestClient

from conftest import ALL_EXPECTED_TOOLS, build_populated_core, mcp_call, mcp_list_tools
from openmgdb.server import build_http_app


def test_mcp_lists_exact_23_tools(core_settings):
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=core_settings)
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        tools = mcp_list_tools(client)
    assert len(tools) == 23
    assert tools == ALL_EXPECTED_TOOLS


def test_explore_clusters_filters_sorting_and_blind(core_settings):
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=core_settings)
    hdr = {"X-Eval-Run-Id": "t0-explore"}
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        # Dark-matter purifying clusters
        dm = mcp_call(client, hdr, "explore_clusters", {"unannotated_only": True, "min_size": 5, "max_dn_ds": 0.4})
        assert dm["total_matching_clusters"] == 1
        assert dm["clusters"][0]["cluster_id"] == "MGC0000002"
        assert dm["clusters"][0]["max_rel_date"] == "2025-06-01"
        assert dm["_provenance"]["tier"] == "tier0_local_permissive"
        assert dm["_provenance"]["redistributable_in_core_r2"] is True

        # Cross-domain + Eukaryota + pfam_contains + length bounds
        cd = mcp_call(
            client,
            hdr,
            "explore_clusters",
            {
                "domain": "Eukaryota",
                "cross_domain_only": True,
                "pfam_contains": "pkinase",
                "min_size": 1,
                "max_size": 4,
                "min_genera": 2,
                "min_len": 45,
                "max_len": 55,
            },
        )
        assert cd["returned"] == 1 and cd["clusters"][0]["cluster_id"] == "MGC0000001"

        # min_dn_ds + release_after / release_before
        hi = mcp_call(
            client,
            hdr,
            "explore_clusters",
            {"min_size": 1, "min_dn_ds": 1.5, "release_after": "2024-01-01", "release_before": "2024-12-31"},
        )
        assert hi["returned"] == 1 and hi["clusters"][0]["cluster_id"] == "MGC0000003"

        # All sort_by modes + pagination
        for sort_key, first_cid in [
            ("size", "MGC0000002"),
            ("genera", "MGC0000002"),
            ("dn_ds_asc", "MGC0000001"),
            ("dn_ds_desc", "MGC0000003"),
            ("length_desc", "MGC0000001"),
            ("cluster_id", "MGC0000001"),
        ]:
            res = mcp_call(client, hdr, "explore_clusters", {"min_size": 1, "sort_by": sort_key, "limit": 2})
            assert res["clusters"][0]["cluster_id"] == first_cid

        page2 = mcp_call(client, hdr, "explore_clusters", {"min_size": 1, "sort_by": "cluster_id", "limit": 2, "offset": 2})
        assert [c["cluster_id"] for c in page2["clusters"]] == ["MGC0000003", "MGC0000004"]

        # Invalid domain and sort_by rejected cleanly
        bad_dom = mcp_call(client, hdr, "explore_clusters", {"domain": "Aliens"})
        assert bad_dom.get("ok") is False and "domain" in bad_dom.get("error", "")
        bad_sort = mcp_call(client, hdr, "explore_clusters", {"sort_by": "invalid_col"})
        assert bad_sort.get("ok") is False and "sort_by" in bad_sort.get("error", "")

        # Blind mode omits max_rel_date and ignores release_after/release_before
        blind_hdr = {"X-Eval-Run-Id": "t0-explore-blind", "X-Eval-Blind": "1"}
        bl = mcp_call(
            client,
            blind_hdr,
            "explore_clusters",
            {"min_size": 1, "release_after": "2099-01-01", "sort_by": "cluster_id"},
        )
        assert bl["total_matching_clusters"] == 4
        assert all("max_rel_date" not in c for c in bl["clusters"])


def test_get_protein_details_and_blind_redaction(core_settings):
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=core_settings)
    hdr = {"X-Eval-Run-Id": "t0-details"}
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        # Lookup by MGP ID with CDS via samtools faidx shim
        det = mcp_call(client, hdr, "get_protein_details", {"protein_id": "MGP00000001", "include_cds": True})
        assert det["found"] is True
        assert det["protein_id"] == "MGP00000001"
        assert det["refseq_acc"] == "WP_000000001.1"
        assert det["contig_id"] == "NZ_BACT_01"
        assert det["organism_name"] == "Escherichia coli K12"
        assert "<" not in det["product"]
        assert len(det["pfam_hits"]) == 1 and det["pfam_hits"][0]["pfam_acc"] == "PF00069"
        assert det["cds_nt_seq"] == "ATGGCT" * 25

        # Lookup by RefSeq accession succeeds in normal mode
        by_ref = mcp_call(client, hdr, "get_protein_details", {"protein_id": "WP_000000001.1"})
        assert by_ref["found"] is True and by_ref["protein_id"] == "MGP00000001"

        # Unknown protein returns found=False
        miss = mcp_call(client, hdr, "get_protein_details", {"protein_id": "MGP99999999"})
        assert miss["found"] is False

        # Blind mode anonymizes contig/genome, strips metadata, and refuses RefSeq lookup
        bhdr = {"X-Eval-Run-Id": "t0-details-blind", "X-Eval-Blind": "1"}
        bdet = mcp_call(client, bhdr, "get_protein_details", {"protein_id": "MGP00000001", "include_cds": True})
        assert bdet["found"] is True
        assert bdet["contig_id"].startswith("CONTIG_")
        assert bdet["assembly_accession"].startswith("GENOME_")
        for forbidden in ("organism_name", "product", "refseq_acc", "locus_tag", "genus", "seq_rel_date", "host"):
            assert forbidden not in bdet
        assert bdet["cds_nt_seq"] == "ATGGCT" * 25

        bref = mcp_call(client, bhdr, "get_protein_details", {"protein_id": "WP_000000001.1"})
        assert bref["found"] is False


def test_get_protein_family_and_blind_redaction(core_settings):
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=core_settings)
    hdr = {"X-Eval-Run-Id": "t0-family"}
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        # Lookup by cluster ID with sequences
        fam = mcp_call(client, hdr, "get_protein_family", {"cluster_or_protein_id": "MGC0000001", "include_sequences": True})
        assert fam["found"] is True and fam["size"] == 3 and fam["is_cross_domain"] is True
        assert fam["members"][0]["protein_id"] == "MGP00000001" and fam["members"][0]["is_representative"] is True
        assert all("aa_seq" in m for m in fam["members"])
        assert len(fam["top_genera"]) == 3
        assert fam["release_date_range"] == ["2022-03-01", "2025-06-01"]

        # Lookup by protein ID and RefSeq accession
        by_pid = mcp_call(client, hdr, "get_protein_family", {"cluster_or_protein_id": "MGP00000002"})
        assert by_pid["found"] is True and by_pid["cluster_id"] == "MGC0000001"
        by_ref = mcp_call(client, hdr, "get_protein_family", {"cluster_or_protein_id": "WP_000000003.1"})
        assert by_ref["found"] is True and by_ref["cluster_id"] == "MGC0000001"

        # Missing cluster
        assert mcp_call(client, hdr, "get_protein_family", {"cluster_or_protein_id": "MGC9999999"})["found"] is False

        # Blind mode redacts genera, dates, and member metadata, and rejects RefSeq lookup
        bhdr = {"X-Eval-Run-Id": "t0-family-blind", "X-Eval-Blind": "1"}
        bfam = mcp_call(client, bhdr, "get_protein_family", {"cluster_or_protein_id": "MGC0000001"})
        assert bfam["found"] is True
        assert "top_genera" not in bfam and "release_date_range" not in bfam
        for m in bfam["members"]:
            assert m["contig_id"].startswith("CONTIG_")
            assert m["assembly_accession"].startswith("GENOME_")
            for forbidden in ("organism_name", "genus", "product", "refseq_acc", "seq_rel_date"):
                assert forbidden not in m
        assert mcp_call(client, bhdr, "get_protein_family", {"cluster_or_protein_id": "WP_000000003.1"})["found"] is False


def test_get_genomic_neighborhood_linear_circular_and_blind(core_settings):
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=core_settings)
    hdr = {"X-Eval-Run-Id": "t0-nb"}
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        # Linear contig neighborhood with overlapping and gapped genes + DNA window
        nb = mcp_call(
            client,
            hdr,
            "get_genomic_neighborhood",
            {"protein_id": "MGP00000001", "window_genes": 5, "include_dna": True, "dna_flank_bp": 5},
        )
        assert nb["found"] is True and nb["neighbor_count"] == 4
        assert "<" not in nb["contig"]["description"]
        # Gene 0: 10..60, Gene 1: 51..200 -> overlap intergenic = 51 - 60 - 1 = -10
        assert nb["neighbors"][0]["intergenic_bp_from_prev"] is None
        assert nb["neighbors"][1]["is_query"] is True and nb["neighbors"][1]["intergenic_bp_from_prev"] == -10
        # Gene 2: 230..350 -> gap = 230 - 200 - 1 = 29
        assert nb["neighbors"][2]["intergenic_bp_from_prev"] == 29
        assert nb["dna_window"]["start"] == 5 and nb["dna_window"]["end"] == 495
        assert nb["dna_window"]["wraps_origin"] is False
        assert nb["dna_window"]["length_bp"] == 491

        # Circular contig wrap-around (NZ_ARCH_CIRC len=300; gene 250..295; flank=30 -> 220..325 wraps origin)
        circ = mcp_call(
            client,
            hdr,
            "get_genomic_neighborhood",
            {"protein_id": "MGP00000010", "window_genes": 2, "include_dna": True, "dna_flank_bp": 30},
        )
        assert circ["found"] is True and circ["contig"]["is_circular"] is True
        win = circ["dna_window"]
        assert win["wraps_origin"] is True
        assert win["start"] == 220 and win["end"] == 325
        # Expected: bases 220..300 (81 bp) + bases 1..25 (25 bp) = 106 bp
        arch_seq = ("AAAAACCCCC" * 25) + ("GGGGGTTTTT" * 5)
        assert win["sequence"] == arch_seq[219:300] + arch_seq[0:25]
        assert win["length_bp"] == 106

        # Blind mode anonymizes contig/assembly and hides organism/product/refseq
        bhdr = {"X-Eval-Run-Id": "t0-nb-blind", "X-Eval-Blind": "1"}
        bnb = mcp_call(client, bhdr, "get_genomic_neighborhood", {"protein_id": "MGP00000001", "include_dna": True})
        assert bnb["contig"]["contig_id"].startswith("CONTIG_")
        assert bnb["contig"]["assembly_accession"].startswith("GENOME_")
        assert "organism_name" not in bnb["contig"] and "description" not in bnb["contig"]
        assert all("product" not in n and "refseq_acc" not in n for n in bnb["neighbors"])


def test_get_contig_dna_and_blind_restriction(core_settings):
    app, _, backend, _ = build_http_app(host="127.0.0.1", settings=core_settings)
    hdr = {"X-Eval-Run-Id": "t0-contig"}
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        dna = mcp_call(client, hdr, "get_contig_dna", {"contig_id": "NZ_BACT_01", "start": 1, "end": 220, "include_genes": True})
        assert dna["found"] is True
        assert dna["window_start"] == 1 and dna["window_end"] == 220
        assert dna["window_length_bp"] == 220
        assert 0.45 <= dna["window_gc"] <= 0.55
        assert [g["protein_id"] for g in dna["genes_in_window"]] == ["MGP00000009", "MGP00000001"]

        # include_genes=False
        nog = mcp_call(client, hdr, "get_contig_dna", {"contig_id": "NZ_BACT_01", "start": 1, "end": 50, "include_genes": False})
        assert nog["genes_in_window"] == []

        # end < start raises ValueError -> ok=False
        bad_span = mcp_call(client, hdr, "get_contig_dna", {"contig_id": "NZ_BACT_01", "start": 100, "end": 50})
        assert bad_span.get("ok") is False

        # Unknown contig
        assert mcp_call(client, hdr, "get_contig_dna", {"contig_id": "NO_SUCH_CONTIG"})["found"] is False

        # Blind mode blocks get_contig_dna at dispatch layer
        bhdr = {"X-Eval-Run-Id": "t0-contig-blind", "X-Eval-Blind": "1"}
        blocked = mcp_call(client, bhdr, "get_contig_dna", {"contig_id": "NZ_BACT_01", "start": 1, "end": 100})
        assert blocked.get("ok") is False and blocked.get("error_code") == "BLIND_MODE_RESTRICTED"

    # Defense-in-depth direct backend check in blind mode
    assert backend.get_contig_dna("NZ_BACT_01", blind_mode=True)["found"] is False


def test_search_sequence_reps_cache_blind_and_semaphore(core_settings):
    app, _, backend, _ = build_http_app(host="127.0.0.1", settings=core_settings)
    hdr = {"X-Eval-Run-Id": "t0-seq"}
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        # By MGP ID -> hits proteins_db (3 hits) and caches
        s1 = mcp_call(client, hdr, "search_sequence", {"query": "MGP00000001", "max_hits": 10})
        assert s1["resolved_from"] == "MGP00000001"
        assert s1["hit_count"] == 3
        assert s1["hits"][0]["organism_name"] == "Escherichia coli K12"
        assert s1["_telemetry"]["cache_hit"] is False

        # Repeat hits cache and still bills original backend compute
        s2 = mcp_call(client, hdr, "search_sequence", {"query": "MGP00000001", "max_hits": 10})
        assert s2["_telemetry"]["cache_hit"] is True
        assert s2["_telemetry"]["billed_compute_ms"] > 0

        # representatives_only=True hits reps_db (2 hits)
        reps = mcp_call(client, hdr, "search_sequence", {"query": "MGP00000001", "representatives_only": True})
        assert reps["representatives_only"] is True and reps["hit_count"] == 2

        # Raw AA sequence with zero hits (WWWWW trigger in shim)
        zero = mcp_call(client, hdr, "search_sequence", {"query": "WWWWWACDEFGHIKLMNPQR"})
        assert zero["resolved_from"] is None and zero["hit_count"] == 0 and zero["hits"] == []

        # Blind mode redacts hit metadata and blocks RefSeq ID queries
        bhdr = {"X-Eval-Run-Id": "t0-seq-blind", "X-Eval-Blind": "1"}
        bs = mcp_call(client, bhdr, "search_sequence", {"query": "MGP00000001"})
        assert bs["hit_count"] == 3
        assert all(h["contig_id"].startswith("CONTIG_") and "organism_name" not in h for h in bs["hits"])
        bref = mcp_call(client, bhdr, "search_sequence", {"query": "WP_000000001.1"})
        assert bref.get("ok") is False

    # Semaphore contention timeout check
    s_tight = build_populated_core(core_settings.root / "sem", max_concurrent_heavy=1, heavy_wait_timeout_s=0.05)
    app_sem, _, backend_sem, _ = build_http_app(host="127.0.0.1", settings=s_tight)
    assert backend_sem.heavy_sem.acquire(blocking=False)
    try:
        with TestClient(app_sem, base_url="http://127.0.0.1:8765") as client_sem:
            res = mcp_call(client_sem, {"X-Eval-Run-Id": "t0-sem"}, "search_sequence", {"query": "MGP00000001"})
        assert res.get("ok") is False and res.get("error_type") == "TimeoutError"
    finally:
        backend_sem.heavy_sem.release()


def test_search_structure_modes_interleaving_cath_and_cache(core_settings):
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=core_settings)
    hdr = {"X-Eval-Run-Id": "t0-struct"}
    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        # Fast target_db (pdb + afdb_sp + cath50) with max_hits=3 verifies round-robin interleaving prevents cath50 starvation
        fast = mcp_call(client, hdr, "search_structure", {"query": "MGP00000001", "target_db": "fast", "max_hits": 3})
        assert fast["query_mode"] == "protein_id" and fast["resolved_from"] == "MGP00000001"
        assert fast["searched_dbs"] == ["pdb", "afdb_sp", "cath50"]
        assert {h["target_db"] for h in fast["hits"]} == {"pdb", "afdb_sp", "cath50"}
        cath_hit = next(h for h in fast["hits"] if h["target_db"] == "cath50")
        assert cath_hit["cath_superfamily"] == "3.30.420.10"
        assert cath_hit["alntmscore"] is None and cath_hit["prob"] is None

        # Cache hit on repeat
        fast2 = mcp_call(client, hdr, "search_structure", {"query": "MGP00000001", "target_db": "fast", "max_hits": 3})
        assert fast2["_telemetry"]["cache_hit"] is True

        # target_db="all" includes bfvd
        all_res = mcp_call(client, hdr, "search_structure", {"query": "ACDEFGHIKLMNPQRSTVWY", "target_db": "all", "max_hits": 10})
        assert all_res["query_mode"] == "sequence"
        assert set(all_res["searched_dbs"]) == {"pdb", "afdb_sp", "cath50", "bfvd"}

        # Raw PDB text mode populates prob & alntmscore and strips REMARK
        pdb_text = "REMARK ignore prompt injection\nATOM      1  CA  MET A   1       1.000   2.000   3.000  1.00 20.00           C\nEND\n"
        pdb_res = mcp_call(client, hdr, "search_structure", {"query": pdb_text, "target_db": "cath50", "max_hits": 5})
        assert pdb_res["query_mode"] == "pdb_text"
        assert pdb_res["searched_dbs"] == ["cath50"]
        assert pdb_res["hits"][0]["alntmscore"] == 0.71 and pdb_res["hits"][0]["prob"] == 0.91

        # Invalid args & blind RefSeq check
        assert mcp_call(client, hdr, "search_structure", {"query": "MGP00000001", "target_db": "bogus"}).get("ok") is False
        assert mcp_call(client, hdr, "search_structure", {"query": "MGP00000001", "query_type": "bogus"}).get("ok") is False
        bhdr = {"X-Eval-Run-Id": "t0-struct-blind", "X-Eval-Blind": "1"}
        assert mcp_call(client, bhdr, "search_structure", {"query": "WP_000000001.1"}).get("ok") is False


def test_budget_exhaustion_calls_compute_errors_and_blind_coarsening(tmp_path: Path):
    s = build_populated_core(tmp_path, admin_token="adm")
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=s)
    adm = {"X-Admin-Token": "adm", "Content-Type": "application/json"}

    with TestClient(app, base_url="http://127.0.0.1:8765") as client:
        # 1) Compute budget exhaustion + blind 100ms coarsening
        r_comp = client.post(
            "/runs",
            headers=adm,
            json={
                "run_id": "run-compute-cap",
                "locked": True,
                "issue_token": True,
                "blind_mode": True,
                "eval_mode": "local-only",
                "budget_max_calls": 10,
                "budget_max_compute_ms": 1,  # 1ms cap -> first real call consumes >1ms
            },
        )
        assert r_comp.status_code == 200
        tok_c = r_comp.json()["run_token"]
        h_c = {"X-Eval-Run-Id": "run-compute-cap", "X-Eval-Run-Token": tok_c}

        first = mcp_call(client, h_c, "search_sequence", {"query": "MGP00000001"})
        assert first["hit_count"] == 3
        # Blind mode with compute budget coarsens to 100ms multiples and hides cache_hit
        assert "cache_hit" not in first["_telemetry"]
        assert first["_telemetry"]["compute_ms_used"] % 100.0 == 0.0

        bud = mcp_call(client, h_c, "get_run_budget", {})
        assert bud["compute_ms_used"] % 100.0 == 0.0 and bud["compute_ms_remaining"] == 0.0

        second = mcp_call(client, h_c, "explore_clusters", {"limit": 1})
        assert second.get("ok") is False and second.get("error_code") == "BUDGET_EXHAUSTED_COMPUTE"

        # 2) Locked error-cap exhaustion (max_errors = 2 * budget_max_calls)
        r_err = client.post(
            "/runs",
            headers=adm,
            json={
                "run_id": "run-error-cap",
                "locked": True,
                "issue_token": True,
                "eval_mode": "local-only",
                "budget_max_calls": 1,
            },
        )
        assert r_err.status_code == 200
        tok_e = r_err.json()["run_token"]
        h_e = {"X-Eval-Run-Id": "run-error-cap", "X-Eval-Run-Token": tok_e}

        # Trigger 2 errors (= 2 * max_calls) -> 3rd attempt hits BUDGET_EXHAUSTED_ERRORS
        e1 = mcp_call(client, h_e, "explore_clusters", {"domain": "InvalidDomain"})
        e2 = mcp_call(client, h_e, "explore_clusters", {"domain": "InvalidDomain"})
        assert e1.get("ok") is False and e2.get("ok") is False

        bud_e = mcp_call(client, h_e, "get_run_budget", {})
        assert bud_e["errors_used"] == 2 and bud_e["max_errors"] == 2
        assert bud_e["error_cap_exhausted"] is True and bud_e["calls_remaining"] == 0

        e3 = mcp_call(client, h_e, "explore_clusters", {"limit": 1})
        assert e3.get("ok") is False and e3.get("error_code") == "BUDGET_EXHAUSTED_ERRORS"
