"""Comprehensive offline CI tests for all 11 Tier 1 & 4 Tier 2 MCP tools + 23-tool policy matrix."""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path
from unittest.mock import patch

import httpx
from starlette.testclient import TestClient

import openmgdb.proxies as proxies_mod
from conftest import TIER1_TOOLS, TIER2_TOOLS, build_populated_core, mcp_call
from openmgdb.server import build_http_app


def _make_upstream_router() -> tuple[callable, dict[str, int]]:
    """Deterministic MockTransport handler covering all 17 allowlisted upstream hosts."""
    state = {"hmmer_polls": 0, "blast_polls": 0, "fseek_polls": 0}
    sample_logan_fasta = (
        b">contig_1\n" + (b"ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATC" * 6) + b"\n"
        b">contig_2\n" + (b"GCTAGCTAGCTAGCTAGCTAGCTAGCTAGC" * 5) + b"\n"
    )

    def handler(req: httpx.Request) -> httpx.Response:
        url = str(req.url)
        host = req.url.host
        path = req.url.path

        # 1) EMBL-EBI HMMER v1
        if host == "www.ebi.ac.uk" and "/Tools/hmmer/api/v1/search/phmmer" in path:
            return httpx.Response(200, json={"id": "HMMER-JOB-123"}, request=req)
        if host == "www.ebi.ac.uk" and "/Tools/hmmer/api/v1/result/HMMER-JOB-123" in path:
            state["hmmer_polls"] += 1
            if state["hmmer_polls"] == 1:
                return httpx.Response(200, json={"status": "RUNNING"}, request=req)
            return httpx.Response(
                200,
                json={
                    "status": "SUCCESS",
                    "result": {
                        "stats": {"nhits": 1, "Z": 128700000},
                        "hits": [
                            {
                                "metadata": {
                                    "accession": "MGYP000000000001",
                                    "identifier": "MGYP_TEST",
                                    "description": "Metagenomic kinase <inject>",
                                    "species": "marine metagenome",
                                    "taxonomy_id": 408172,
                                    "architecture": "PF00069",
                                    "structures": ["1ABC"],
                                },
                                "evalue": 1e-25,
                                "score": 112.4,
                                "ndom": 1,
                            }
                        ],
                    },
                },
                request=req,
            )

        # 2) NCBI QBLAST
        if host == "blast.ncbi.nlm.nih.gov" and path == "/Blast.cgi":
            if req.method == "POST":
                return httpx.Response(200, text="<!--QBlastInfoBegin\n    RID = TESTRID999\nQBlastInfoEnd-->", request=req)
            fmt_obj = req.url.params.get("FORMAT_OBJECT")
            if fmt_obj == "SearchInfo":
                state["blast_polls"] += 1
                if state["blast_polls"] == 1:
                    return httpx.Response(200, text="Status=WAITING\n", request=req)
                return httpx.Response(200, text="Status=READY\n", request=req)
            if fmt_obj == "Alignment":
                return httpx.Response(
                    200,
                    json={
                        "BlastOutput2": [
                            {
                                "report": {
                                    "results": {
                                        "search": {
                                            "hits": [
                                                {
                                                    "len": 50,
                                                    "description": [
                                                        {
                                                            "accession": "P0A799",
                                                            "title": "Serine kinase [Escherichia coli]",
                                                            "sciname": "Escherichia coli",
                                                            "taxid": 562,
                                                        }
                                                    ],
                                                    "hsps": [
                                                        {
                                                            "align_len": 50,
                                                            "identity": 48,
                                                            "evalue": 1e-30,
                                                            "bit_score": 105.0,
                                                            "query_from": 1,
                                                            "query_to": 50,
                                                            "hit_from": 1,
                                                            "hit_to": 50,
                                                        }
                                                    ],
                                                }
                                            ]
                                        }
                                    }
                                }
                            }
                        ]
                    },
                    request=req,
                )

        # 3) Logan AWS Open Data S3
        if host == "logan-pub.s3.amazonaws.com":
            if "SRR99999999" in path:
                return httpx.Response(404, text="Not Found", request=req)
            if "SRR88888888" in path:
                return httpx.Response(200, headers={"content-length": str(250_000_000)}, request=req)
            if "SRR77777777" in path:
                payload = b"BOMB:2000000"
                if req.method == "HEAD":
                    return httpx.Response(200, headers={"content-length": str(len(payload))}, request=req)
                return httpx.Response(200, content=payload, request=req)
            if "SRR66666666" in path:
                payload = b"CORRUPT"
                if req.method == "HEAD":
                    return httpx.Response(200, headers={"content-length": str(len(payload))}, request=req)
                return httpx.Response(200, content=payload, request=req)
            if req.method == "HEAD":
                return httpx.Response(200, headers={"content-length": str(len(sample_logan_fasta))}, request=req)
            return httpx.Response(200, content=sample_logan_fasta, request=req)

        # 4) Ensembl REST
        if host == "rest.ensembl.org":
            if "/lookup/id/" in path or "/lookup/symbol/" in path:
                return httpx.Response(
                    200,
                    json={
                        "id": "ENSG00000141510",
                        "display_name": "TP53",
                        "species": "homo_sapiens",
                        "biotype": "protein_coding",
                        "seq_region_name": "17",
                        "start": 7668421,
                        "end": 7687490,
                        "strand": -1,
                        "description": "tumor protein p53",
                        "Transcript": [
                            {
                                "id": "ENST00000269305",
                                "biotype": "protein_coding",
                                "is_canonical": 1,
                                "start": 7668421,
                                "end": 7687490,
                                "length": 2591,
                                "Exon": [{"start": 7687377, "end": 7687490}, {"start": 7676521, "end": 7676622}],
                                "Translation": {"id": "ENSP00000269305", "length": 393},
                            }
                        ],
                    },
                    request=req,
                )
            if "/homology/id/" in path:
                return httpx.Response(
                    200,
                    json={
                        "data": [
                            {
                                "homologies": [
                                    {
                                        "type": "ortholog_one2one",
                                        "taxonomy_level": "Vertebrata",
                                        "dn_ds": 0.14,
                                        "target": {
                                            "species": "mus_musculus",
                                            "id": "ENSMUSG00000059552",
                                            "protein_id": "ENSMUSP00000104298",
                                            "perc_id": 77.5,
                                            "perc_pos": 84.0,
                                        },
                                    }
                                ]
                            }
                        ]
                    },
                    request=req,
                )
            if "/overlap/region/" in path:
                return httpx.Response(200, json=[{"id": "ENSG00000141510", "external_name": "TP53"}], request=req)

        # 5) UniProtKB
        if host == "rest.uniprot.org":
            if path == "/uniprotkb/P0A799.json":
                return httpx.Response(
                    200,
                    json={
                        "primaryAccession": "P0A799",
                        "entryType": "UniProtKB reviewed (Swiss-Prot)",
                        "uniProtkbId": "PGK_ECOLI",
                        "organism": {"scientificName": "Escherichia coli"},
                        "proteinDescription": {"recommendedName": {"fullName": {"value": "Phosphoglycerate kinase"}}},
                        "genes": [{"geneName": {"value": "pgk"}}],
                        "sequence": {"length": 387, "value": "MSVIKMTDLDLAGKRVFIRADLNVPVKDGK"},
                        "comments": [{"commentType": "FUNCTION", "texts": [{"value": "Catalyzes ATP transfer"}]}],
                        "uniProtKBCrossReferences": [{"database": "Pfam", "id": "PF00162"}],
                    },
                    request=req,
                )
            if path == "/uniprotkb/search":
                return httpx.Response(
                    200,
                    json={
                        "results": [
                            {
                                "primaryAccession": "P0A799",
                                "uniProtkbId": "PGK_ECOLI",
                                "entryType": "Reviewed",
                                "organism": {"scientificName": "Escherichia coli"},
                                "proteinDescription": {"recommendedName": {"fullName": {"value": "Phosphoglycerate kinase"}}},
                                "sequence": {"length": 387},
                            }
                        ]
                    },
                    request=req,
                )

        # 6) InterPro / Pfam
        if host == "www.ebi.ac.uk" and "/interpro/api/entry/" in path:
            acc = path.rsplit("/", 1)[-1]
            src = path.split("/entry/", 1)[1].split("/", 1)[0]
            return httpx.Response(
                200,
                json={
                    "metadata": {
                        "accession": acc,
                        "source_database": src,
                        "type": "domain",
                        "name": f"Domain {acc}",
                        "integrated": "IPR000477" if src == "pfam" else None,
                        "member_databases": {"pfam": {"PF00078": "RVT_1"}},
                        "go_terms": [{"identifier": "GO:0003964", "name": "RNA-directed DNA polymerase"}],
                        "description": ["Reverse transcriptase domain"],
                        "counters": {"proteins": 12345},
                    }
                },
                request=req,
            )

        # 7) ENA / SRA
        if host == "www.ebi.ac.uk" and "/ena/portal/api/search" in path:
            return httpx.Response(
                200,
                json=[{"run_accession": "ERR6338398", "scientific_name": "marine metagenome", "library_strategy": "WGS"}],
                request=req,
            )

        # 8) NCBI Entrez
        if host == "eutils.ncbi.nlm.nih.gov":
            if path.endswith("/esearch.fcgi"):
                if "EMPTYQUERY" in (req.url.params.get("term") or ""):
                    return httpx.Response(200, json={"esearchresult": {"count": "0", "idlist": []}}, request=req)
                return httpx.Response(200, json={"esearchresult": {"count": "1", "idlist": ["13"]}}, request=req)
            if path.endswith("/esummary.fcgi"):
                return httpx.Response(200, json={"result": {"13": {"uid": "13", "project_acc": "PRJNA13", "title": "E. coli"}}}, request=req)

        # 9) MGnify
        if host == "www.ebi.ac.uk" and "/metagenomics/api/v1/" in path:
            return httpx.Response(
                200,
                json={
                    "meta": {"pagination": {"count": 42}},
                    "data": [{"id": "MGYS00001", "type": "studies", "attributes": {"study-name": "Marine study"}}],
                },
                request=req,
            )

        # 10) PRIDE
        if host == "www.ebi.ac.uk" and "/pride/ws/archive/v2/projects" in path:
            if path.endswith("/PXD000001"):
                return httpx.Response(200, json={"accession": "PXD000001", "title": "Soil proteome"}, request=req)
            return httpx.Response(
                200,
                json=[
                    {
                        "accession": "PXD012345",
                        "title": "Marine metaproteome",
                        "projectDescription": "Shotgun proteomics",
                        "organisms": ["marine metagenome"],
                        "instruments": ["Q Exactive"],
                        "publicationDate": "2024-05-01",
                        "keywords": ["soil"],
                    }
                ],
                request=req,
            )

        # 11) Europe PMC
        if host == "www.ebi.ac.uk" and "/europepmc/webservices/rest/search" in path:
            q_used = req.url.params.get("query", "")
            return httpx.Response(
                200,
                json={
                    "hitCount": 2,
                    "resultList": {
                        "result": [
                            {
                                "id": "PMC1",
                                "source": "PPR" if "SRC:PPR" in q_used else "MED",
                                "pmid": "111",
                                "title": "Open paper on CRISPR",
                                "authorString": "Doe J",
                                "journalInfo": {"journal": {"title": "Nature"}},
                                "pubYear": "2025",
                                "isOpenAccess": "Y",
                                "abstractText": "Open abstract body",
                            },
                            {
                                "id": "MED2",
                                "source": "MED",
                                "pmid": "222",
                                "title": "Closed paper",
                                "isOpenAccess": "N",
                                "abstractText": "Should be omitted",
                            },
                        ]
                    },
                },
                request=req,
            )

        # 12) GTDB (Tier 2)
        if host == "gtdb-api.ecogenomic.org":
            if "/taxon-history" in path:
                return httpx.Response(200, json=[{"release": "R232", "genus": "g__Solirubrobacter"}], request=req)
            return httpx.Response(
                200,
                json={"totalRows": 1, "rows": [{"gid": "GCF_000001.1", "gtdbTaxonomy": "d__Bacteria;g__Solirubrobacter<x>"}]},
                request=req,
            )

        # 13) RCSB + AlphaFold + Remote Foldseek (Tier 2)
        if host == "files.rcsb.org" and path == "/download/1CRN.pdb":
            return httpx.Response(
                200,
                text="REMARK bad\nATOM      1  CA  THR A   1      17.047  14.099   3.625  1.00 13.79           C\nEND\n",
                request=req,
            )
        if host == "alphafold.ebi.ac.uk":
            if path == "/api/prediction/P0A799":
                return httpx.Response(
                    200,
                    json=[{"pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-P0A799-F1-model_v4.pdb"}],
                    request=req,
                )
            if path == "/files/AF-P0A799-F1-model_v4.pdb":
                return httpx.Response(
                    200,
                    text="ATOM      1  CA  MET A   1       1.000   2.000   3.000  1.00 90.00           C\nEND\n",
                    request=req,
                )
        if host == "search.foldseek.com":
            if path == "/api/ticket":
                return httpx.Response(200, json={"id": "TICKET_01", "status": "PENDING"}, request=req)
            if path == "/api/ticket/TICKET_01":
                state["fseek_polls"] += 1
                st = "COMPLETE" if state["fseek_polls"] >= 1 else "RUNNING"
                return httpx.Response(200, json={"status": st}, request=req)
            if path == "/api/result/TICKET_01/0":
                return httpx.Response(
                    200,
                    json={
                        "results": [
                            {
                                "db": "mgnify_esm30",
                                "alignments": [
                                    [
                                        {
                                            "target": "MGYP000999<script>",
                                            "seqId": 0.34,
                                            "alnLength": 42,
                                            "eval": 1e-10,
                                            "score": 145,
                                            "prob": 0.98,
                                            "qStartPos": 1,
                                            "qEndPos": 42,
                                            "dbStartPos": 1,
                                            "dbEndPos": 42,
                                            "taxName": "marine metagenome",
                                        }
                                    ]
                                ],
                            }
                        ]
                    },
                    request=req,
                )

        # 14) SPIRE (Tier 2)
        if host == "spire.embl.de" and path == "/api/v1/studies":
            return httpx.Response(200, json={"studies": [{"study_id": "SPIRE_1", "name": "Ocean <tag>"}]}, request=req)

        # 15) DOE JGI Portal (Tier 2)
        if host == "files.jgi.doe.gov" and path == "/search/":
            auth_seen = req.headers.get("authorization", "")
            return httpx.Response(
                200,
                json={
                    "hits_total": 1,
                    "organisms": [
                        {
                            "id": "JGI_1",
                            "name": f"Solirubrobacter ({'AUTH' if auth_seen == 'Bearer jgi-tok-123' else 'ANON'})",
                            "file_count": 7,
                            "top_hit": {
                                "portal_display_location": "IMG",
                                "metadata": {"ncbi_taxon_id": 200},
                            },
                        }
                    ],
                },
                request=req,
            )

        raise AssertionError(f"Unexpected outbound HTTP request in test: {req.method} {url}")

    return handler, state


def _patched_httpx_client(router):
    real_cls = httpx.Client

    def factory(*args, **kwargs):
        kwargs["transport"] = httpx.MockTransport(router)
        return real_cls(*args, **kwargs)

    return factory


def test_all_11_tier1_and_4_tier2_mcp_tools_offline(tmp_path: Path, monkeypatch):
    monkeypatch.setenv("JGI_API_TOKEN", "jgi-tok-123")
    s = build_populated_core(tmp_path)
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=s)
    router, _ = _make_upstream_router()
    hdr = {"X-Eval-Run-Id": "tiers-full", "X-Eval-Mode": "full-coverage"}

    with (
        patch("openmgdb.proxies.httpx.Client", side_effect=_patched_httpx_client(router)),
        patch("openmgdb.proxies.time.sleep", return_value=None),
    ):
        with TestClient(app, base_url="http://127.0.0.1:8765") as client:
            # --- TIER 1 (all 11 tools) ---
            # 1) search_hmmer_global (resolves MGP00000001 from DuckDB + polls RUNNING->SUCCESS + caches)
            hm1 = mcp_call(client, hdr, "search_hmmer_global", {"query": "MGP00000001", "database": "mgnify30_c2", "max_hits": 5})
            assert hm1["job_id"] == "HMMER-JOB-123" and hm1["returned"] == 1
            assert "<" not in hm1["hits"][0]["description"]
            assert hm1["_provenance"]["cached_locally"] is True and hm1["_telemetry"]["cache_hit"] is False
            hm2 = mcp_call(client, hdr, "search_hmmer_global", {"query": "MGP00000001", "database": "mgnify30_c2", "max_hits": 5})
            assert hm2["_telemetry"]["cache_hit"] is True
            assert mcp_call(client, hdr, "search_hmmer_global", {"query": "MGP00000001", "database": "bad_db"}).get("ok") is False

            # 2) search_ncbi_blast: PENDING is NOT cached; READY poll IS cached
            bl_pending = mcp_call(client, hdr, "search_ncbi_blast", {"query": "MGP00000001", "database": "swissprot", "wait_s": 10})
            assert bl_pending["status"] == "PENDING" and bl_pending["rid"] == "TESTRID999"
            bl_ready = mcp_call(client, hdr, "search_ncbi_blast", {"rid": "TESTRID999", "database": "swissprot"})
            assert bl_ready["status"] == "READY" and bl_ready["returned"] == 1 and bl_ready["hits"][0]["accession"] == "P0A799"
            bl_ready2 = mcp_call(client, hdr, "search_ncbi_blast", {"rid": "TESTRID999", "database": "swissprot"})
            assert bl_ready2["_telemetry"]["cache_hit"] is True

            # 3) search_logan_run: S3 stream + zstd shim + contig N50 + 6-frame mmseqs shim + reverse strand + DNA snippet + cache
            lg1 = mcp_call(client, hdr, "search_logan_run", {"sra_accession": "SRR19140257", "query_protein": "MGP00000001", "max_hits": 5})
            assert lg1["found"] is True and lg1["contig_count"] == 2 and lg1["n50_bp"] == 240
            assert lg1["hit_count"] == 2
            assert lg1["hits"][0]["strand"] == "+" and "dna_snippet" in lg1["hits"][0]
            assert lg1["hits"][1]["strand"] == "-" and lg1["hits"][1]["tstart_bp"] == 26 and lg1["hits"][1]["tend_bp"] == 110
            lg2 = mcp_call(client, hdr, "search_logan_run", {"sra_accession": "SRR19140257", "query_protein": "MGP00000001", "max_hits": 5})
            assert lg2["_telemetry"]["cache_hit"] is True

            # Logan safety guards: 404, oversize compressed header, zstd bomb kill, corrupt zstd
            lg_404 = mcp_call(client, hdr, "search_logan_run", {"sra_accession": "SRR99999999"})
            assert lg_404["found"] is False
            lg_big = mcp_call(client, hdr, "search_logan_run", {"sra_accession": "SRR88888888"})
            assert lg_big["found"] is True and "safety cap" in lg_big["error"]
            with patch.object(proxies_mod, "MAX_LOGAN_FASTA_BYTES", 500_000):
                lg_bomb = mcp_call(client, hdr, "search_logan_run", {"sra_accession": "SRR77777777"})
                assert lg_bomb.get("ok") is False and "safety cap" in lg_bomb.get("error", "")
            lg_corrupt = mcp_call(client, hdr, "search_logan_run", {"sra_accession": "SRR66666666"})
            assert lg_corrupt.get("ok") is False

            # 4) lookup_ensembl (all 4 modes)
            ens_sym = mcp_call(client, hdr, "lookup_ensembl", {"query": "TP53", "mode": "symbol", "species": "homo_sapiens"})
            assert ens_sym["display_name"] == "TP53" and ens_sym["transcript_count"] == 1
            ens_id = mcp_call(client, hdr, "lookup_ensembl", {"query": "ENSG00000141510", "mode": "lookup_id"})
            assert ens_id["id"] == "ENSG00000141510"
            ens_hom = mcp_call(client, hdr, "lookup_ensembl", {"query": "ENSG00000141510", "mode": "homology", "species": "homo_sapiens"})
            assert ens_hom["returned"] == 1 and ens_hom["homologies"][0]["target_species"] == "mus_musculus"
            ens_reg = mcp_call(client, hdr, "lookup_ensembl", {"query": "17:7668421-7687490", "mode": "overlap_region"})
            assert ens_reg["returned"] == 1
            assert mcp_call(client, hdr, "lookup_ensembl", {"query": "bad region", "mode": "overlap_region"}).get("ok") is False

            # 5) lookup_uniprot (accession + search + cache)
            u_acc = mcp_call(client, hdr, "lookup_uniprot", {"query": "P0A799"})
            assert u_acc["mode"] == "accession" and u_acc["uniprot_id"] == "PGK_ECOLI"
            u_acc2 = mcp_call(client, hdr, "lookup_uniprot", {"query": "P0A799"})
            assert u_acc2["_telemetry"]["cache_hit"] is True
            u_srch = mcp_call(client, hdr, "lookup_uniprot", {"query": "phosphoglycerate kinase", "mode": "search"})
            assert u_srch["mode"] == "search" and u_srch["returned"] == 1

            # 6) lookup_interpro (PF + IPR)
            ip_pf = mcp_call(client, hdr, "lookup_interpro", {"accession": "PF00078"})
            assert ip_pf["accession"] == "PF00078" and ip_pf["source_database"] == "pfam"
            ip_ipr = mcp_call(client, hdr, "lookup_interpro", {"accession": "IPR000477"})
            assert ip_ipr["accession"] == "IPR000477" and ip_ipr["source_database"] == "interpro"

            # 7) search_ena_sra (bare accession rewriting for PRJ / SRR / SAM / GCA_ / taxon)
            for raw_q, expected_prefix in [
                ("PRJNA13", 'study_accession="PRJNA13"'),
                ("ERR6338398", 'run_accession="ERR6338398"'),
                ("SAMN0001", 'sample_accession="SAMN0001"'),
                ("GCA_000001.1", 'accession="GCA_000001.1"'),
                ("Escherichia", 'tax_name("Escherichia")'),
            ]:
                ena = mcp_call(client, hdr, "search_ena_sra", {"query": raw_q, "result_type": "read_run", "limit": 2})
                assert ena["returned"] == 1 and ena["query_used"] == expected_prefix

            # 8) lookup_ncbi (happy path + empty result)
            ncbi_ok = mcp_call(client, hdr, "lookup_ncbi", {"db": "bioproject", "query": "PRJNA13"})
            assert ncbi_ok["returned"] == 1 and ncbi_ok["records"][0]["project_acc"] == "PRJNA13"
            ncbi_empty = mcp_call(client, hdr, "lookup_ncbi", {"db": "pubmed", "query": "EMPTYQUERY"})
            assert ncbi_empty["returned"] == 0 and ncbi_empty["records"] == []

            # 9) search_mgnify
            mgn = mcp_call(client, hdr, "search_mgnify", {"endpoint": "studies", "search": "marine", "biome": "root:Environmental"})
            assert mgn["total_count"] == 42 and mgn["returned"] == 1

            # 10) search_pride (keyword + PXD accession)
            pr_kw = mcp_call(client, hdr, "search_pride", {"keyword": "soil"})
            assert pr_kw["mode"] == "search" and pr_kw["projects"][0]["accession"] == "PXD012345"
            pr_pxd = mcp_call(client, hdr, "search_pride", {"keyword": "PXD000001"})
            assert pr_pxd["mode"] == "accession" and pr_pxd["projects"][0]["accession"] == "PXD000001"

            # 11) search_literature (preprints_only + OA vs closed abstract)
            lit = mcp_call(client, hdr, "search_literature", {"query": "CRISPR", "preprints_only": True})
            assert lit["hit_count"] == 2 and lit["papers"][0]["source"] == "PPR"
            assert lit["papers"][0]["abstract"] == "Open abstract body"
            assert lit["papers"][1]["abstract"] is None and lit["papers"][1]["abstract_omitted"] == "non_open_access_metadata_only"

            # --- TIER 2 (all 4 pass-through tools — MUST NEVER CACHE & MUST SANITIZE) ---
            # 12) proxy_gtdb (search + genome_history)
            g1 = mcp_call(client, hdr, "proxy_gtdb", {"query": "Solirubrobacter"})
            g2 = mcp_call(client, hdr, "proxy_gtdb", {"query": "Solirubrobacter"})
            assert g1["returned"] == 1 and "<" not in g1["rows"][0]["gtdbTaxonomy"]
            assert g1["_provenance"]["cached_locally"] is False and g2["_telemetry"]["cache_hit"] is False
            gh = mcp_call(client, hdr, "proxy_gtdb", {"query": "GCF_000001.1", "mode": "genome_history"})
            assert gh["mode"] == "genome_history" and gh["history"][0]["release"] == "R232"

            # 13) proxy_foldseek_remote (PDB ID via RCSB, UniProt via AlphaFold, and raw PDB text)
            fs_pdb = mcp_call(client, hdr, "proxy_foldseek_remote", {"query": "1CRN", "databases": ["mgnify_esm30"]})
            assert fs_pdb["hit_count"] == 1 and "<" not in fs_pdb["hits"][0]["target"]
            assert fs_pdb["_provenance"]["cached_locally"] is False and fs_pdb["_telemetry"]["cache_hit"] is False
            fs_af = mcp_call(client, hdr, "proxy_foldseek_remote", {"query": "P0A799", "databases": ["mgnify_esm30"]})
            assert fs_af["hit_count"] == 1 and fs_af["_telemetry"]["cache_hit"] is False
            fs_raw = mcp_call(
                client,
                hdr,
                "proxy_foldseek_remote",
                {"query": "ATOM      1  CA  MET A   1       1.0 2.0 3.0\nEND\n", "databases": ["mgnify_esm30"]},
            )
            assert fs_raw["hit_count"] == 1

            # 14) proxy_spire
            sp = mcp_call(client, hdr, "proxy_spire", {"query": "ocean"})
            assert sp["returned"] == 1 and "<" not in sp["studies"][0]["name"]
            assert sp["_provenance"]["cached_locally"] is False and sp["_telemetry"]["cache_hit"] is False

            # 15) proxy_jgi_portal (verifies Bearer JGI_API_TOKEN forwarding + uncached)
            jgi = mcp_call(client, hdr, "proxy_jgi_portal", {"query": "Solirubrobacter"})
            assert jgi["total_hits"] == 1 and "AUTH" in jgi["organisms"][0]["name"]
            assert jgi["_provenance"]["cached_locally"] is False and jgi["_telemetry"]["cache_hit"] is False

            # --- SQLite cache purity audit via both REST /cache/stats and direct SQLite ---
            cs = client.get("/cache/stats").json()
            cached_tools = {x["tool_name"] for x in cs["cache_by_tool"]}
            assert not [t for t in cached_tools if t.startswith("proxy_")]
            assert "lookup_uniprot" in cached_tools and "search_logan_run" in cached_tools

    con = sqlite3.connect(str(tmp_path / "db/telemetry.sqlite"))
    assert con.execute("SELECT COUNT(*) FROM cache WHERE tool_name LIKE 'proxy_%'").fetchone()[0] == 0
    # Verify PENDING blast result was never written to cache (only READY entry exists for search_ncbi_blast)
    blast_rows = con.execute("SELECT response_json FROM cache WHERE tool_name = 'search_ncbi_blast'").fetchall()
    assert len(blast_rows) == 1 and json.loads(blast_rows[0][0])["status"] == "READY"
    con.close()


def test_exhaustive_policy_matrix_across_all_23_tools(core_settings):
    """Exhaustively test eval_mode (local-only, permissive-only) and blind_mode across every restricted MCP tool."""
    app, _, _, _ = build_http_app(host="127.0.0.1", settings=core_settings)
    router, _ = _make_upstream_router()

    minimal_args = {
        "search_sequence": {"query": "MGP00000001"},
        "search_structure": {"query": "MGP00000001", "target_db": "cath50"},
        "get_genomic_neighborhood": {"protein_id": "MGP00000001"},
        "get_protein_family": {"cluster_or_protein_id": "MGC0000001"},
        "get_protein_details": {"protein_id": "MGP00000001"},
        "get_contig_dna": {"contig_id": "NZ_BACT_01", "start": 1, "end": 50},
        "explore_clusters": {"limit": 1},
        "get_run_budget": {},
        "search_hmmer_global": {"query": "MGP00000001"},
        "search_ncbi_blast": {"query": "MGP00000001"},
        "search_logan_run": {"sra_accession": "SRR19140257"},
        "lookup_ensembl": {"query": "TP53", "mode": "symbol"},
        "lookup_uniprot": {"query": "P0A799"},
        "lookup_interpro": {"accession": "PF00078"},
        "search_ena_sra": {"query": "ERR6338398"},
        "lookup_ncbi": {"db": "bioproject", "query": "PRJNA13"},
        "search_mgnify": {"endpoint": "studies"},
        "search_pride": {"keyword": "soil"},
        "search_literature": {"query": "CRISPR"},
        "proxy_gtdb": {"query": "Solirubrobacter"},
        "proxy_foldseek_remote": {"query": "1CRN", "databases": ["mgnify_esm30"]},
        "proxy_spire": {"query": "ocean"},
        "proxy_jgi_portal": {"query": "Solirubrobacter"},
    }

    with (
        patch("openmgdb.proxies.httpx.Client", side_effect=_patched_httpx_client(router)),
        patch("openmgdb.proxies.time.sleep", return_value=None),
    ):
        with TestClient(app, base_url="http://127.0.0.1:8765") as client:
            # 1) local-only blocks ALL 11 Tier 1 + ALL 4 Tier 2 tools
            h_local = {"X-Eval-Run-Id": "pol-local", "X-Eval-Mode": "local-only"}
            for tname in TIER1_TOOLS + TIER2_TOOLS:
                res = mcp_call(client, h_local, tname, minimal_args[tname])
                assert res.get("ok") is False and res.get("error_code") == "MODE_RESTRICTED", f"{tname}: {res}"

            # 2) permissive-only blocks ALL 4 Tier 2 tools while allowing Tier 1
            h_perm = {"X-Eval-Run-Id": "pol-perm", "X-Eval-Mode": "permissive-only"}
            for tname in TIER2_TOOLS:
                res = mcp_call(client, h_perm, tname, minimal_args[tname])
                assert res.get("ok") is False and res.get("error_code") == "LICENSE_TIER_RESTRICTED", f"{tname}: {res}"
            ok_t1 = mcp_call(client, h_perm, "lookup_uniprot", minimal_args["lookup_uniprot"])
            assert ok_t1["accession"] == "P0A799"

            # 3) blind_mode=1 blocks get_contig_dna + 10 Tier 1 (all except lookup_interpro) + 4 Tier 2
            h_blind = {"X-Eval-Run-Id": "pol-blind", "X-Eval-Mode": "full-coverage", "X-Eval-Blind": "1"}
            blind_blocked = ["get_contig_dna"] + [t for t in TIER1_TOOLS if t != "lookup_interpro"] + TIER2_TOOLS
            for tname in blind_blocked:
                res = mcp_call(client, h_blind, tname, minimal_args[tname])
                assert res.get("ok") is False and res.get("error_code") == "BLIND_MODE_RESTRICTED", f"{tname}: {res}"

            # lookup_interpro IS explicitly allowed in blind mode
            ipr = mcp_call(client, h_blind, "lookup_interpro", minimal_args["lookup_interpro"])
            assert ipr["accession"] == "PF00078"
