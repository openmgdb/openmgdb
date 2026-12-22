"""Shared offline test fixtures: synthetic production-schema Core DB, binary shims, and MCP helpers."""
from __future__ import annotations

import gzip
import json
import stat
import sys
from pathlib import Path
from typing import Any

import duckdb
import pytest
from starlette.testclient import TestClient

from openmgdb.config import Settings


ALL_EXPECTED_TOOLS = sorted([
    # Tier 0 (8)
    "search_sequence",
    "search_structure",
    "get_genomic_neighborhood",
    "get_protein_family",
    "get_protein_details",
    "get_contig_dna",
    "explore_clusters",
    "get_run_budget",
    # Tier 1 (11)
    "search_hmmer_global",
    "search_ncbi_blast",
    "search_logan_run",
    "lookup_ensembl",
    "lookup_uniprot",
    "lookup_interpro",
    "search_ena_sra",
    "lookup_ncbi",
    "search_mgnify",
    "search_pride",
    "search_literature",
    # Tier 2 (4)
    "proxy_gtdb",
    "proxy_foldseek_remote",
    "proxy_spire",
    "proxy_jgi_portal",
])

TIER0_TOOLS = [
    "search_sequence",
    "search_structure",
    "get_genomic_neighborhood",
    "get_protein_family",
    "get_protein_details",
    "get_contig_dna",
    "explore_clusters",
    "get_run_budget",
]

TIER1_TOOLS = [
    "search_hmmer_global",
    "search_ncbi_blast",
    "search_logan_run",
    "lookup_ensembl",
    "lookup_uniprot",
    "lookup_interpro",
    "search_ena_sra",
    "lookup_ncbi",
    "search_mgnify",
    "search_pride",
    "search_literature",
]

TIER2_TOOLS = [
    "proxy_gtdb",
    "proxy_foldseek_remote",
    "proxy_spire",
    "proxy_jgi_portal",
]


def make_settings(tmp_path: Path, **overrides: Any) -> Settings:
    db_dir = tmp_path / "db"
    data_dir = tmp_path / "data"
    tmp_dir = tmp_path / "tmp/runtime"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    kwargs: dict[str, Any] = dict(
        root=tmp_path,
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
        search_threads=2,
        blind_salt="test-salt-1234",
        api_key=None,
        admin_token=None,
        strict_eval_only=False,
        max_concurrent_heavy=2,
        heavy_wait_timeout_s=5.0,
    )
    kwargs.update(overrides)
    return Settings(**kwargs)


def _write_exec(path: Path, body: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"#!{sys.executable}\n{body}", encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def _install_tool_shims(root: Path) -> None:
    bin_dir = root / "bin"

    # 1) samtools faidx shim over plain FASTA files stored at contigs.fna.bgz / cds.fna.bgz
    _write_exec(
        bin_dir / "samtools",
        """
import sys
from pathlib import Path

if len(sys.argv) < 4 or sys.argv[1] != "faidx":
    sys.stderr.write("unsupported samtools invocation\\n")
    sys.exit(2)

fasta_path = Path(sys.argv[2])
region = sys.argv[3]
if ":" in region and "-" in region.rsplit(":", 1)[1]:
    seq_id, span = region.rsplit(":", 1)
    s_str, e_str = span.split("-", 1)
    start, end = int(s_str), int(e_str)
else:
    seq_id, start, end = region, None, None

seqs = {}
cur = None
buf = []
for line in fasta_path.read_text(encoding="utf-8").splitlines():
    if line.startswith(">"):
        if cur is not None:
            seqs[cur] = "".join(buf)
        cur = line[1:].strip().split()[0]
        buf = []
    elif cur is not None:
        buf.append(line.strip())
if cur is not None:
    seqs[cur] = "".join(buf)

if seq_id not in seqs:
    sys.stderr.write(f"sequence {seq_id} not found\\n")
    sys.exit(1)

seq = seqs[seq_id]
if start is not None and end is not None:
    sub = seq[max(0, start - 1):end]
else:
    sub = seq
sys.stdout.write(f">{region}\\n{sub}\\n")
""",
    )

    # 2) mmseqs shim supporting both Tier 0 `easy-search` and Tier 1 Logan `createdb`/`search`/`convertalis`
    _write_exec(
        bin_dir / "mmseqs",
        """
import sys
from pathlib import Path

cmd = sys.argv[1] if len(sys.argv) > 1 else ""

if cmd == "easy-search":
    q_faa = Path(sys.argv[2])
    target_db = Path(sys.argv[3])
    out_tsv = Path(sys.argv[4])
    q_seq = "".join(l.strip() for l in q_faa.read_text().splitlines() if not l.startswith(">"))
    if q_seq.startswith("WWWWW"):
        out_tsv.write_text("")
        sys.exit(0)
    if target_db.name == "reps_db":
        rows = [
            "MGP00000001\\t0.985\\t50\\t1\\t50\\t1\\t50\\t1.0\\t1.0\\t1e-30\\t120.5",
            "MGP00000004\\t0.420\\t40\\t1\\t40\\t1\\t40\\t0.8\\t0.8\\t2e-08\\t52.1",
        ]
    else:
        rows = [
            "MGP00000001\\t1.000\\t50\\t1\\t50\\t1\\t50\\t1.0\\t1.0\\t1e-35\\t140.0",
            "MGP00000002\\t0.720\\t48\\t1\\t48\\t1\\t48\\t0.96\\t0.96\\t1e-20\\t95.0",
            "MGP00000004\\t0.410\\t40\\t1\\t40\\t1\\t40\\t0.80\\t0.80\\t3e-07\\t49.5",
        ]
    out_tsv.write_text("\\n".join(rows) + "\\n")
    sys.exit(0)

if cmd == "createdb":
    Path(sys.argv[3]).write_text("mock_db")
    sys.exit(0)

if cmd == "search":
    Path(sys.argv[4]).write_text("mock_res")
    sys.exit(0)

if cmd == "convertalis":
    out_tsv = Path(sys.argv[5])
    # target, fident, alnlen, qstart, qend, tstart, tend, tlen, evalue, bits
    # Include one forward hit and one reverse-strand hit (tstart > tend)
    rows = [
        "contig_1\\t0.912\\t35\\t1\\t35\\t20\\t125\\t240\\t1e-18\\t88.4",
        "contig_2\\t0.650\\t28\\t1\\t28\\t110\\t26\\t150\\t4e-09\\t54.2",
    ]
    out_tsv.write_text("\\n".join(rows) + "\\n")
    sys.exit(0)

sys.stderr.write(f"unsupported mmseqs command: {cmd}\\n")
sys.exit(2)
""",
    )

    # 3) foldseek shim supporting createdb / search / convertalis (with & without alntmscore)
    _write_exec(
        bin_dir / "foldseek",
        """
import sys
from pathlib import Path

cmd = sys.argv[1] if len(sys.argv) > 1 else ""
if cmd == "createdb":
    Path(sys.argv[3]).write_text("mock_qdb")
    sys.exit(0)
if cmd == "search":
    Path(sys.argv[4]).write_text("mock_resdb")
    sys.exit(0)
if cmd == "convertalis":
    tpath = Path(sys.argv[3])
    out_tsv = Path(sys.argv[5])
    fmt = ""
    if "--format-output" in sys.argv:
        fmt = sys.argv[sys.argv.index("--format-output") + 1]
    has_ca = "alntmscore" in fmt
    db = tpath.name
    # Deliberately give afdb_sp higher bitscores than cath50 to verify multi-DB interleaving
    if db == "afdb_sp":
        base = [
            ("AF-P12345-F1", "0.38", "48", "1", "48", "1", "48", "0.96", "0.96", "1e-12", "210.0", "0.99", "0.82"),
            ("AF-P67890-F1", "0.35", "45", "1", "45", "1", "45", "0.90", "0.90", "2e-11", "195.0", "0.97", "0.78"),
            ("AF-P99999-F1", "0.31", "42", "1", "42", "1", "42", "0.84", "0.84", "5e-10", "180.0", "0.94", "0.74"),
        ]
    elif db == "pdb":
        base = [
            ("1abc_A", "0.29", "46", "1", "46", "2", "47", "0.92", "0.90", "3e-09", "160.0", "0.95", "0.76"),
        ]
    elif db == "cath50":
        base = [
            ("1xyzA00", "0.22", "44", "1", "44", "1", "44", "0.88", "0.88", "4e-08", "120.0", "0.91", "0.71"),
            ("2uvwB01", "0.19", "40", "1", "40", "1", "40", "0.80", "0.80", "8e-06", "85.0", "0.83", "0.62"),
        ]
    else:  # bfvd
        base = [
            ("BFVD_0001", "0.25", "41", "1", "41", "1", "41", "0.82", "0.82", "1e-07", "110.0", "0.88", "0.68"),
        ]
    lines = ["\\t".join(r if has_ca else r[:11]) for r in base]
    out_tsv.write_text("\\n".join(lines) + "\\n")
    sys.exit(0)

sys.stderr.write(f"unsupported foldseek command: {cmd}\\n")
sys.exit(2)
""",
    )

    # 4) zstd shim supporting streaming decompression + bomb/error markers for offline Logan tests
    _write_exec(
        bin_dir / "zstd",
        """
import sys
from pathlib import Path

zst_path = Path(sys.argv[-1])
raw = zst_path.read_bytes()
if raw == b"CORRUPT":
    sys.stderr.write("corrupt zstd stream\\n")
    sys.exit(1)
if raw.startswith(b"BOMB:"):
    total = int(raw.split(b":", 1)[1])
    chunk = b"A" * 65536
    written = 0
    while written < total:
        n = min(len(chunk), total - written)
        try:
            sys.stdout.buffer.write(chunk[:n])
            sys.stdout.buffer.flush()
        except BrokenPipeError:
            sys.exit(0)
        written += n
    sys.exit(0)
sys.stdout.buffer.write(raw)
sys.stdout.buffer.flush()
""",
    )


def build_populated_core(tmp_path: Path, **settings_overrides: Any) -> Settings:
    """Create a minimal, schema-accurate Core snapshot + executable tool shims under tmp_path."""
    s = make_settings(tmp_path, **settings_overrides)
    s.db_dir.mkdir(parents=True, exist_ok=True)
    s.mmseqs_proteins_db.parent.mkdir(parents=True, exist_ok=True)
    s.foldseek_pdb_db.parent.mkdir(parents=True, exist_ok=True)
    s.cath50_superfamilies_path.parent.mkdir(parents=True, exist_ok=True)

    _install_tool_shims(tmp_path)

    # Deterministic synthetic contigs (linear + circular) and CDS FASTA files
    bact_dna = "ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGA" * 20  # 1000 bp
    arch_circ_dna = ("AAAAACCCCC" * 25) + ("GGGGGTTTTT" * 5)  # 300 bp circular
    vir_dna = "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC" * 12  # 600 bp
    euk_dna = "CGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG" * 16  # 800 bp
    bact2_dna = "TTAGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG" * 10  # 500 bp

    s.contigs_bgz.write_text(
        f">NZ_BACT_01\n{bact_dna}\n"
        f">NZ_BACT_02\n{bact2_dna}\n"
        f">NZ_ARCH_CIRC\n{arch_circ_dna}\n"
        f">NC_VIR_01\n{vir_dna}\n"
        f">EP_CONTIG_01\n{euk_dna}\n",
        encoding="utf-8",
    )
    s.cds_bgz.write_text(
        ">MGP00000001\n" + ("ATGGCT" * 25) + "\n"
        ">MGP00000004\n" + ("ATGCCC" * 20) + "\n",
        encoding="utf-8",
    )

    # Marker files for MMseqs2 & Foldseek databases + ProstT5 weights dir
    s.mmseqs_proteins_db.write_bytes(b"mock-mmseqs-proteins")
    s.mmseqs_reps_db.write_bytes(b"mock-mmseqs-reps")
    for fdb in (s.foldseek_pdb_db, s.foldseek_afdb_sp_db, s.foldseek_cath50_db, s.foldseek_bfvd_db):
        fdb.write_bytes(b"mock-foldseek-db")
    s.foldseek_prostt5_dir.mkdir(parents=True, exist_ok=True)
    (s.foldseek_prostt5_dir / "weights.bin").write_bytes(b"mock-prostt5")

    with gzip.open(s.cath50_superfamilies_path, "wt", encoding="utf-8") as gf:
        gf.write("1xyzA00\t3.30.420.10\n")
        gf.write("2uvwB01\t1.10.287.110\n")

    con = duckdb.connect(str(s.duckdb_path))
    con.execute("""
        CREATE TABLE genomes (
            assembly_accession VARCHAR, domain VARCHAR, organism_name VARCHAR,
            genus VARCHAR, taxid INTEGER, biosample VARCHAR, bioproject VARCHAR,
            assembly_level VARCHAR, seq_rel_date VARCHAR, genome_size BIGINT,
            n_contigs INTEGER, n_proteins INTEGER, host VARCHAR, taxonomy VARCHAR
        );
        CREATE TABLE contigs (
            contig_id VARCHAR, assembly_accession VARCHAR, description VARCHAR,
            length INTEGER, gc_content DOUBLE, is_circular BOOLEAN
        );
        CREATE TABLE proteins (
            protein_id VARCHAR, refseq_acc VARCHAR, contig_id VARCHAR,
            assembly_accession VARCHAR, gene_index INTEGER, start_pos INTEGER,
            end_pos INTEGER, strand VARCHAR, exon_count INTEGER, length_aa INTEGER,
            product VARCHAR, locus_tag VARCHAR, cluster_id VARCHAR,
            has_pfam BOOLEAN, pfam_summary VARCHAR, aa_seq VARCHAR, has_cds BOOLEAN
        );
        CREATE TABLE clusters (
            cluster_id VARCHAR, rep_protein_id VARCHAR, size INTEGER,
            n_genomes INTEGER, n_genera INTEGER, n_domains INTEGER,
            domains VARCHAR, is_cross_domain BOOLEAN, has_pfam BOOLEAN,
            pfam_summary VARCHAR, min_len INTEGER, median_len INTEGER,
            max_len INTEGER, dn_ds DOUBLE, dn_ds_pairs INTEGER,
            mean_seq_id DOUBLE, max_rel_date VARCHAR, min_rel_date VARCHAR
        );
        CREATE TABLE pfam_hits (
            cluster_id VARCHAR, rep_protein_id VARCHAR, pfam_acc VARCHAR,
            pfam_name VARCHAR, pfam_desc VARCHAR, clan VARCHAR,
            qstart INTEGER, qend INTEGER, evalue DOUBLE, bits DOUBLE
        );
        CREATE TABLE metadata (key VARCHAR PRIMARY KEY, value VARCHAR);
    """)

    con.executemany(
        "INSERT INTO genomes VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            ("GCF_000001.1", "Bacteria", "Escherichia coli K12", "Escherichia", 562, "SAMN0001", "PRJNA001", "Complete", "2025-06-01", 4600000, 1, 4, "", "Bacteria;Proteobacteria"),
            ("GCF_000005.1", "Bacteria", "Bacillus subtilis 168", "Bacillus", 1423, "SAMN0005", "PRJNA005", "Complete", "2025-03-10", 4200000, 1, 2, "", "Bacteria;Firmicutes"),
            ("GCF_000002.1", "Archaea", "Methanocaldococcus jannaschii", "Methanocaldococcus", 2190, "SAMN0002", "PRJNA002", "Complete", "2024-01-15", 1660000, 1, 1, "", "Archaea;Euryarchaeota"),
            ("GCF_000003.1", "Viruses", "Enterobacteria phage T4", "Tequatrovirus", 10665, "SAMN0003", "PRJNA003", "Complete", "2023-05-10", 168903, 1, 2, "Escherichia coli", "Viruses;Duplodnaviria"),
            ("EP00001", "Eukaryota", "Acanthamoeba castellanii", "Acanthamoeba", 5755, "", "EukProt_v3", "Proteome", "2022-03-01", 45000000, 1, 1, "", "Eukaryota;Amoebozoa"),
        ],
    )

    con.executemany(
        "INSERT INTO contigs VALUES (?, ?, ?, ?, ?, ?)",
        [
            ("NZ_BACT_01", "GCF_000001.1", "Escherichia coli chromosome <unsafe>", len(bact_dna), 0.50, False),
            ("NZ_BACT_02", "GCF_000005.1", "Bacillus subtilis chromosome", len(bact2_dna), 0.44, False),
            ("NZ_ARCH_CIRC", "GCF_000002.1", "Methanocaldococcus circular plasmid", len(arch_circ_dna), 0.40, True),
            ("NC_VIR_01", "GCF_000003.1", "Phage T4 genome", len(vir_dna), 0.45, False),
            ("EP_CONTIG_01", "EP00001", "Acanthamoeba scaffold 1", len(euk_dna), 0.55, False),
        ],
    )

    seq50_a = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSG"
    seq50_b = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSA"
    seq40_dm = "MADQLTEEQIAEFKEAFSLFDKDGDGTITTKELGTVMRSL"
    seq35_ar = "MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVV"

    con.executemany(
        "INSERT INTO proteins VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            ("MGP00000009", "WP_000000009.1", "NZ_BACT_01", "GCF_000001.1", 0, 10, 60, "+", 1, 40, "upstream hypothetical", "EC_0001", "MGC0000004", False, "", seq40_dm, False),
            ("MGP00000001", "WP_000000001.1", "NZ_BACT_01", "GCF_000001.1", 1, 51, 200, "+", 1, 50, "serine kinase <tag>", "EC_0002", "MGC0000001", True, "PF00069:Pkinase", seq50_a, True),
            ("MGP00000004", "WP_000000004.1", "NZ_BACT_01", "GCF_000001.1", 2, 230, 350, "+", 1, 40, "dark matter protein A", "EC_0003", "MGC0000002", False, "", seq40_dm, True),
            ("MGP00000005", "WP_000000005.1", "NZ_BACT_01", "GCF_000001.1", 3, 370, 490, "-", 1, 40, "dark matter protein B", "EC_0004", "MGC0000002", False, "", seq40_dm, False),
            ("MGP00000003", "WP_000000003.1", "NZ_BACT_02", "GCF_000005.1", 0, 20, 170, "+", 1, 50, "bacillus kinase", "BS_0001", "MGC0000001", True, "PF00069:Pkinase", seq50_b, False),
            ("MGP00000006", "WP_000000006.1", "NZ_BACT_02", "GCF_000005.1", 1, 200, 320, "+", 1, 40, "dark matter protein C", "BS_0002", "MGC0000002", False, "", seq40_dm, False),
            ("MGP00000007", "YP_000000007.1", "NC_VIR_01", "GCF_000003.1", 0, 40, 160, "+", 1, 40, "phage dark matter 1", "T4_0001", "MGC0000002", False, "", seq40_dm, False),
            ("MGP00000008", "YP_000000008.1", "NC_VIR_01", "GCF_000003.1", 1, 180, 300, "+", 1, 40, "phage dark matter 2", "T4_0002", "MGC0000002", False, "", seq40_dm, False),
            ("MGP00000002", "EP00001_P000001", "EP_CONTIG_01", "EP00001", 0, 10, 160, "+", 3, 50, "eukaryotic kinase", "EP_0001", "MGC0000001", True, "PF00069:Pkinase", seq50_b, False),
            ("MGP00000010", "WP_000000010.1", "NZ_ARCH_CIRC", "GCF_000002.1", 0, 250, 295, "+", 1, 35, "archaeal fast-evolving ORF", "MJ_0001", "MGC0000003", False, "", seq35_ar, False),
        ],
    )

    con.executemany(
        "INSERT INTO clusters VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            ("MGC0000002", "MGP00000004", 5, 3, 3, 2, "Bacteria,Viruses", True, False, "", 40, 40, 40, 0.25, 6, 0.62, "2025-06-01", "2023-05-10"),
            ("MGC0000001", "MGP00000001", 3, 3, 3, 2, "Bacteria,Eukaryota", True, True, "PF00069:Pkinase", 50, 50, 50, 0.18, 3, 0.74, "2025-06-01", "2022-03-01"),
            ("MGC0000003", "MGP00000010", 1, 1, 1, 1, "Archaea", False, False, "", 35, 35, 35, 2.40, 1, 0.85, "2024-01-15", "2024-01-15"),
            ("MGC0000004", "MGP00000009", 1, 1, 1, 1, "Bacteria", False, False, "", 40, 40, 40, None, 0, 1.00, "2025-06-01", "2025-06-01"),
        ],
    )

    con.executemany(
        "INSERT INTO pfam_hits VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            ("MGC0000001", "MGP00000001", "PF00069", "Pkinase", "Protein kinase domain", "CL0016", 5, 48, 1.2e-18, 84.5),
        ],
    )

    stats = {
        "n_genomes": 5,
        "n_contigs": 5,
        "n_proteins": 10,
        "n_clusters": 4,
        "n_clusters_ge5": 1,
        "n_dark_matter_ge5": 1,
        "n_cross_domain": 2,
        "n_clusters_with_dnds": 3,
        "by_domain": {
            "Archaea": {"genomes": 1, "proteins": 1},
            "Bacteria": {"genomes": 2, "proteins": 6},
            "Eukaryota": {"genomes": 1, "proteins": 1},
            "Viruses": {"genomes": 1, "proteins": 2},
        },
    }
    con.executemany(
        "INSERT INTO metadata VALUES (?, ?)",
        [
            ("db_version", "open-mgdb-v0.3-fixture000001"),
            ("built_utc", "2026-01-01T00:00:00+00:00"),
            ("stats_json", json.dumps(stats)),
        ],
    )
    con.close()
    return s


@pytest.fixture
def core_settings(tmp_path: Path) -> Settings:
    return build_populated_core(tmp_path)


def mcp_post(client: TestClient, headers: dict[str, str], payload: dict[str, Any]) -> dict[str, Any]:
    r = client.post(
        "/mcp",
        headers={
            "Content-Type": "application/json",
            "Accept": "application/json, text/event-stream",
            **headers,
        },
        json=payload,
    )
    assert r.status_code == 200, f"HTTP {r.status_code}: {r.text}"
    text = r.text.strip()
    if "text/event-stream" in r.headers.get("content-type", "") or text.startswith(("event:", "data:")):
        objs = []
        for line in text.splitlines():
            if line.startswith("data:"):
                raw = line[5:].strip()
                if raw:
                    objs.append(json.loads(raw))
        return objs[-1]
    return r.json()


def mcp_init_headers(client: TestClient, headers: dict[str, str], *, stateless: bool = False) -> dict[str, str]:
    hdrs = dict(headers)
    if stateless:
        return hdrs
    init_r = client.post(
        "/mcp",
        headers={"Content-Type": "application/json", "Accept": "application/json, text/event-stream", **hdrs},
        json={
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": {
                "protocolVersion": "2025-03-26",
                "capabilities": {},
                "clientInfo": {"name": "ci-test", "version": "1.0"},
            },
        },
    )
    assert init_r.status_code == 200, init_r.text
    sid = init_r.headers.get("mcp-session-id")
    if sid:
        hdrs["mcp-session-id"] = sid
    client.post(
        "/mcp",
        headers={"Content-Type": "application/json", "Accept": "application/json, text/event-stream", **hdrs},
        json={"jsonrpc": "2.0", "method": "notifications/initialized"},
    )
    return hdrs


def mcp_list_tools(client: TestClient, headers: dict[str, str] | None = None, *, stateless: bool = False) -> list[str]:
    hdrs = mcp_init_headers(client, headers or {}, stateless=stateless)
    res = mcp_post(client, hdrs, {"jsonrpc": "2.0", "id": 2, "method": "tools/list", "params": {}})
    return sorted(t["name"] for t in res["result"]["tools"])


def mcp_call(
    client: TestClient,
    headers: dict[str, str],
    tool_name: str,
    arguments: dict[str, Any],
    *,
    stateless: bool = False,
) -> dict[str, Any]:
    hdrs = mcp_init_headers(client, headers, stateless=stateless)
    res = mcp_post(
        client,
        hdrs,
        {"jsonrpc": "2.0", "id": 2, "method": "tools/call", "params": {"name": tool_name, "arguments": arguments}},
    )
    result_obj = res["result"]
    if "structuredContent" in result_obj and result_obj["structuredContent"]:
        return result_obj["structuredContent"]
    return json.loads(result_obj["content"][0]["text"])
