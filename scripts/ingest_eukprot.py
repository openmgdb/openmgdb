#!/usr/bin/env python3
"""Incrementally ingest EukProt v3 TCS (196 diverse eukaryotes, CC BY 4.0) into openmgdb.

Preserves all existing RefSeq genomes, contigs, CDSs, and precomputed RefSeq Nei-Gojobori dN/dS,
appends EukProt v3 TCS proteins, re-clusters all proteins with MMseqs2 linclust, annotates all
cluster representatives against Pfam-A.seed, rebuilds open_mgdb.duckdb + MMseqs2 prefilter index.
"""
from __future__ import annotations

import argparse
import collections
import concurrent.futures as cf
import csv
import datetime
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import time
from pathlib import Path
from typing import List, Tuple

import duckdb

ROOT = Path(
    os.environ.get("OPENMGDB_ROOT")
    or os.environ.get("OPEN_MGDB_ROOT")
    or Path(__file__).resolve().parent.parent
).resolve()
DATA = ROOT / "data"
DB_DIR = ROOT / "db"
MMSEQS_DIR = DB_DIR / "mmseqs"
TMP_DIR = ROOT / "tmp/eukprot_build"
TMP_DIR.mkdir(parents=True, exist_ok=True)
THREADS = min(64, os.cpu_count() or 16)


def run_cmd(cmd: List[str], desc: str = ""):
    t0 = time.time()
    print(f"[CMD] {desc or cmd[0]}: {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, check=True)
    print(f"[OK] {desc or cmd[0]} ({time.time()-t0:.1f}s)", flush=True)


def parse_eukprot_fasta(path: Path) -> dict:
    """Parse one EukProt v3 TCS FASTA (e.g. EP00002_Diphylleia_rotans.fasta)."""
    stem = path.name
    for suf in (".fasta.gz", ".faa.gz", ".fa.gz", ".fasta", ".faa", ".fa"):
        if stem.endswith(suf):
            stem = stem[: -len(suf)]
            break
    parts = stem.split("_")
    ep_id = parts[0] if parts[0].startswith("EP") else f"EP_{stem[:16]}"
    org_name = " ".join(parts[1:]).replace("_", " ").strip() or stem
    genus = org_name.split()[0] if org_name else "Eukaryota"

    opener = gzip.open if path.suffix == ".gz" else open
    prots = []
    seen_seqs = set()
    cur_id = None
    cur_desc = ""
    chunks = []

    def flush():
        if cur_id is None:
            return
        seq = re.sub(r"[^A-Za-z]", "", "".join(chunks)).upper().rstrip("*")
        if len(seq) < 25 or len(seq) > 25000:
            return
        # Deduplicate exact isoform duplicates within the same species to keep cluster index crisp
        h = hashlib.blake2b(seq.encode(), digest_size=12).digest()
        if h in seen_seqs:
            return
        seen_seqs.add(h)
        prots.append((cur_id[:80], cur_desc[:200], seq))

    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                flush()
                hdr = line[1:].strip()
                hp = hdr.split(None, 1)
                cur_id = hp[0].replace("\t", " ")
                cur_desc = (hp[1] if len(hp) > 1 else "").replace("\t", " ")
                chunks = []
            else:
                chunks.append(line.strip())
        flush()

    return {
        "ep_id": ep_id,
        "organism_name": org_name,
        "genus": genus,
        "proteins": prots,
    }


def main():
    ap = argparse.ArgumentParser(description="Ingest EukProt v3 TCS proteomes into openmgdb.")
    ap.add_argument(
        "--delete-raw-fastas",
        action="store_true",
        help="Delete data/eukprot/fastas ONLY after all DB and MMseqs2 index builds succeed (preserved by default).",
    )
    args = ap.parse_args()

    t_start = time.time()
    duck_path = DB_DIR / "open_mgdb.duckdb"
    if not duck_path.exists():
        raise FileNotFoundError(f"Expected existing {duck_path}")

    # 1. Discover EukProt v3 TCS FASTA files
    euk_root = DATA / "eukprot/fastas"
    fastas = sorted([
        p for p in euk_root.rglob("*")
        if p.is_file() and p.name.endswith((".fasta", ".fa", ".faa", ".fasta.gz", ".faa.gz")) and not p.name.startswith("._")
    ])
    print(f"[STEP 1] Found {len(fastas)} EukProt v3 TCS proteome FASTAs. Parsing in parallel...", flush=True)
    if not fastas:
        raise RuntimeError(f"No FASTA files found under {euk_root}")

    t0 = time.time()
    parsed = []
    with cf.ProcessPoolExecutor(max_workers=min(32, THREADS)) as ex:
        for res in ex.map(parse_eukprot_fasta, fastas):
            if res["proteins"]:
                parsed.append(res)
    total_ep = sum(len(x["proteins"]) for x in parsed)
    print(f"[STEP 1] Parsed {len(parsed)} EukProt species, {total_ep:,} deduplicated proteins ({time.time()-t0:.1f}s)", flush=True)

    # 2. Export existing RefSeq tables & dN/dS from current DuckDB (skipping any prior EukProt rows for idempotency)
    staging = TMP_DIR / "staging"
    staging.mkdir(exist_ok=True)
    con_old = duckdb.connect(str(duck_path), read_only=True)
    max_refseq_num = con_old.execute("""
        SELECT COALESCE(MAX(CAST(SUBSTR(protein_id, 4) AS INTEGER)), 0)
        FROM proteins
        WHERE NOT starts_with(assembly_accession, 'EP')
    """).fetchone()[0]
    print(f"[STEP 2] Preserving RefSeq core (max MGP id = {max_refseq_num:,}) & precomputed dN/dS...", flush=True)

    refseq_genomes_p = staging / "refseq_genomes.parquet"
    refseq_contigs_p = staging / "refseq_contigs.parquet"
    refseq_proteins_p = staging / "refseq_proteins.parquet"
    refseq_dnds_p = staging / "refseq_dnds.parquet"

    con_old.execute(f"COPY (SELECT * FROM genomes WHERE NOT starts_with(assembly_accession, 'EP')) TO '{refseq_genomes_p}' (FORMAT PARQUET);")
    con_old.execute(f"COPY (SELECT * FROM contigs WHERE NOT starts_with(assembly_accession, 'EP')) TO '{refseq_contigs_p}' (FORMAT PARQUET);")
    con_old.execute(f"""
        COPY (
            SELECT protein_id, refseq_acc, contig_id, assembly_accession, gene_index,
                   start_pos, end_pos, strand, exon_count, length_aa, product, locus_tag, aa_seq, has_cds
            FROM proteins
            WHERE NOT starts_with(assembly_accession, 'EP')
        ) TO '{refseq_proteins_p}' (FORMAT PARQUET);
    """)
    con_old.execute(f"""
        COPY (
            SELECT p.protein_id, c.dn_ds, c.dn_ds_pairs, c.mean_seq_id
            FROM proteins p
            JOIN clusters c ON p.cluster_id = c.cluster_id
            WHERE c.dn_ds IS NOT NULL AND NOT starts_with(p.assembly_accession, 'EP')
        ) TO '{refseq_dnds_p}' (FORMAT PARQUET);
    """)
    con_old.close()

    # 3. Write combined proteins.faa (RefSeq + EukProt) and EukProt staging TSVs
    print("[STEP 3] Writing unified proteins.faa (RefSeq + EukProt v3 TCS) and staging TSVs...", flush=True)
    t0 = time.time()
    euk_genomes_tsv = staging / "euk_genomes.tsv"
    euk_contigs_tsv = staging / "euk_contigs.tsv"
    euk_proteins_tsv = staging / "euk_proteins.tsv"
    proteins_faa = DB_DIR / "proteins.faa"

    # Re-write proteins.faa cleanly from RefSeq parquet + EukProt
    con_tmp = duckdb.connect()
    ref_rows = con_tmp.execute(f"SELECT protein_id, aa_seq FROM read_parquet('{refseq_proteins_p}') ORDER BY protein_id").fetchall()
    con_tmp.close()

    mgp_id = max_refseq_num
    with (
        proteins_faa.open("w") as pfh,
        euk_genomes_tsv.open("w", newline="") as gf,
        euk_contigs_tsv.open("w", newline="") as ctf,
        euk_proteins_tsv.open("w", newline="") as ptf,
    ):
        for pid, aa in ref_rows:
            pfh.write(f">{pid}\n{aa}\n")

        gw = csv.writer(gf, delimiter="\t", lineterminator="\n")
        cw = csv.writer(ctf, delimiter="\t", lineterminator="\n")
        pw = csv.writer(ptf, delimiter="\t", lineterminator="\n")
        gw.writerow(["assembly_accession","domain","organism_name","genus","taxid","biosample","bioproject","assembly_level","seq_rel_date","genome_size","n_contigs","n_proteins","host","taxonomy"])
        cw.writerow(["contig_id","assembly_accession","description","length","gc_content","is_circular"])
        pw.writerow(["protein_id","refseq_acc","contig_id","assembly_accession","gene_index","start_pos","end_pos","strand","exon_count","length_aa","product","locus_tag","aa_seq","has_cds"])

        for sp in parsed:
            ep_id = sp["ep_id"]
            cid = f"{ep_id}_proteome"
            n_prots = len(sp["proteins"])
            gw.writerow([
                ep_id, "Eukaryota", sp["organism_name"][:200], sp["genus"][:100], 0,
                "", "EukProt_v3_TCS", "Proteome", "2022/07/01", 0, 1, n_prots, "", "Eukaryota; EukProt v3 TCS (CC BY 4.0)"
            ])
            cw.writerow([cid, ep_id, f"EukProt v3 TCS predicted proteome: {sp['organism_name']}"[:300], 0, 0.0, False])
            for idx, (orig_id, desc, aa) in enumerate(sp["proteins"]):
                mgp_id += 1
                mpid = f"MGP{mgp_id:08d}"
                pfh.write(f">{mpid}\n{aa}\n")
                pw.writerow([
                    mpid, orig_id, cid, ep_id, idx, 0, 0, ".", 1, len(aa),
                    desc or "EukProt predicted protein", orig_id, aa, False
                ])

    print(f"[STEP 3] Total proteins in openmgdb: {mgp_id:,} (RefSeq={len(ref_rows):,} + EukProt={total_ep:,}) in {time.time()-t0:.1f}s", flush=True)

    # 4. Rebuild MMseqs2 protein DB + linclust + Pfam-A annotation
    print("[STEP 4] Rebuilding MMseqs2 protein DB & linclust across all proteins...", flush=True)
    pdb = MMSEQS_DIR / "proteins_db"
    cdb = MMSEQS_DIR / "clusters_db"
    repdb = MMSEQS_DIR / "reps_db"
    for p in MMSEQS_DIR.glob("*"):
        if p.is_file() or p.is_symlink():
            p.unlink()

    run_cmd(["mmseqs", "createdb", str(proteins_faa), str(pdb), "-v", "2"], "mmseqs createdb")
    mm_tmp = TMP_DIR / "mm_cluster"
    mm_tmp.mkdir(exist_ok=True)
    run_cmd([
        "mmseqs", "linclust", str(pdb), str(cdb), str(mm_tmp),
        "--min-seq-id", "0.3", "-c", "0.8", "--cov-mode", "0",
        "--threads", str(THREADS), "-v", "2"
    ], "mmseqs linclust")
    shutil.rmtree(mm_tmp, ignore_errors=True)

    clusters_tsv = staging / "clusters_raw.tsv"
    run_cmd(["mmseqs", "createtsv", str(pdb), str(pdb), str(cdb), str(clusters_tsv), "--threads", str(THREADS), "-v", "2"], "mmseqs createtsv")

    print("[STEP 5] Annotating all cluster representatives against Pfam-A.seed...", flush=True)
    run_cmd(["mmseqs", "createsubdb", str(cdb), str(pdb), str(repdb), "-v", "2"], "mmseqs createsubdb reps")
    pfam_res = MMSEQS_DIR / "pfam_res"
    pfam_tsv = staging / "pfam_raw.tsv"
    pfam_tmp = TMP_DIR / "mm_pfam"
    pfam_tmp.mkdir(exist_ok=True)
    pfam_db = DATA / "pfam/pfam_a_seed"
    run_cmd([
        "mmseqs", "search", str(repdb), str(pfam_db), str(pfam_res), str(pfam_tmp),
        "-e", "1e-3", "-s", "4.0", "--max-seqs", "10",
        "--threads", str(THREADS), "-v", "2"
    ], "mmseqs search Pfam-A")
    run_cmd([
        "mmseqs", "convertalis", str(repdb), str(pfam_db), str(pfam_res), str(pfam_tsv),
        "--format-output", "query,target,qstart,qend,evalue,bits",
        "--threads", str(THREADS), "-v", "2"
    ], "mmseqs convertalis Pfam-A")
    shutil.rmtree(pfam_tmp, ignore_errors=True)
    for p in MMSEQS_DIR.glob("pfam_res*"):
        p.unlink(missing_ok=True)

    # Parse Pfam clans metadata
    pfam_meta_tsv = staging / "pfam_meta.tsv"
    clans_gz = DATA / "pfam/Pfam-A.clans.tsv.gz"
    with pfam_meta_tsv.open("w", newline="") as pf:
        pw = csv.writer(pf, delimiter="\t", lineterminator="\n")
        pw.writerow(["pfam_acc", "clan_acc", "clan_name", "pfam_name", "pfam_desc"])
        if clans_gz.exists():
            with gzip.open(clans_gz, "rt", encoding="utf-8", errors="replace") as cf_in:
                for line in cf_in:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) >= 5:
                        pw.writerow(parts[:5])

    # 6. Rebuild DuckDB cleanly into new temp file then atomic swap
    print("[STEP 6] Rebuilding open_mgdb.duckdb with RefSeq + EukProt v3 TCS...", flush=True)
    t0 = time.time()
    new_duck = DB_DIR / "open_mgdb.duckdb.new"
    if new_duck.exists():
        new_duck.unlink()
    con = duckdb.connect(str(new_duck))
    con.execute(f"PRAGMA threads={THREADS};")
    con.execute("PRAGMA memory_limit='64GB';")

    con.execute(f"""
        CREATE TABLE genomes AS
        SELECT * FROM read_parquet('{refseq_genomes_p}')
        UNION ALL
        SELECT * FROM read_csv('{euk_genomes_tsv}', delim='\t', header=true, quote='', escape='', types={{
            'assembly_accession': 'VARCHAR', 'domain': 'VARCHAR', 'organism_name': 'VARCHAR',
            'genus': 'VARCHAR', 'taxid': 'INTEGER', 'biosample': 'VARCHAR', 'bioproject': 'VARCHAR',
            'assembly_level': 'VARCHAR', 'seq_rel_date': 'VARCHAR', 'genome_size': 'BIGINT',
            'n_contigs': 'INTEGER', 'n_proteins': 'INTEGER', 'host': 'VARCHAR', 'taxonomy': 'VARCHAR'
        }});

        CREATE TABLE contigs AS
        SELECT * FROM read_parquet('{refseq_contigs_p}')
        UNION ALL
        SELECT * FROM read_csv('{euk_contigs_tsv}', delim='\t', header=true, quote='', escape='', types={{
            'contig_id': 'VARCHAR', 'assembly_accession': 'VARCHAR', 'description': 'VARCHAR',
            'length': 'INTEGER', 'gc_content': 'DOUBLE', 'is_circular': 'BOOLEAN'
        }});

        CREATE TEMP TABLE proteins_raw AS
        SELECT * FROM read_parquet('{refseq_proteins_p}')
        UNION ALL
        SELECT * FROM read_csv('{euk_proteins_tsv}', delim='\t', header=true, quote='', escape='', types={{
            'protein_id': 'VARCHAR', 'refseq_acc': 'VARCHAR', 'contig_id': 'VARCHAR',
            'assembly_accession': 'VARCHAR', 'gene_index': 'INTEGER', 'start_pos': 'INTEGER',
            'end_pos': 'INTEGER', 'strand': 'VARCHAR', 'exon_count': 'INTEGER',
            'length_aa': 'INTEGER', 'product': 'VARCHAR', 'locus_tag': 'VARCHAR',
            'aa_seq': 'VARCHAR', 'has_cds': 'BOOLEAN'
        }});

        CREATE TEMP TABLE cluster_map AS
        SELECT column0 AS rep_protein_id, column1 AS protein_id
        FROM read_csv('{clusters_tsv}', delim='\t', header=false);

        CREATE TEMP TABLE rep_ids AS
        SELECT
            rep_protein_id,
            'MGC' || lpad(CAST(row_number() OVER (ORDER BY count(*) DESC, rep_protein_id) AS VARCHAR), 7, '0') AS cluster_id
        FROM cluster_map
        GROUP BY rep_protein_id;

        CREATE TEMP TABLE pfam_meta AS
        SELECT * FROM read_csv('{pfam_meta_tsv}', delim='\t', header=true, quote='', escape='');

        CREATE TABLE pfam_hits AS
        SELECT
            r.cluster_id,
            p.column0 AS rep_protein_id,
            split_part(p.column1, '.', 1) AS pfam_acc,
            coalesce(m.pfam_name, p.column1) AS pfam_name,
            coalesce(m.pfam_desc, '') AS pfam_desc,
            coalesce(m.clan_name, '') AS clan,
            CAST(p.column2 AS INTEGER) AS qstart,
            CAST(p.column3 AS INTEGER) AS qend,
            CAST(p.column4 AS DOUBLE) AS evalue,
            CAST(p.column5 AS DOUBLE) AS bits
        FROM read_csv('{pfam_tsv}', delim='\t', header=false) p
        JOIN rep_ids r ON p.column0 = r.rep_protein_id
        LEFT JOIN pfam_meta m ON split_part(p.column1, '.', 1) = m.pfam_acc
        ORDER BY r.cluster_id, evalue ASC;

        CREATE TEMP TABLE cluster_pfam AS
        SELECT
            cluster_id,
            true AS has_pfam,
            string_agg(DISTINCT pfam_acc || ':' || pfam_name, '; ' ORDER BY pfam_acc || ':' || pfam_name) AS pfam_summary
        FROM (
            SELECT cluster_id, pfam_acc, pfam_name,
                   row_number() OVER (PARTITION BY cluster_id, pfam_acc ORDER BY evalue ASC) AS rn
            FROM pfam_hits
        )
        WHERE rn = 1
        GROUP BY cluster_id;

        CREATE TEMP TABLE cluster_dnds AS
        SELECT
            r.cluster_id,
            round(median(d.dn_ds), 4) AS dn_ds,
            CAST(max(d.dn_ds_pairs) AS INTEGER) AS dn_ds_pairs,
            round(avg(d.mean_seq_id), 4) AS mean_seq_id
        FROM read_parquet('{refseq_dnds_p}') d
        JOIN cluster_map cm ON d.protein_id = cm.protein_id
        JOIN rep_ids r ON cm.rep_protein_id = r.rep_protein_id
        GROUP BY r.cluster_id;

        CREATE TABLE proteins AS
        SELECT
            p.protein_id,
            p.refseq_acc,
            p.contig_id,
            p.assembly_accession,
            p.gene_index,
            p.start_pos,
            p.end_pos,
            p.strand,
            p.exon_count,
            p.length_aa,
            p.product,
            p.locus_tag,
            r.cluster_id,
            coalesce(cp.has_pfam, false) AS has_pfam,
            coalesce(cp.pfam_summary, '') AS pfam_summary,
            p.aa_seq,
            p.has_cds
        FROM proteins_raw p
        JOIN cluster_map cm ON p.protein_id = cm.protein_id
        JOIN rep_ids r ON cm.rep_protein_id = r.rep_protein_id
        LEFT JOIN cluster_pfam cp ON r.cluster_id = cp.cluster_id
        ORDER BY p.contig_id, p.gene_index;

        CREATE TABLE clusters AS
        SELECT
            r.cluster_id,
            r.rep_protein_id,
            CAST(count(*) AS INTEGER) AS size,
            CAST(count(DISTINCT p.assembly_accession) AS INTEGER) AS n_genomes,
            CAST(count(DISTINCT g.genus) AS INTEGER) AS n_genera,
            CAST(count(DISTINCT g.domain) AS INTEGER) AS n_domains,
            string_agg(DISTINCT g.domain, ',' ORDER BY g.domain) AS domains,
            (count(DISTINCT g.domain) > 1) AS is_cross_domain,
            coalesce(cp.has_pfam, false) AS has_pfam,
            coalesce(cp.pfam_summary, '') AS pfam_summary,
            CAST(min(p.length_aa) AS INTEGER) AS min_len,
            CAST(median(p.length_aa) AS INTEGER) AS median_len,
            CAST(max(p.length_aa) AS INTEGER) AS max_len,
            d.dn_ds,
            coalesce(d.dn_ds_pairs, 0) AS dn_ds_pairs,
            coalesce(d.mean_seq_id, 1.0) AS mean_seq_id,
            max(g.seq_rel_date) AS max_rel_date,
            min(g.seq_rel_date) AS min_rel_date
        FROM proteins p
        JOIN genomes g ON p.assembly_accession = g.assembly_accession
        JOIN rep_ids r ON p.cluster_id = r.cluster_id
        LEFT JOIN cluster_pfam cp ON r.cluster_id = cp.cluster_id
        LEFT JOIN cluster_dnds d ON r.cluster_id = d.cluster_id
        GROUP BY r.cluster_id, r.rep_protein_id, cp.has_pfam, cp.pfam_summary, d.dn_ds, d.dn_ds_pairs, d.mean_seq_id
        ORDER BY size DESC, r.cluster_id;

        CREATE INDEX idx_proteins_id ON proteins(protein_id);
        CREATE INDEX idx_proteins_refseq ON proteins(refseq_acc);
        CREATE INDEX idx_proteins_cluster ON proteins(cluster_id);
        CREATE INDEX idx_proteins_contig ON proteins(contig_id);
        CREATE INDEX idx_clusters_id ON clusters(cluster_id);
        CREATE INDEX idx_pfam_cluster ON pfam_hits(cluster_id);
        CREATE INDEX idx_contigs_id ON contigs(contig_id);
        CREATE INDEX idx_genomes_acc ON genomes(assembly_accession);
    """)

    stats = {}
    for qname, sql in [
        ("n_genomes", "SELECT count(*) FROM genomes"),
        ("n_contigs", "SELECT count(*) FROM contigs"),
        ("n_proteins", "SELECT count(*) FROM proteins"),
        ("n_clusters", "SELECT count(*) FROM clusters"),
        ("n_clusters_ge5", "SELECT count(*) FROM clusters WHERE size >= 5"),
        ("n_dark_matter_ge5", "SELECT count(*) FROM clusters WHERE size >= 5 AND NOT has_pfam"),
        ("n_cross_domain", "SELECT count(*) FROM clusters WHERE is_cross_domain"),
        ("n_clusters_with_dnds", "SELECT count(*) FROM clusters WHERE dn_ds IS NOT NULL"),
    ]:
        stats[qname] = con.execute(sql).fetchone()[0]
    domain_counts = con.execute("SELECT domain, count(*), sum(n_proteins) FROM genomes GROUP BY domain ORDER BY domain").fetchall()
    stats["by_domain"] = {d: {"genomes": int(ng), "proteins": int(np_)} for d, ng, np_ in domain_counts}
    db_version = "open-mgdb-v0.3-" + hashlib.sha256(json.dumps(stats, sort_keys=True).encode()).hexdigest()[:12]
    con.execute("CREATE TABLE metadata (key VARCHAR PRIMARY KEY, value VARCHAR);")
    con.execute("INSERT INTO metadata VALUES ('db_version', ?), ('built_utc', ?), ('stats_json', ?)", [
        db_version,
        datetime.datetime.now(datetime.timezone.utc).isoformat(),
        json.dumps(stats),
    ])
    con.close()

    # Atomic swap
    new_duck.replace(duck_path)
    print(f"[STEP 6] Rebuilt open_mgdb.duckdb in {time.time()-t0:.1f}s! Version: {db_version}", flush=True)
    print(json.dumps(stats, indent=2), flush=True)

    # Clean up staging directory created by this run
    shutil.rmtree(TMP_DIR, ignore_errors=True)

    # Rebuild MMseqs2 prefilter index if >35 GB free
    free_gb = shutil.disk_usage(str(DB_DIR)).free / (1024**3)
    print(f"[DISK] Free space on /: {free_gb:.1f} GiB", flush=True)
    if free_gb > 35.0:
        idx_tmp = ROOT / "tmp/mm_idx"
        idx_tmp.mkdir(parents=True, exist_ok=True)
        run_cmd(["mmseqs", "createindex", str(pdb), str(idx_tmp), "--threads", str(THREADS), "-v", "2"], "mmseqs createindex proteins_db")
        if repdb.exists():
            reps_tmp = ROOT / "tmp/mm_reps_idx"
            reps_tmp.mkdir(parents=True, exist_ok=True)
            run_cmd(["mmseqs", "createindex", str(repdb), str(reps_tmp), "--threads", str(THREADS), "-s", "5.7", "-v", "2"], "mmseqs createindex reps_db")
            shutil.rmtree(reps_tmp, ignore_errors=True)
        shutil.rmtree(idx_tmp, ignore_errors=True)
    else:
        raise RuntimeError(
            f"Insufficient free disk space ({free_gb:.1f} GiB <= 35.0 GiB) to build required MMseqs2 prefilter indexes."
        )

    if args.delete_raw_fastas:
        print(f"[CLEANUP] Removing raw EukProt FASTAs at {euk_root} (--delete-raw-fastas)...", flush=True)
        shutil.rmtree(euk_root, ignore_errors=True)
    else:
        print(f"[INFO] Preserved raw EukProt FASTAs at {euk_root} (pass --delete-raw-fastas to remove).", flush=True)

    print(f"[DONE] EukProt v3 TCS ingestion complete in {(time.time()-t_start)/60:.1f} min!", flush=True)


if __name__ == "__main__":
    main()
