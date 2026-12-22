#!/usr/bin/env python3
"""Ingest downloaded RefSeq viral + prokaryotic + archaeal + eukaryotic genomes into openmgdb.

Builds:
  - db/contigs.fna.bgz (+ .fai, .gzi) for O(1) flanking DNA retrieval
  - db/cds.fna.bgz (+ .fai, .gzi) for nucleotide CDS retrieval & dN/dS
  - db/proteins.faa (+ MMseqs2 DB & cluster DB)
  - Pfam-A domain annotations (via MMseqs2 profile search on cluster reps)
  - Nei-Gojobori dN/dS & sequence conservation per cluster (via MMseqs2 alignments)
  - db/open_mgdb.duckdb analytical database
"""
from __future__ import annotations

import argparse
import collections
import concurrent.futures as cf
import csv
import datetime
import gzip
import hashlib
import itertools
import json
import math
import os
import re
import shutil
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import duckdb

ROOT = Path(
    os.environ.get("OPENMGDB_ROOT")
    or os.environ.get("OPEN_MGDB_ROOT")
    or Path(__file__).resolve().parent.parent
).resolve()
DATA = ROOT / "data"
DB_DIR = ROOT / "db"
TMP_DIR = ROOT / "tmp/build"
MMSEQS_DIR = DB_DIR / "mmseqs"

DB_DIR.mkdir(parents=True, exist_ok=True)
TMP_DIR.mkdir(parents=True, exist_ok=True)
MMSEQS_DIR.mkdir(parents=True, exist_ok=True)

THREADS = min(64, os.cpu_count() or 16)

CODON_TABLE = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","TCT":"S","TCC":"S","TCA":"S","TCG":"S",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","TGT":"C","TGC":"C","TGA":"*","TGG":"W",
    "CTT":"L","CTC":"L","CTA":"L","CTG":"L","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "CAT":"H","CAC":"H","CAA":"Q","CAG":"Q","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","ACT":"T","ACC":"T","ACA":"T","ACG":"T",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","AGT":"S","AGC":"S","AGA":"R","AGG":"R",
    "GTT":"V","GTC":"V","GTA":"V","GTG":"V","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "GAT":"D","GAC":"D","GAA":"E","GAG":"E","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}

COMP_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")

def revcomp(seq: str) -> str:
    return seq.translate(COMP_TABLE)[::-1]

NG_SITES: Dict[str, Tuple[float, float]] = {}
for codon, aa in CODON_TABLE.items():
    if aa == "*":
        continue
    syn = 0.0
    for pos in range(3):
        syn_muts = 0
        nonstop_muts = 0
        for b in "ACGT":
            if b == codon[pos]:
                continue
            mut = codon[:pos] + b + codon[pos+1:]
            maa = CODON_TABLE[mut]
            if maa != "*":
                nonstop_muts += 1
                if maa == aa:
                    syn_muts += 1
        if nonstop_muts > 0:
            syn += syn_muts / 3.0
    NG_SITES[codon] = (syn, 3.0 - syn)

NG_DIFFS: Dict[Tuple[str, str], Tuple[float, float]] = {}
def _precompute_ng_diffs():
    sense_codons = [c for c, a in CODON_TABLE.items() if a != "*"]
    for c1 in sense_codons:
        a1 = CODON_TABLE[c1]
        for c2 in sense_codons:
            if c1 == c2:
                continue
            a2 = CODON_TABLE[c2]
            diffs = [i for i in range(3) if c1[i] != c2[i]]
            nd = len(diffs)
            if nd == 1:
                NG_DIFFS[(c1, c2)] = (1.0, 0.0) if a1 == a2 else (0.0, 1.0)
            elif nd == 2:
                i, j = diffs
                sd_sum, nd_sum, paths = 0.0, 0.0, 0
                for first, second in ((i, j), (j, i)):
                    mid = list(c1)
                    mid[first] = c2[first]
                    mid_s = "".join(mid)
                    amid = CODON_TABLE[mid_s]
                    if amid == "*":
                        continue
                    paths += 1
                    sd_sum += (1.0 if a1 == amid else 0.0) + (1.0 if amid == a2 else 0.0)
                    nd_sum += (0.0 if a1 == amid else 1.0) + (0.0 if amid == a2 else 1.0)
                NG_DIFFS[(c1, c2)] = (sd_sum / paths, nd_sum / paths) if paths > 0 else (0.0, 2.0)
            else:
                sd_sum, nd_sum, paths = 0.0, 0.0, 0
                for perm in itertools.permutations((0, 1, 2)):
                    m1 = list(c1); m1[perm[0]] = c2[perm[0]]; m1s = "".join(m1)
                    m2 = list(m1); m2[perm[1]] = c2[perm[1]]; m2s = "".join(m2)
                    am1, am2 = CODON_TABLE[m1s], CODON_TABLE[m2s]
                    if am1 == "*" or am2 == "*":
                        continue
                    paths += 1
                    steps = [(a1, am1), (am1, am2), (am2, a2)]
                    sd_sum += sum(1.0 for x, y in steps if x == y)
                    nd_sum += sum(1.0 for x, y in steps if x != y)
                NG_DIFFS[(c1, c2)] = (sd_sum / paths, nd_sum / paths) if paths > 0 else (0.0, 3.0)

_precompute_ng_diffs()

def compute_pair_dn_ds(cds1: str, cds2: str, qstart: int, tstart: int, qaln: str, taln: str) -> Optional[Tuple[float, float, float]]:
    qi = qstart - 1
    ti = tstart - 1
    S_sites = 0.0
    N_sites = 0.0
    Sd = 0.0
    Nd = 0.0
    valid_codons = 0

    for qa, ta in zip(qaln, taln):
        q_has = qa != "-"
        t_has = ta != "-"
        if q_has and t_has:
            c1 = cds1[qi*3 : qi*3 + 3].upper()
            c2 = cds2[ti*3 : ti*3 + 3].upper()
            if len(c1) == 3 and len(c2) == 3 and c1 in NG_SITES and c2 in NG_SITES:
                s1, n1 = NG_SITES[c1]
                s2, n2 = NG_SITES[c2]
                S_sites += 0.5 * (s1 + s2)
                N_sites += 0.5 * (n1 + n2)
                if c1 != c2:
                    sd, nd = NG_DIFFS[(c1, c2)]
                    Sd += sd
                    Nd += nd
                valid_codons += 1
        if q_has:
            qi += 1
        if t_has:
            ti += 1

    if valid_codons < 30 or S_sites < 10.0 or N_sites < 20.0:
        return None
    ps = Sd / S_sites
    pn = Nd / N_sites
    if ps <= 0.0 or ps >= 0.74 or pn >= 0.74:
        return None
    ds = -0.75 * math.log(1.0 - (4.0 / 3.0) * ps)
    dn = -0.75 * math.log(1.0 - (4.0 / 3.0) * pn)
    if ds < 0.01 or ds > 3.0:
        return None
    return (dn, ds, dn / ds)


def run_cmd(cmd: List[str], desc: str = ""):
    t0 = time.time()
    print(f"[CMD] {desc or cmd[0]}: {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, check=True)
    print(f"[OK] {desc or cmd[0]} ({time.time()-t0:.1f}s)", flush=True)


def parse_fasta_gz(path: Path) -> List[Tuple[str, str, str]]:
    records = []
    cur_id = None
    cur_desc = ""
    chunks = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                if cur_id is not None:
                    records.append((cur_id, cur_desc, "".join(chunks)))
                hdr = line[1:].strip()
                parts = hdr.split(None, 1)
                cur_id = parts[0]
                cur_desc = parts[1] if len(parts) > 1 else ""
                chunks = []
            else:
                chunks.append(line.strip())
        if cur_id is not None:
            records.append((cur_id, cur_desc, "".join(chunks)))
    return records


def parse_one_genome(g: dict) -> dict:
    acc = g["assembly_accession"]
    gdir = DATA / "genomes" / g["domain"].lower() / acc
    pref = g["file_prefix"]
    fna_p = gdir / (pref + "_genomic.fna.gz")
    gff_p = gdir / (pref + "_genomic.gff.gz")
    faa_p = gdir / (pref + "_protein.faa.gz")
    cds_p = gdir / (pref + "_cds_from_genomic.fna.gz")

    if not (fna_p.exists() and gff_p.exists() and faa_p.exists()):
        return {"skipped": acc}

    contig_recs = parse_fasta_gz(fna_p)
    contigs_out = []
    contig_set = set()
    for cid, desc, seq in contig_recs:
        seq_u = seq.upper()
        nlen = len(seq_u)
        if nlen == 0:
            continue
        gc = (seq_u.count("G") + seq_u.count("C")) / nlen
        is_circ = "complete genome" in desc.lower() or "plasmid" in desc.lower() or "circular" in desc.lower()
        contig_set.add(cid)
        contigs_out.append((cid, acc, desc.replace("\t", " ")[:300], nlen, round(gc, 4), is_circ, seq_u))

    aa_map = {}
    for pid, desc, seq in parse_fasta_gz(faa_p):
        aa_map[pid] = seq.strip("*")

    cds_by_key = {}
    cds_by_pid = {}
    if cds_p.exists() and cds_p.stat().st_size > 0:
        try:
            for hdr_id, desc, seq in parse_fasta_gz(cds_p):
                full_hdr = hdr_id + " " + desc
                m_pid = re.search(r"\[protein_id=([^\]]+)\]", full_hdr)
                m_lt = re.search(r"\[locus_tag=([^\]]+)\]", full_hdr)
                if m_pid:
                    pid = m_pid.group(1)
                    lt = m_lt.group(1) if m_lt else ""
                    seq_u = seq.upper()
                    if lt:
                        cds_by_key[(pid, lt)] = seq_u
                    if pid not in cds_by_pid:
                        cds_by_pid[pid] = seq_u
        except Exception:
            pass

    cds_groups: Dict[Tuple[str, str, str], dict] = {}
    with gzip.open(gff_p, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            cid = parts[0]
            if cid not in contig_set:
                continue
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            attrs = {}
            for kv in parts[8].split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attrs[k] = v
            pid = attrs.get("protein_id") or attrs.get("Name")
            if not pid or pid not in aa_map:
                continue
            parent = attrs.get("Parent") or attrs.get("ID") or pid
            gkey = (cid, parent, pid)
            if gkey not in cds_groups:
                prod = attrs.get("product", "hypothetical protein")
                prod = prod.replace("%2C", ",").replace("%3B", ";").replace("%3D", "=").replace("%25", "%").replace("\t", " ")
                cds_groups[gkey] = {
                    "contig_id": cid,
                    "refseq_acc": pid,
                    "start_pos": start,
                    "end_pos": end,
                    "strand": strand,
                    "exon_count": 1,
                    "locus_tag": attrs.get("locus_tag", "").replace("\t", " "),
                    "product": prod[:250],
                }
            else:
                rec = cds_groups[gkey]
                rec["start_pos"] = min(rec["start_pos"], start)
                rec["end_pos"] = max(rec["end_pos"], end)
                rec["exon_count"] += 1

    by_contig = collections.defaultdict(list)
    for rec in cds_groups.values():
        by_contig[rec["contig_id"]].append(rec)

    proteins_out = []
    for cid, recs in by_contig.items():
        recs.sort(key=lambda r: (r["start_pos"], r["end_pos"]))
        for idx, rec in enumerate(recs):
            aa = aa_map[rec["refseq_acc"]]
            if len(aa) < 15:
                continue
            cds_seq = cds_by_key.get((rec["refseq_acc"], rec["locus_tag"])) or cds_by_pid.get(rec["refseq_acc"]) or ""
            if cds_seq and abs(len(cds_seq) - 3 * len(aa)) > 6:
                cds_seq = ""
            proteins_out.append((
                rec["refseq_acc"], cid, acc, idx,
                rec["start_pos"], rec["end_pos"], rec["strand"],
                rec["exon_count"], len(aa), rec["product"], rec["locus_tag"],
                aa, cds_seq,
            ))

    out_dir = TMP_DIR / "parsed"
    out_dir.mkdir(exist_ok=True)
    bundle_path = out_dir / f"{acc}.json.gz"
    with gzip.open(bundle_path, "wt", compresslevel=1) as bf:
        json.dump({
            "genome": {
                "assembly_accession": acc,
                "domain": g["domain"],
                "organism_name": g["organism_name"].replace("\t", " "),
                "genus": g["genus"].replace("\t", " "),
                "taxid": g["taxid"],
                "biosample": g["biosample"],
                "bioproject": g["bioproject"],
                "assembly_level": g["assembly_level"],
                "seq_rel_date": g["seq_rel_date"],
                "genome_size": sum(c[3] for c in contigs_out),
                "n_contigs": len(contigs_out),
                "n_proteins": len(proteins_out),
                "host": "",
                "taxonomy": g["domain"],
            },
            "contigs": contigs_out,
            "proteins": proteins_out,
        }, bf)
    return {"acc": acc, "n_contigs": len(contigs_out), "n_proteins": len(proteins_out), "bundle": str(bundle_path)}


def extract_cds_from_location(seq: str, loc_str: str) -> Tuple[int, int, str, int, str]:
    strand = "-" if loc_str.startswith("complement(") else "+"
    spans = re.findall(r"<?(\d+)\.\.>?(\d+)", loc_str)
    if not spans:
        return (0, 0, strand, 0, "")
    coords = [(int(a), int(b)) for a, b in spans]
    min_s = min(a for a, _ in coords)
    max_e = max(b for _, b in coords)
    parts = [seq[a-1:b] for a, b in coords if 1 <= a <= b <= len(seq)]
    nt = "".join(parts)
    if strand == "-":
        nt = revcomp(nt)
    return (min_s, max_e, strand, len(coords), nt)


def parse_viral_gbff(gbff_path: Path, contigs_fh, proteins_fh, cds_fh, genomes_tsv, contigs_tsv, proteins_tsv, start_mgp_id: int) -> int:
    print(f"[VIRAL] Parsing {gbff_path}...", flush=True)
    t0 = time.time()
    mgp_id = start_mgp_id
    n_records = 0
    n_prots = 0

    version = ""
    definition = ""
    organism = ""
    taxonomy_lines = []
    is_circular = False
    rel_date = ""
    in_features = False
    in_origin = False
    in_organism = False
    cur_feat_type = None
    cur_feat_loc = []
    cur_quals: Dict[str, List[str]] = collections.defaultdict(list)
    cur_qual_key = None
    features = []
    origin_chunks = []

    def flush_feature():
        nonlocal cur_feat_type, cur_feat_loc, cur_quals, cur_qual_key
        if cur_feat_type in ("source", "CDS"):
            features.append((cur_feat_type, "".join(cur_feat_loc), dict(cur_quals)))
        cur_feat_type = None
        cur_feat_loc = []
        cur_quals = collections.defaultdict(list)
        cur_qual_key = None

    def flush_record():
        nonlocal mgp_id, n_records, n_prots
        nonlocal version, definition, organism, taxonomy_lines, is_circular, rel_date
        nonlocal in_features, in_origin, in_organism, features, origin_chunks
        flush_feature()
        seq = "".join(origin_chunks).upper()
        if version and seq:
            n_records += 1
            nlen = len(seq)
            gc = (seq.count("G") + seq.count("C")) / nlen if nlen else 0.0
            tax_str = " ".join(taxonomy_lines).replace("\t", " ")[:400]
            taxid = 0
            host = ""
            for ft, loc, qs in features:
                if ft == "source":
                    if "host" in qs:
                        host = qs["host"][0].replace("\t", " ")[:120]
                    elif "lab_host" in qs:
                        host = qs["lab_host"][0].replace("\t", " ")[:120]
                    for dx in qs.get("db_xref", []):
                        if dx.startswith("taxon:"):
                            try:
                                taxid = int(dx.split(":")[1])
                            except ValueError:
                                pass
                    break
            tokens = [t.strip("[]'\"") for t in organism.split() if t]
            genus = tokens[0] if tokens else "Virus"
            if len(tokens) > 1 and genus.lower() in ("uncultured", "unclassified", "candidatus"):
                genus = f"{tokens[0]} {tokens[1]}"

            contigs_fh.write(f">{version}\n")
            for i in range(0, nlen, 80):
                contigs_fh.write(seq[i:i+80] + "\n")

            cds_rows = []
            for ft, loc, qs in features:
                if ft != "CDS" or "pseudo" in qs or "pseudogene" in qs:
                    continue
                aa_list = qs.get("translation")
                if not aa_list:
                    continue
                aa = re.sub(r"\s+", "", aa_list[0]).strip("*")
                if len(aa) < 15:
                    continue
                pid = (qs.get("protein_id") or [""])[0].replace("\t", " ")
                lt = (qs.get("locus_tag") or [""])[0].replace("\t", " ")
                prod = (qs.get("product") or ["hypothetical protein"])[0].replace("\t", " ")[:250]
                s_pos, e_pos, strand, exons, nt = extract_cds_from_location(seq, loc)
                if nt and abs(len(nt) - 3 * len(aa)) > 9:
                    nt = ""
                cds_rows.append((s_pos, e_pos, strand, exons, pid, lt, prod, aa, nt))

            cds_rows.sort(key=lambda x: (x[0], x[1]))
            acc = f"VIR_{version}"
            genomes_tsv.writerow([
                acc, "Viruses", organism.replace("\t", " ")[:200], genus.replace("\t", " ")[:100], taxid,
                "", "", "Complete Genome", rel_date, nlen, 1, len(cds_rows), host, tax_str
            ])
            contigs_tsv.writerow([version, acc, definition.replace("\t", " ")[:300], nlen, round(gc, 4), is_circular])

            for idx, (s_pos, e_pos, strand, exons, pid, lt, prod, aa, nt) in enumerate(cds_rows):
                mgp_id += 1
                n_prots += 1
                mpid = f"MGP{mgp_id:08d}"
                proteins_fh.write(f">{mpid}\n{aa}\n")
                has_cds = False
                if nt and len(nt) >= 45:
                    has_cds = True
                    cds_fh.write(f">{mpid}\n{nt}\n")
                proteins_tsv.writerow([
                    mpid, pid or mpid, version, acc, idx, s_pos, e_pos, strand, exons,
                    len(aa), prod, lt, aa, has_cds
                ])

        version = ""
        definition = ""
        organism = ""
        taxonomy_lines = []
        is_circular = False
        rel_date = ""
        in_features = False
        in_origin = False
        in_organism = False
        features = []
        origin_chunks = []

    with gzip.open(gbff_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("//"):
                flush_record()
                continue
            if in_origin:
                origin_chunks.append("".join(ch for ch in line if ch.isalpha()))
                continue
            if line.startswith("ORIGIN"):
                flush_feature()
                in_features = False
                in_origin = True
                continue
            if line.startswith("LOCUS"):
                is_circular = " circular " in line.lower()
                m_d = re.search(r"(\d{2}-[A-Z]{3}-\d{4})", line)
                if m_d:
                    try:
                        dt = datetime.datetime.strptime(m_d.group(1), "%d-%b-%Y")
                        rel_date = dt.strftime("%Y/%m/%d")
                    except ValueError:
                        pass
                continue
            if line.startswith("DEFINITION"):
                definition = line[12:].strip()
                in_organism = False
                continue
            if line.startswith("VERSION"):
                version = line[12:].strip().split()[0]
                in_organism = False
                continue
            if line.startswith("  ORGANISM"):
                organism = line[12:].strip()
                in_organism = True
                continue
            if in_organism:
                if line.startswith("            "):
                    taxonomy_lines.append(line.strip())
                    continue
                else:
                    in_organism = False
            if line.startswith("FEATURES"):
                in_features = True
                continue
            if in_features:
                if len(line) > 5 and line[:5] == "     " and line[5] != " ":
                    flush_feature()
                    parts = line.strip().split(None, 1)
                    cur_feat_type = parts[0]
                    if len(parts) > 1:
                        cur_feat_loc.append(parts[1])
                elif cur_feat_type in ("source", "CDS") and line.startswith("                     "):
                    val = line[21:].rstrip("\n")
                    if val.startswith("/"):
                        if "=" in val:
                            k, v = val[1:].split("=", 1)
                            cur_qual_key = k
                            cur_quals[k].append(v.strip('"'))
                        else:
                            cur_qual_key = val[1:]
                            cur_quals[cur_qual_key].append("1")
                    else:
                        if cur_qual_key is None:
                            cur_feat_loc.append(val.strip())
                        else:
                            sep = "" if cur_qual_key == "translation" else " "
                            cur_quals[cur_qual_key][-1] += sep + val.rstrip('"')

    print(f"[VIRAL] Done: {n_records} viral contigs, {n_prots} proteins ({time.time()-t0:.1f}s)", flush=True)
    return mgp_id


def compute_dn_ds_chunk(args):
    import pyfaidx
    cluster_rows_chunk, cds_path = args
    cds_fa = pyfaidx.Fasta(cds_path, as_raw=True, rebuild=False)
    results = []
    for cid, members in cluster_rows_chunk:
        ratios = []
        idents = []
        for rep_id, mem_id, fident, qstart, tstart, qaln, taln in members:
            idents.append(fident)
            if rep_id == mem_id or fident > 0.995 or fident < 0.35:
                continue
            if len(ratios) >= 10:
                continue
            try:
                c1 = str(cds_fa[rep_id])
                c2 = str(cds_fa[mem_id])
            except KeyError:
                continue
            res = compute_pair_dn_ds(c1, c2, qstart, tstart, qaln, taln)
            if res is not None:
                ratios.append(res[2])
        mean_ident = sum(idents) / len(idents) if idents else 1.0
        if ratios:
            ratios.sort()
            med_dnds = ratios[len(ratios) // 2]
            results.append((cid, round(med_dnds, 4), len(ratios), round(mean_ident, 4)))
        else:
            results.append((cid, None, 0, round(mean_ident, 4)))
    return results


def main():
    ap = argparse.ArgumentParser(description="Build openmgdb local Core indexes and DuckDB from downloaded RefSeq genomes.")
    ap.add_argument("--allow-partial", action="store_true", help="Allow skipping missing genomes, viral bulk, Pfam-A, or k-mer indexes.")
    args = ap.parse_args()

    t_start = time.time()
    manifest = json.loads((DATA / "manifest.json").read_text())
    cohort = manifest["genomes"]

    print(f"[STEP 1] Parsing {len(cohort)} cellular genomes across {min(32, THREADS)} workers...", flush=True)
    t0 = time.time()
    bundles = []
    skipped = []
    with cf.ProcessPoolExecutor(max_workers=min(32, THREADS)) as ex:
        for res in ex.map(parse_one_genome, cohort):
            if "skipped" in res:
                skipped.append(res["skipped"])
            else:
                bundles.append(res["bundle"])
    print(f"[STEP 1] Parsed {len(bundles)} genomes (skipped {len(skipped)}) in {time.time()-t0:.1f}s", flush=True)
    if skipped and not args.allow_partial:
        raise RuntimeError(
            f"Missing mandatory genome files for {len(skipped)} assembly/assemblies (e.g. {skipped[:5]}). "
            "Re-run select_and_download.py or pass --allow-partial."
        )

    print("[STEP 2] Writing unified contigs, CDS, proteins, and TSV staging tables...", flush=True)
    t0 = time.time()
    staging = TMP_DIR / "staging"
    staging.mkdir(exist_ok=True)

    contigs_fna = TMP_DIR / "contigs.fna"
    cds_fna = TMP_DIR / "cds.fna"
    proteins_faa = DB_DIR / "proteins.faa"

    genomes_tsv_p = staging / "genomes.tsv"
    contigs_tsv_p = staging / "contigs.tsv"
    proteins_tsv_p = staging / "proteins.tsv"

    mgp_id = 0
    with (
        contigs_fna.open("w") as cfh,
        cds_fna.open("w") as cdsfh,
        proteins_faa.open("w") as pfh,
        genomes_tsv_p.open("w", newline="") as gf,
        contigs_tsv_p.open("w", newline="") as ctf,
        proteins_tsv_p.open("w", newline="") as ptf,
    ):
        gw = csv.writer(gf, delimiter="\t", lineterminator="\n")
        cw = csv.writer(ctf, delimiter="\t", lineterminator="\n")
        pw = csv.writer(ptf, delimiter="\t", lineterminator="\n")

        gw.writerow(["assembly_accession","domain","organism_name","genus","taxid","biosample","bioproject","assembly_level","seq_rel_date","genome_size","n_contigs","n_proteins","host","taxonomy"])
        cw.writerow(["contig_id","assembly_accession","description","length","gc_content","is_circular"])
        pw.writerow(["protein_id","refseq_acc","contig_id","assembly_accession","gene_index","start_pos","end_pos","strand","exon_count","length_aa","product","locus_tag","aa_seq","has_cds"])

        seen_contigs = set()
        for bp in sorted(bundles):
            with gzip.open(bp, "rt") as bf:
                b = json.load(bf)
            g = b["genome"]
            gw.writerow([
                g["assembly_accession"], g["domain"], g["organism_name"], g["genus"],
                g["taxid"], g["biosample"], g["bioproject"], g["assembly_level"],
                g["seq_rel_date"], g["genome_size"], g["n_contigs"], g["n_proteins"],
                g["host"], g["taxonomy"]
            ])
            for cid, acc, desc, nlen, gc, is_circ, seq in b["contigs"]:
                if cid in seen_contigs:
                    continue
                seen_contigs.add(cid)
                cw.writerow([cid, acc, desc, nlen, gc, is_circ])
                cfh.write(f">{cid}\n")
                for i in range(0, len(seq), 80):
                    cfh.write(seq[i:i+80] + "\n")
            for (racc, cid, acc, idx, spos, epos, strand, exons, laa, prod, lt, aa, cds_seq) in b["proteins"]:
                mgp_id += 1
                mpid = f"MGP{mgp_id:08d}"
                pfh.write(f">{mpid}\n{aa}\n")
                has_cds = False
                if cds_seq and len(cds_seq) >= 45:
                    has_cds = True
                    cdsfh.write(f">{mpid}\n{cds_seq}\n")
                pw.writerow([mpid, racc, cid, acc, idx, spos, epos, strand, exons, laa, prod, lt, aa, has_cds])

        viral_gbff = DATA / "genomes/viral/viral.1.genomic.gbff.gz"
        if viral_gbff.exists():
            mgp_id = parse_viral_gbff(viral_gbff, cfh, pfh, cdsfh, gw, cw, pw, mgp_id)
        elif not args.allow_partial:
            raise FileNotFoundError(f"Mandatory viral RefSeq archive missing: {viral_gbff}")

    print(f"[STEP 2] Total proteins written: {mgp_id:,} ({time.time()-t0:.1f}s)", flush=True)
    shutil.rmtree(TMP_DIR / "parsed", ignore_errors=True)

    print("[STEP 3] Compressing (bgzip) and indexing (samtools faidx) contigs & CDS...", flush=True)
    contigs_bgz = DB_DIR / "contigs.fna.bgz"
    cds_bgz = DB_DIR / "cds.fna.bgz"
    t0 = time.time()
    with contigs_bgz.open("wb") as out:
        subprocess.run(["bgzip", "-@", str(THREADS), "-c", str(contigs_fna)], stdout=out, check=True)
    contigs_fna.unlink()
    run_cmd(["samtools", "faidx", str(contigs_bgz)], "faidx contigs")

    run_cmd(["samtools", "faidx", str(cds_fna)], "faidx cds (uncompressed for dN/dS)")
    print(f"[STEP 3] Done ({time.time()-t0:.1f}s)", flush=True)

    print("[STEP 4] Building MMseqs2 protein DB & clustering...", flush=True)
    pdb = MMSEQS_DIR / "proteins_db"
    cdb = MMSEQS_DIR / "clusters_db"
    repdb = MMSEQS_DIR / "reps_db"
    alndb = MMSEQS_DIR / "cluster_aln_db"
    for p in MMSEQS_DIR.glob("*"):
        if p.is_file():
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

    print("[STEP 5] Annotating cluster representatives against Pfam-A.seed...", flush=True)
    run_cmd(["mmseqs", "createsubdb", str(cdb), str(pdb), str(repdb), "-v", "2"], "mmseqs createsubdb reps")
    pfam_res = MMSEQS_DIR / "pfam_res"
    pfam_tsv = staging / "pfam_raw.tsv"
    pfam_tmp = TMP_DIR / "mm_pfam"
    pfam_tmp.mkdir(exist_ok=True)
    pfam_db = DATA / "pfam/pfam_a_seed"
    if not pfam_db.exists() and not args.allow_partial:
        raise FileNotFoundError(f"Mandatory Pfam-A MMseqs2 profile DB missing: {pfam_db}")
    if pfam_db.exists():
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

    print("[STEP 6] Aligning cluster members & computing Nei-Gojobori dN/dS...", flush=True)
    run_cmd([
        "mmseqs", "align", str(pdb), str(pdb), str(cdb), str(alndb),
        "-a", "--threads", str(THREADS), "-v", "2"
    ], "mmseqs align clusters")
    aln_tsv = staging / "cluster_aln.tsv"
    run_cmd([
        "mmseqs", "convertalis", str(pdb), str(pdb), str(alndb), str(aln_tsv),
        "--format-output", "query,target,fident,qstart,tstart,qaln,taln",
        "--threads", str(THREADS), "-v", "2"
    ], "mmseqs convertalis clusters")

    print("[STEP 6b] Computing Nei-Gojobori dN/dS across clusters...", flush=True)
    t0 = time.time()
    by_rep = collections.defaultdict(list)
    with aln_tsv.open() as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 7:
                continue
            rep, mem = parts[0], parts[1]
            if len(by_rep[rep]) < 14:
                by_rep[rep].append((rep, mem, float(parts[2]), int(parts[3]), int(parts[4]), parts[5], parts[6]))

    multi_reps = [(rep, mems) for rep, mems in by_rep.items() if len(mems) >= 2]
    print(f"[STEP 6b] Multi-member clusters for dN/dS: {len(multi_reps):,}", flush=True)

    chunk_size = max(200, len(multi_reps) // (THREADS * 2) + 1)
    chunks = [(multi_reps[i:i+chunk_size], str(cds_fna)) for i in range(0, len(multi_reps), chunk_size)]
    dnds_tsv = staging / "cluster_dnds.tsv"
    n_dnds_valid = 0
    with dnds_tsv.open("w", newline="") as df:
        dw = csv.writer(df, delimiter="\t", lineterminator="\n")
        dw.writerow(["rep_protein_id", "dn_ds", "dn_ds_pairs", "mean_seq_id"])
        with cf.ProcessPoolExecutor(max_workers=min(48, THREADS)) as ex:
            for batch in ex.map(compute_dn_ds_chunk, chunks):
                for rep, dnds, npairs, mid in batch:
                    if dnds is not None:
                        n_dnds_valid += 1
                    dw.writerow([rep, "" if dnds is None else dnds, npairs, mid])
    print(f"[STEP 6b] Computed dN/dS for {n_dnds_valid:,} clusters ({time.time()-t0:.1f}s)", flush=True)

    with cds_bgz.open("wb") as out:
        subprocess.run(["bgzip", "-@", str(THREADS), "-c", str(cds_fna)], stdout=out, check=True)
    cds_fna.unlink(missing_ok=True)
    Path(str(cds_fna) + ".fai").unlink(missing_ok=True)
    run_cmd(["samtools", "faidx", str(cds_bgz)], "faidx cds.bgz")
    aln_tsv.unlink(missing_ok=True)
    for p in MMSEQS_DIR.glob("cluster_aln_db*"):
        p.unlink(missing_ok=True)
    for p in MMSEQS_DIR.glob("pfam_res*"):
        p.unlink(missing_ok=True)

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

    print("[STEP 7] Loading unified DuckDB analytical store...", flush=True)
    t0 = time.time()
    duck_path = DB_DIR / "open_mgdb.duckdb"
    if duck_path.exists():
        duck_path.unlink()
    con = duckdb.connect(str(duck_path))
    con.execute(f"PRAGMA threads={THREADS};")
    con.execute("PRAGMA memory_limit='64GB';")

    con.execute(f"""
        CREATE TABLE genomes AS
        SELECT * FROM read_csv('{genomes_tsv_p}', delim='\t', header=true, quote='', escape='', types={{
            'assembly_accession': 'VARCHAR', 'domain': 'VARCHAR', 'organism_name': 'VARCHAR',
            'genus': 'VARCHAR', 'taxid': 'INTEGER', 'biosample': 'VARCHAR', 'bioproject': 'VARCHAR',
            'assembly_level': 'VARCHAR', 'seq_rel_date': 'VARCHAR', 'genome_size': 'BIGINT',
            'n_contigs': 'INTEGER', 'n_proteins': 'INTEGER', 'host': 'VARCHAR', 'taxonomy': 'VARCHAR'
        }});

        CREATE TABLE contigs AS
        SELECT * FROM read_csv('{contigs_tsv_p}', delim='\t', header=true, quote='', escape='', types={{
            'contig_id': 'VARCHAR', 'assembly_accession': 'VARCHAR', 'description': 'VARCHAR',
            'length': 'INTEGER', 'gc_content': 'DOUBLE', 'is_circular': 'BOOLEAN'
        }});

        CREATE TEMP TABLE proteins_raw AS
        SELECT * FROM read_csv('{proteins_tsv_p}', delim='\t', header=true, quote='', escape='', types={{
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
    """)

    if pfam_tsv.exists() and pfam_tsv.stat().st_size > 0:
        con.execute(f"""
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
        """)
    else:
        con.execute("""
            CREATE TABLE pfam_hits (
                cluster_id VARCHAR, rep_protein_id VARCHAR, pfam_acc VARCHAR,
                pfam_name VARCHAR, pfam_desc VARCHAR, clan VARCHAR,
                qstart INTEGER, qend INTEGER, evalue DOUBLE, bits DOUBLE
            );
        """)

    con.execute(f"""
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
        SELECT * FROM read_csv('{dnds_tsv}', delim='\t', header=true, types={{
            'rep_protein_id': 'VARCHAR', 'dn_ds': 'DOUBLE', 'dn_ds_pairs': 'INTEGER', 'mean_seq_id': 'DOUBLE'
        }});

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
        LEFT JOIN cluster_dnds d ON r.rep_protein_id = d.rep_protein_id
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
    db_version = "open-mgdb-v0.1-" + hashlib.sha256(json.dumps(stats, sort_keys=True).encode()).hexdigest()[:12]
    con.execute("CREATE TABLE metadata (key VARCHAR PRIMARY KEY, value VARCHAR);")
    con.execute("INSERT INTO metadata VALUES ('db_version', ?), ('built_utc', ?), ('stats_json', ?)", [
        db_version,
        datetime.datetime.now(datetime.timezone.utc).isoformat(),
        json.dumps(stats),
    ])
    con.close()
    print(f"[STEP 7] DuckDB built in {time.time()-t0:.1f}s! Version: {db_version}", flush=True)
    print(json.dumps(stats, indent=2), flush=True)

    shutil.rmtree(staging, ignore_errors=True)

    free_gb = shutil.disk_usage(str(DB_DIR)).free / (1024**3)
    print(f"[DISK] Free space on /: {free_gb:.1f} GiB", flush=True)
    if free_gb > 45.0:
        print("[STEP 8] Building MMseqs2 prefilter index (fast searches)...", flush=True)
        idx_tmp = TMP_DIR / "mm_idx"
        idx_tmp.mkdir(exist_ok=True)
        run_cmd(["mmseqs", "createindex", str(pdb), str(idx_tmp), "--threads", str(THREADS), "-v", "2"], "mmseqs createindex proteins_db")
        if (MMSEQS_DIR / "reps_db").exists():
            reps_tmp = TMP_DIR / "mm_reps_idx"
            reps_tmp.mkdir(exist_ok=True)
            run_cmd(["mmseqs", "createindex", str(MMSEQS_DIR / "reps_db"), str(reps_tmp), "--threads", str(THREADS), "-s", "5.7", "-v", "2"], "mmseqs createindex reps_db")
            shutil.rmtree(reps_tmp, ignore_errors=True)
        shutil.rmtree(idx_tmp, ignore_errors=True)
    else:
        if not args.allow_partial:
            raise RuntimeError(
                f"Insufficient free disk space ({free_gb:.1f} GiB <= 45.0 GiB) to build required MMseqs2 k-mer prefilter indexes."
            )
        print("[STEP 8] Skipping full MMseqs2 k-mer index to preserve disk headroom (--allow-partial).", flush=True)

    print(f"[DONE] Entire openmgdb build finished in {(time.time()-t_start)/60:.1f} min!", flush=True)

if __name__ == "__main__":
    main()
