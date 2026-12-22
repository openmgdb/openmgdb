#!/usr/bin/env python3
"""Select a phylogenetically diverse, temporal-holdout-aware genome cohort and download it."""
import argparse
import csv
import json
import os
import random
import subprocess
import sys
import urllib.request
from collections import defaultdict
from pathlib import Path

ROOT = Path(
    os.environ.get("OPENMGDB_ROOT")
    or os.environ.get("OPEN_MGDB_ROOT")
    or Path(__file__).resolve().parent.parent
).resolve()
RAW = ROOT / "data/raw"
GENOMES_DIR = ROOT / "data/genomes"
RAW.mkdir(parents=True, exist_ok=True)
GENOMES_DIR.mkdir(parents=True, exist_ok=True)
(ROOT / "tmp").mkdir(parents=True, exist_ok=True)

SUMMARY_URLS = {
    "archaea": "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/archaea/assembly_summary.txt",
    "bacteria": "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt",
    "protozoa": "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/protozoa/assembly_summary.txt",
}

SEED = 20261221
rng = random.Random(SEED)

PRIORITY_BACT_GENERA = [
    "Solirubrobacter", "Conexibacter", "Patulibacter", "Wolbachia",
    "Myxococcus", "Sorangium", "Corallococcus", "Bacteroides", "Prevotella",
    "Flavobacterium", "Porphyromonas", "Synechocystis", "Nostoc", "Prochlorococcus",
    "Deinococcus", "Thermus", "Thermotoga", "Aquifex", "Planctopirus", "Gemmata",
    "Akkermansia", "Verrucomicrobium", "Streptomyces", "Mycobacterium", "Nocardia",
    "Pseudomonas", "Escherichia", "Vibrio", "Shewanella", "Geobacter", "Desulfovibrio",
    "Bacillus", "Clostridium", "Lactobacillus", "Staphylococcus", "Streptococcus",
    "Treponema", "Borrelia", "Leptospira", "Rickettsia", "Chlamydia", "Campylobacter",
    "Helicobacter", "Chloroflexus", "Roseiflexus", "Gemmatimonas", "Acidobacterium",
    "Nitrospira", "Caulobacter", "Agrobacterium", "Rhizobium", "Burkholderia",
    "Ralstonia", "Neisseria", "Legionella", "Francisella", "Aeromonas", "Xanthomonas",
    "Synechococcus", "Anabaena", "Arthrospira", "Fusobacterium", "Spirochaeta",
]

PRIORITY_ARCH_GENERA = [
    "Promethearchaeum", "Lokiarchaeum", "Thorarchaeota", "Nanoarchaeum",
    "Methanocaldococcus", "Methanosarcina", "Methanothermobacter", "Methanobrevibacter",
    "Halobacterium", "Haloferax", "Haloarcula", "Natronomonas",
    "Sulfolobus", "Saccharolobus", "Pyrococcus", "Thermococcus", "Pyrolobus",
    "Aeropyrum", "Ignicoccus", "Archaeoglobus", "Thermoplasma", "Ferroplasma",
    "Nitrosopumilus", "Nitrososphaera", "Korarchaeum", "Acidilobus", "Desulfurococcus",
]

def load_summary(name: str):
    path = RAW / f"{name}_summary.txt"
    if not path.exists():
        url = SUMMARY_URLS[name]
        print(f"Downloading {url} -> {path} ...", flush=True)
        tmp = path.with_suffix(".txt.part")
        urllib.request.urlretrieve(url, tmp)
        tmp.replace(path)
    header = None
    rows = []
    with path.open() as f:
        for line in f:
            if line.startswith("#assembly_accession"):
                header = line[1:].strip().split("\t")
            elif not line.startswith("#") and header:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < len(header):
                    continue
                r = dict(zip(header, parts))
                if not r.get("ftp_path") or r["ftp_path"] == "na":
                    continue
                if r.get("version_status") != "latest":
                    continue
                org = r.get("organism_name", "").strip()
                # Extract clean genus token
                tokens = [t.strip("[]'\"") for t in org.split() if t]
                genus = tokens[0] if tokens else "Unknown"
                if genus.lower() in ("candidatus", "uncultured", "unclassified") and len(tokens) > 1:
                    genus = f"{tokens[0]} {tokens[1]}"
                r["_genus"] = genus
                try:
                    r["_size"] = int(r.get("genome_size") or 0)
                except ValueError:
                    r["_size"] = 0
                rows.append(r)
    return rows

def pick_best(candidates):
    # Prefer Complete Genome, reference genome, newer release date, reasonable size
    level_rank = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
    ref_rank = {"reference genome": 0, "representative genome": 1, "na": 2}
    return sorted(
        candidates,
        key=lambda r: (
            level_rank.get(r.get("assembly_level", ""), 9),
            ref_rank.get(r.get("refseq_category", ""), 9),
            -(1 if r.get("seq_rel_date", "") >= "2025/01/01" else 0),
            r.get("assembly_accession", ""),
        ),
    )[0]

def select_diverse(rows, domain, target_n, priority_genera, min_recent=0, max_size=20_000_000, min_size=100_000):
    # Filter to reference/complete genomes within size bounds
    pool = [
        r for r in rows
        if min_size <= r["_size"] <= max_size
        and (r.get("refseq_category") == "reference genome" or r.get("assembly_level") == "Complete Genome")
    ]
    by_genus = defaultdict(list)
    for r in pool:
        by_genus[r["_genus"]].append(r)

    chosen = []
    used_genera = set()

    # 1. Priority genera
    for g in priority_genera:
        for k, vals in by_genus.items():
            if k.lower() == g.lower() or k.lower().endswith(" " + g.lower()):
                if k not in used_genera:
                    chosen.append(pick_best(vals))
                    used_genera.add(k)
                    break

    # 2. Recent (>=2025) complete reference genomes (distinct genera) for temporal holdout
    recent_genera = [
        (g, [r for r in vals if r.get("seq_rel_date", "") >= "2025/01/01" and r.get("assembly_level") == "Complete Genome"])
        for g, vals in by_genus.items()
        if g not in used_genera
    ]
    recent_genera = [(g, vals) for g, vals in recent_genera if vals]
    rng.shuffle(recent_genera)
    for g, vals in recent_genera[:min_recent]:
        chosen.append(pick_best(vals))
        used_genera.add(g)

    # 3. Fill remaining uniformly across distinct genera (preferring Complete Genome)
    rem_complete = [
        (g, [r for r in vals if r.get("assembly_level") == "Complete Genome"])
        for g, vals in by_genus.items()
        if g not in used_genera
    ]
    rem_complete = [(g, vals) for g, vals in rem_complete if vals]
    rng.shuffle(rem_complete)
    for g, vals in rem_complete:
        if len(chosen) >= target_n:
            break
        chosen.append(pick_best(vals))
        used_genera.add(g)

    # Fallback to non-complete reference genera if needed
    if len(chosen) < target_n:
        rem_other = [(g, vals) for g, vals in by_genus.items() if g not in used_genera]
        rng.shuffle(rem_other)
        for g, vals in rem_other:
            if len(chosen) >= target_n:
                break
            chosen.append(pick_best(vals))
            used_genera.add(g)

    out = []
    for r in chosen[:target_n]:
        ftp = r["ftp_path"].replace("ftp://", "https://")
        base = ftp.rstrip("/").split("/")[-1]
        out.append({
            "assembly_accession": r["assembly_accession"],
            "domain": domain,
            "organism_name": r["organism_name"],
            "genus": r["_genus"],
            "taxid": int(r["taxid"]) if r.get("taxid", "").isdigit() else 0,
            "biosample": r.get("biosample", ""),
            "bioproject": r.get("bioproject", ""),
            "assembly_level": r.get("assembly_level", ""),
            "seq_rel_date": r.get("seq_rel_date", ""),
            "genome_size": r["_size"],
            "ftp_base": ftp.rstrip("/"),
            "file_prefix": base,
        })
    return out

def main():
    ap = argparse.ArgumentParser(description="Select and download RefSeq genome cohort for openmgdb.")
    ap.add_argument("--allow-partial", action="store_true", help="Allow continuing even if mandatory genome/viral files are missing.")
    args = ap.parse_args()

    arch = select_diverse(load_summary("archaea"), "Archaea", target_n=120, priority_genera=PRIORITY_ARCH_GENERA, min_recent=10, max_size=12_000_000)
    bact = select_diverse(load_summary("bacteria"), "Bacteria", target_n=350, priority_genera=PRIORITY_BACT_GENERA, min_recent=100, max_size=14_000_000)

    # Protozoa: pick 15 diverse compact eukaryotes (<=45 Mbp)
    proto_rows = load_summary("protozoa")
    proto = select_diverse(proto_rows, "Eukaryota", target_n=15, priority_genera=[
        "Giardia", "Trypanosoma", "Leishmania", "Naegleria", "Dictyostelium",
        "Plasmodium", "Toxoplasma", "Cryptosporidium", "Entamoeba", "Babesia",
        "Theileria", "Cyanidioschyzon", "Ostreococcus", "Phaeodactylum", "Thalassiosira",
    ], min_recent=0, max_size=45_000_000, min_size=1_000_000)

    cohort = arch + bact + proto
    total_bp = sum(x["genome_size"] for x in cohort)
    recent_ct = sum(1 for x in cohort if x["seq_rel_date"] >= "2025/01/01")
    print(f"Selected cohort: Archaea={len(arch)}, Bacteria={len(bact)}, Eukaryota={len(proto)}, total={len(cohort)}, total_bp={total_bp/1e9:.2f} Gbp, >=2025={recent_ct}")

    manifest = {
        "seed": SEED,
        "viral_bulk": {
            "gbff_url": "https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.1.genomic.gbff.gz",
            "fna_url": "https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.1.1.genomic.fna.gz",
            "faa_url": "https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.1.protein.faa.gz",
        },
        "genomes": cohort,
    }
    (ROOT / "data/manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")

    # Build aria2 input list (skip already downloaded files)
    aria_lines = []
    viral_dir = GENOMES_DIR / "viral"
    viral_dir.mkdir(exist_ok=True)
    for k, url in manifest["viral_bulk"].items():
        fname = url.split("/")[-1]
        if not (viral_dir / fname).exists():
            aria_lines.append(f"{url}\n  dir={viral_dir}\n  out={fname}\n")

    # For each genome download: _genomic.fna.gz, _genomic.gff.gz, _protein.faa.gz, _cds_from_genomic.fna.gz
    suffixes = ["_genomic.fna.gz", "_genomic.gff.gz", "_protein.faa.gz", "_cds_from_genomic.fna.gz"]
    for g in cohort:
        gdir = GENOMES_DIR / g["domain"].lower() / g["assembly_accession"]
        gdir.mkdir(parents=True, exist_ok=True)
        for suf in suffixes:
            fname = g["file_prefix"] + suf
            dest = gdir / fname
            if not dest.exists() or dest.stat().st_size == 0:
                url = f"{g['ftp_base']}/{fname}"
                aria_lines.append(f"{url}\n  dir={gdir}\n  out={fname}\n")

    aria_file = ROOT / "tmp/aria_downloads.txt"
    aria_file.write_text("".join(aria_lines))
    print(f"Queued {len(aria_lines)} files for aria2c download...")

    if aria_lines:
        cmd = [
            "aria2c",
            "--input-file", str(aria_file),
            "--max-concurrent-downloads=6",
            "--max-connection-per-server=4",
            "--split=1",
            "--retry-wait=3",
            "--max-tries=5",
            "--continue=true",
            "--auto-file-renaming=false",
            "--allow-overwrite=true",
            "--console-log-level=warn",
            "--summary-interval=15",
            "--check-certificate=true",
        ]
        # Note: a few assemblies might not have _cds_from_genomic.fna.gz; we tolerate missing optional files and verify below
        res = subprocess.run(cmd)
        print("aria2c exit code:", res.returncode)

    # Verify downloaded counts (mandatory: viral gbff + fna/gff/faa for every genome; cds is optional on some assemblies)
    have_fna = have_gff = have_faa = have_cds = 0
    missing_mandatory = []
    for k, url in manifest["viral_bulk"].items():
        fname = url.split("/")[-1]
        vp = viral_dir / fname
        if not vp.exists() or vp.stat().st_size == 0:
            missing_mandatory.append(f"viral/{fname}")
    for g in cohort:
        gdir = GENOMES_DIR / g["domain"].lower() / g["assembly_accession"]
        p = g["file_prefix"]
        fna_ok = (gdir / (p + "_genomic.fna.gz")).exists() and (gdir / (p + "_genomic.fna.gz")).stat().st_size > 0
        gff_ok = (gdir / (p + "_genomic.gff.gz")).exists() and (gdir / (p + "_genomic.gff.gz")).stat().st_size > 0
        faa_ok = (gdir / (p + "_protein.faa.gz")).exists() and (gdir / (p + "_protein.faa.gz")).stat().st_size > 0
        cds_ok = (gdir / (p + "_cds_from_genomic.fna.gz")).exists() and (gdir / (p + "_cds_from_genomic.fna.gz")).stat().st_size > 0
        if fna_ok: have_fna += 1
        if gff_ok: have_gff += 1
        if faa_ok: have_faa += 1
        if cds_ok: have_cds += 1
        if not (fna_ok and gff_ok and faa_ok):
            missing_mandatory.append(g["assembly_accession"])
    print(f"Downloaded genomes verified: fna={have_fna}/{len(cohort)}, gff={have_gff}/{len(cohort)}, faa={have_faa}/{len(cohort)}, cds={have_cds}/{len(cohort)}")
    print("Viral files:", [p.name for p in sorted(viral_dir.iterdir())])
    if missing_mandatory and not args.allow_partial:
        print(
            f"ERROR: {len(missing_mandatory)} mandatory download(s) missing or empty (e.g. {missing_mandatory[:5]}). "
            "Re-run to resume or pass --allow-partial.",
            file=sys.stderr,
        )
        sys.exit(1)

if __name__ == "__main__":
    main()
