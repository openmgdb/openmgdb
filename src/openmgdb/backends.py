from __future__ import annotations

import gzip
import hashlib
import hmac
import json
import os
import re
import shutil
import subprocess
import tempfile
import threading
import time
from pathlib import Path
from typing import Any, Optional

import duckdb

from .config import Settings

# Strict input allowlists (defense against injection / path traversal)
RE_SAFE_ID = re.compile(r"^[A-Za-z0-9._-]{1,80}$")
RE_AA_CLEAN = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYXBZJUO*]+$")
RE_PDB_ID = re.compile(r"^[0-9][A-Za-z0-9]{3}(_[A-Za-z0-9]{1,4})?$")
RE_UNIPROT_ID = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$")
RE_CTRL = re.compile(r"[\x00-\x1f\x7f]+")
FOLDSEEK_MAX_SEQS = 200
MMSEQS_REPS_MAX_SEQS = 300


def sanitize_text(val: Any, max_len: int = 240) -> str:
    """Sanitize untrusted biological metadata text against control chars / prompt-injection wrappers."""
    if val is None:
        return ""
    s = RE_CTRL.sub(" ", str(val)).strip()
    # Neutralize angle-bracket/role delimiters that could confuse downstream LLM parsers
    s = s.replace("<", "(").replace(">", ")")
    if len(s) > max_len:
        s = s[:max_len] + "..."
    return s


def validate_safe_id(val: str, field: str = "id") -> str:
    s = (val or "").strip()
    if not RE_SAFE_ID.match(s) or ".." in s:
        raise ValueError(f"Invalid {field}: must match [A-Za-z0-9._-]{{1,80}}")
    return s


def _is_named_genus(genus: Optional[str]) -> bool:
    """Match the canonical named-genus predicate used by open-mgdb-hunt-v2."""
    g = (genus or "").strip()
    if not g:
        return False
    gl = g.lower()
    if gl in ("unknown", "unclassified"):
        return False
    if gl.startswith("type-"):
        return False
    if gl.endswith(("aceae", "ales")):
        return False
    return True


def looks_like_protein_id(val: str) -> bool:
    """Distinguish protein/accession IDs from raw amino-acid sequences (including 15-80 AA peptides)."""
    s = (val or "").strip()
    if not s or len(s) > 80 or not RE_SAFE_ID.match(s):
        return False
    # All openmgdb/RefSeq/EukProt protein IDs contain digits or delimiters (._-);
    # raw amino-acid sequences are purely alphabetic letters.
    if any(ch.isdigit() or ch in "._-" for ch in s):
        return True
    return len(s) < 15


def validate_aa_sequence(seq: str) -> str:
    # Accept raw AA or single-record FASTA (ignore header line if present)
    lines = [l.strip() for l in (seq or "").strip().splitlines() if l.strip()]
    if lines and lines[0].startswith(">"):
        lines = lines[1:]
    cleaned = "".join(lines).upper().replace(" ", "").replace("\t", "").rstrip("*")
    if len(cleaned) < 15 or len(cleaned) > 20000:
        raise ValueError("Protein sequence must be between 15 and 20,000 amino acids.")
    if not RE_AA_CLEAN.match(cleaned):
        raise ValueError("Protein sequence contains non-amino-acid characters.")
    return cleaned


def sanitize_pdb_text(pdb_text: str) -> str:
    """Keep strictly structural coordinate lines (strip REMARK/HEADER/TITLE untrusted text)."""
    allowed_prefixes = ("ATOM  ", "HETATM", "TER", "ENDMDL", "MODEL ", "END")
    kept = []
    for line in (pdb_text or "").splitlines():
        if line.startswith(allowed_prefixes):
            kept.append(line[:80])
        if len(kept) > 250000:
            raise ValueError("PDB input exceeds 250,000 coordinate lines.")
    if not any(l.startswith("ATOM  ") for l in kept):
        raise ValueError("PDB input must contain ATOM coordinate records.")
    return "\n".join(kept) + "\n"


class OpenMGDBBackend:
    """Read-only analytical & search engine over DuckDB, bgzipped FASTAs, MMseqs2, and Foldseek."""

    def __init__(self, settings: Settings, heavy_sem: Optional[threading.Semaphore] = None):
        self.s = settings
        self._env = os.environ.copy()
        extra_path = f"{self.s.root / 'bin'}:{self.s.root / '.nix-tools/bin'}"
        self._env["PATH"] = f"{extra_path}:{self._env.get('PATH', '')}"
        self._tls = threading.local()
        self._db_ver_lock = threading.Lock()
        self._db_version = self._load_db_version()
        self._cath_lock = threading.Lock()
        self._cath_map: Optional[dict[str, str]] = None
        self.heavy_sem = heavy_sem or threading.Semaphore(self.s.max_concurrent_heavy)

    @property
    def db_version(self) -> str:
        if self._db_version == "open-mgdb-unbuilt" and self.s.duckdb_path.exists():
            with self._db_ver_lock:
                if self._db_version == "open-mgdb-unbuilt" and self.s.duckdb_path.exists():
                    self._db_version = self._load_db_version()
        return self._db_version

    def _con(self) -> duckdb.DuckDBPyConnection:
        con = getattr(self._tls, "duck", None)
        if con is None:
            if not self.s.duckdb_path.exists():
                raise RuntimeError(
                    f"Local Core snapshot not found at {self.s.duckdb_path}. "
                    "Pull the ~5.1 GiB lite snapshot (`scripts/pull_from_r2.py --profile lite`) "
                    "or full 70 GiB snapshot (`scripts/pull_from_r2.py --profile full`), or set OPENMGDB_ROOT."
                )
            con = duckdb.connect(str(self.s.duckdb_path), read_only=True)
            con.execute("PRAGMA threads=4;")
            self._tls.duck = con
        return con

    def _load_db_version(self) -> str:
        if not self.s.duckdb_path.exists():
            return "open-mgdb-unbuilt"
        row = self._con().execute("SELECT value FROM metadata WHERE key = 'db_version'").fetchone()
        return row[0] if row else "open-mgdb-v0.1"


    def _get_cath_map(self) -> dict[str, str]:
        if self._cath_map is not None:
            return self._cath_map
        with self._cath_lock:
            if self._cath_map is not None:
                return self._cath_map
            cmap: dict[str, str] = {}
            p = self.s.cath50_superfamilies_path
            if p.exists():
                with gzip.open(p, "rt", encoding="utf-8") as f:
                    for line in f:
                        parts = line.rstrip("\n").split("\t")
                        if len(parts) == 2:
                            cmap[parts[0]] = parts[1]
            self._cath_map = cmap
            return cmap

    def _fetch_contig_span(
        self,
        contig_id: str,
        start: int,
        end: int,
        contig_len: int,
        is_circular: bool = False,
    ) -> str:
        """Fetch 1-based inclusive genomic span, supporting origin wrap-around on circular contigs."""
        s = max(1, int(start))
        e = int(end)
        c_len = int(contig_len)
        if is_circular and e > c_len:
            wrap_end = min(c_len, e - c_len)
            p1 = self._fetch_faidx_seq(self.s.contigs_bgz, f"{contig_id}:{s}-{c_len}")
            p2 = self._fetch_faidx_seq(self.s.contigs_bgz, f"{contig_id}:1-{wrap_end}") if wrap_end >= 1 else ""
            return p1 + p2
        e = min(c_len, e)
        if e < s:
            return ""
        return self._fetch_faidx_seq(self.s.contigs_bgz, f"{contig_id}:{s}-{e}")

    def _anon_id(self, prefix: str, raw: str) -> str:
        digest = hmac.new(
            self.s.blind_salt.encode("utf-8"),
            f"{prefix}:{raw}".encode("utf-8"),
            hashlib.sha256,
        ).hexdigest()[:12]
        return f"{prefix}_{digest}"

    def _run_subproc(self, cmd: list[str], timeout_s: int = 120) -> subprocess.CompletedProcess:
        # Strictly shell=False everywhere; explicit timeout
        return subprocess.run(
            cmd,
            shell=False,
            env=self._env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=timeout_s,
            check=True,
        )

    def get_db_info(self) -> dict[str, Any]:
        struct_dbs = {
            "pdb": self.s.foldseek_pdb_db.exists(),
            "afdb_sp": self.s.foldseek_afdb_sp_db.exists(),
            "bfvd": self.s.foldseek_bfvd_db.exists(),
            "cath50": self.s.foldseek_cath50_db.exists(),
            "prostt5": self.s.foldseek_prostt5_dir.exists() or (self.s.data_dir / "structures/prostt5_weights").exists(),
        }
        mmseqs_ready = self.s.mmseqs_proteins_db.exists()
        mmseqs_reps_ready = self.s.mmseqs_reps_db.exists()
        contigs_ready = self.s.contigs_bgz.exists()
        cath_sf_ready = self.s.cath50_superfamilies_path.exists()
        if not self.s.duckdb_path.exists():
            return {
                "local_core_ready": False,
                "lite_core_ready": False,
                "db_version": self.db_version,
                "built_utc": "",
                "stats": {},
                "structure_dbs": struct_dbs,
                "mmseqs_ready": mmseqs_ready,
                "mmseqs_reps_ready": mmseqs_reps_ready,
                "cath_superfamilies_ready": cath_sf_ready,
            }
        con = self._con()
        meta = dict(con.execute("SELECT key, value FROM metadata").fetchall())
        stats = json.loads(meta.get("stats_json", "{}"))
        cur_ver = meta.get("db_version", self.db_version)
        lite_core_ready = bool(contigs_ready)
        local_core_ready = bool(contigs_ready and mmseqs_ready and mmseqs_reps_ready)
        return {
            "local_core_ready": local_core_ready,
            "lite_core_ready": lite_core_ready,
            "db_version": cur_ver,
            "built_utc": meta.get("built_utc", ""),
            "stats": stats,
            "structure_dbs": struct_dbs,
            "mmseqs_ready": mmseqs_ready,
            "mmseqs_reps_ready": mmseqs_reps_ready,
            "cath_superfamilies_ready": cath_sf_ready,
        }

    def _resolve_protein_row(self, identifier: str, blind_mode: bool = False) -> Optional[dict[str, Any]]:
        ident = validate_safe_id(identifier, "protein_id")
        if blind_mode and not ident.startswith("MGP"):
            return None
        con = self._con()
        where_clause = "WHERE p.protein_id = ?" if blind_mode else "WHERE p.protein_id = ? OR p.refseq_acc = ?"
        params = [ident] if blind_mode else [ident, ident]
        row = con.execute(
            f"""
            SELECT p.protein_id, p.refseq_acc, p.contig_id, p.assembly_accession,
                   p.gene_index, p.start_pos, p.end_pos, p.strand, p.exon_count,
                   p.length_aa, p.product, p.locus_tag, p.cluster_id,
                   p.has_pfam, p.pfam_summary, p.aa_seq, p.has_cds,
                   g.domain, g.organism_name, g.genus, g.taxid, g.biosample,
                   g.bioproject, g.seq_rel_date, g.host, g.taxonomy,
                   c.size AS cluster_size, c.n_genomes AS cluster_n_genomes,
                   c.n_genera AS cluster_n_genera, c.domains AS cluster_domains,
                   c.is_cross_domain, c.dn_ds, c.dn_ds_pairs
            FROM proteins p
            JOIN genomes g ON p.assembly_accession = g.assembly_accession
            JOIN clusters c ON p.cluster_id = c.cluster_id
            {where_clause}
            LIMIT 1
            """,
            params,
        ).fetchone()
        if row is None:
            return None
        cols = [d[0] for d in con.description]
        return dict(zip(cols, row))

    def _fetch_faidx_seq(self, fasta_bgz: Path, region: str) -> str:
        # region is already strictly validated contig_id or contig_id:start-end
        res = self._run_subproc(["samtools", "faidx", str(fasta_bgz), region], timeout_s=30)
        lines = [l.strip() for l in res.stdout.splitlines() if l and not l.startswith(">")]
        return "".join(lines).upper()

    def get_protein_details(self, protein_id: str, include_cds: bool = False, blind_mode: bool = False) -> dict[str, Any]:
        rec = self._resolve_protein_row(protein_id, blind_mode=blind_mode)
        if rec is None:
            return {"found": False, "error": "Protein not found."}

        con = self._con()
        pfam_rows = con.execute(
            """
            SELECT pfam_acc, pfam_name, pfam_desc, clan, qstart, qend, evalue, bits
            FROM pfam_hits
            WHERE cluster_id = ?
            ORDER BY evalue ASC
            LIMIT 25
            """,
            [rec["cluster_id"]],
        ).fetchall()
        pfam_hits = [
            {
                "pfam_acc": r[0],
                "pfam_name": sanitize_text(r[1], 80),
                "pfam_desc": sanitize_text(r[2], 160),
                "clan": sanitize_text(r[3], 60),
                "qstart": int(r[4]),
                "qend": int(r[5]),
                "evalue": float(r[6]),
                "bits": float(r[7]),
            }
            for r in pfam_rows
        ]

        out: dict[str, Any] = {
            "found": True,
            "protein_id": rec["protein_id"],
            "cluster_id": rec["cluster_id"],
            "contig_id": self._anon_id("CONTIG", rec["contig_id"]) if blind_mode else rec["contig_id"],
            "assembly_accession": self._anon_id("GENOME", rec["assembly_accession"]) if blind_mode else rec["assembly_accession"],
            "gene_index": int(rec["gene_index"]),
            "start_pos": int(rec["start_pos"]),
            "end_pos": int(rec["end_pos"]),
            "strand": rec["strand"],
            "exon_count": int(rec["exon_count"]),
            "length_aa": int(rec["length_aa"]),
            "has_pfam": bool(rec["has_pfam"]),
            "pfam_summary": sanitize_text(rec["pfam_summary"], 240),
            "pfam_hits": pfam_hits,
            "cluster_summary": {
                "cluster_id": rec["cluster_id"],
                "size": int(rec["cluster_size"]),
                "n_genomes": int(rec["cluster_n_genomes"]),
                "n_genera": int(rec["cluster_n_genera"]),
                "domains": rec["cluster_domains"],
                "is_cross_domain": bool(rec["is_cross_domain"]),
                "dn_ds": rec["dn_ds"],
                "dn_ds_pairs": int(rec["dn_ds_pairs"]),
            },
            "domain": rec["domain"],
            "aa_seq": rec["aa_seq"],
            "has_cds": bool(rec["has_cds"]),
        }
        if not blind_mode:
            out.update({
                "refseq_acc": rec["refseq_acc"],
                "locus_tag": sanitize_text(rec["locus_tag"], 80),
                "product": sanitize_text(rec["product"], 240),
                "organism_name": sanitize_text(rec["organism_name"], 180),
                "genus": sanitize_text(rec["genus"], 100),
                "taxid": int(rec["taxid"]),
                "biosample": sanitize_text(rec["biosample"], 60),
                "bioproject": sanitize_text(rec["bioproject"], 60),
                "seq_rel_date": rec["seq_rel_date"],
                "host": sanitize_text(rec["host"], 120),
            })

        if include_cds and rec["has_cds"] and self.s.cds_bgz.exists():
            try:
                out["cds_nt_seq"] = self._fetch_faidx_seq(self.s.cds_bgz, rec["protein_id"])
            except Exception:
                out["cds_nt_seq"] = None

        return out

    def get_genomic_neighborhood(
        self,
        protein_id: str,
        window_genes: int = 10,
        include_dna: bool = False,
        dna_flank_bp: int = 0,
        blind_mode: bool = False,
    ) -> dict[str, Any]:
        window_genes = max(1, min(30, int(window_genes)))
        dna_flank_bp = max(0, min(10000, int(dna_flank_bp)))
        rec = self._resolve_protein_row(protein_id, blind_mode=blind_mode)
        if rec is None:
            return {"found": False, "error": "Protein not found."}

        con = self._con()
        contig_row = con.execute(
            "SELECT contig_id, description, length, gc_content, is_circular FROM contigs WHERE contig_id = ?",
            [rec["contig_id"]],
        ).fetchone()
        lo = max(0, int(rec["gene_index"]) - window_genes)
        hi = int(rec["gene_index"]) + window_genes

        rows = con.execute(
            """
            SELECT p.protein_id, p.refseq_acc, p.gene_index, p.start_pos, p.end_pos, p.strand,
                   p.exon_count, p.length_aa, p.product, p.locus_tag, p.cluster_id,
                   p.has_pfam, p.pfam_summary,
                   c.size AS cluster_size, c.n_genera AS cluster_n_genera,
                   c.domains AS cluster_domains, c.dn_ds
            FROM proteins p
            JOIN clusters c ON p.cluster_id = c.cluster_id
            WHERE p.contig_id = ? AND p.gene_index BETWEEN ? AND ?
            ORDER BY p.gene_index ASC
            """,
            [rec["contig_id"], lo, hi],
        ).fetchall()

        neighbors = []
        prev_end = None
        for r in rows:
            s_pos, e_pos = int(r[3]), int(r[4])
            intergenic = (s_pos - prev_end - 1) if prev_end is not None else None
            prev_end = max(prev_end, e_pos) if prev_end is not None else e_pos
            item: dict[str, Any] = {
                "is_query": r[0] == rec["protein_id"],
                "protein_id": r[0],
                "gene_index": int(r[2]),
                "start_pos": s_pos,
                "end_pos": e_pos,
                "strand": r[5],
                "exon_count": int(r[6]),
                "length_aa": int(r[7]),
                "intergenic_bp_from_prev": intergenic,
                "cluster_id": r[10],
                "cluster_size": int(r[13]),
                "cluster_n_genera": int(r[14]),
                "cluster_domains": r[15],
                "dn_ds": r[16],
                "has_pfam": bool(r[11]),
                "pfam_summary": sanitize_text(r[12], 200),
            }
            if not blind_mode:
                item["refseq_acc"] = r[1]
                item["product"] = sanitize_text(r[8], 200)
                item["locus_tag"] = sanitize_text(r[9], 60)
            neighbors.append(item)

        out: dict[str, Any] = {
            "found": True,
            "query_protein_id": rec["protein_id"],
            "contig": {
                "contig_id": self._anon_id("CONTIG", rec["contig_id"]) if blind_mode else rec["contig_id"],
                "assembly_accession": self._anon_id("GENOME", rec["assembly_accession"]) if blind_mode else rec["assembly_accession"],
                "length": int(contig_row[2]) if contig_row else None,
                "gc_content": float(contig_row[3]) if contig_row else None,
                "is_circular": bool(contig_row[4]) if contig_row else False,
                "domain": rec["domain"],
                **({} if blind_mode else {
                    "description": sanitize_text(contig_row[1], 240) if contig_row else "",
                    "organism_name": sanitize_text(rec["organism_name"], 180),
                    "host": sanitize_text(rec["host"], 120),
                }),
            },
            "effective_window_genes": window_genes,
            "neighbor_count": len(neighbors),
            "neighbors": neighbors,
        }

        if include_dna and neighbors and contig_row and self.s.contigs_bgz.exists():
            c_len = int(contig_row[2])
            is_circ = bool(contig_row[4])
            raw_max_end = max(n["end_pos"] for n in neighbors) + dna_flank_bp
            max_allowed_end = (c_len * 2) if (is_circ and raw_max_end > c_len) else c_len
            win_start = max(1, min(n["start_pos"] for n in neighbors) - dna_flank_bp)
            win_end = min(max_allowed_end, raw_max_end)
            if win_end - win_start + 1 > 64000:
                # Center 64kb around query gene
                mid = (int(rec["start_pos"]) + int(rec["end_pos"])) // 2
                win_start = max(1, mid - 32000)
                win_end = min(max_allowed_end, win_start + 63999)
            dna = self._fetch_contig_span(rec["contig_id"], win_start, win_end, c_len, is_circ)
            out["dna_window"] = {
                "start": win_start,
                "end": win_end,
                "length_bp": len(dna),
                "wraps_origin": bool(is_circ and win_end > c_len),
                "sequence": dna,
            }

        return out

    def get_contig_dna(
        self,
        contig_id: str,
        start: int = 1,
        end: int = 64000,
        include_genes: bool = True,
        blind_mode: bool = False,
    ) -> dict[str, Any]:
        cid = validate_safe_id(contig_id, "contig_id")
        if blind_mode:
            return {"found": False, "error": "get_contig_dna is disabled in blind mode; use get_genomic_neighborhood(protein_id, include_dna=True)."}
        con = self._con()
        crow = con.execute(
            """
            SELECT c.contig_id, c.assembly_accession, c.description, c.length, c.gc_content, c.is_circular,
                   g.domain, g.organism_name, g.seq_rel_date
            FROM contigs c
            JOIN genomes g ON c.assembly_accession = g.assembly_accession
            WHERE c.contig_id = ?
            """,
            [cid],
        ).fetchone()
        if crow is None:
            return {"found": False, "error": f"Contig '{cid}' not found."}

        c_len = int(crow[3])
        s_pos = max(1, int(start))
        e_pos = min(c_len, int(end))
        if e_pos < s_pos:
            raise ValueError("end must be >= start")
        if e_pos - s_pos + 1 > 64000:
            e_pos = s_pos + 63999

        dna = self._fetch_faidx_seq(self.s.contigs_bgz, f"{cid}:{s_pos}-{e_pos}")
        gc = round((dna.count("G") + dna.count("C")) / len(dna), 4) if dna else 0.0

        genes = []
        if include_genes:
            grows = con.execute(
                """
                SELECT protein_id, refseq_acc, gene_index, start_pos, end_pos, strand,
                       length_aa, product, cluster_id, has_pfam, pfam_summary
                FROM proteins
                WHERE contig_id = ? AND end_pos >= ? AND start_pos <= ?
                ORDER BY start_pos ASC
                LIMIT 200
                """,
                [cid, s_pos, e_pos],
            ).fetchall()
            for r in grows:
                gitem = {
                    "protein_id": r[0],
                    "gene_index": int(r[2]),
                    "start_pos": int(r[3]),
                    "end_pos": int(r[4]),
                    "strand": r[5],
                    "length_aa": int(r[6]),
                    "cluster_id": r[8],
                    "has_pfam": bool(r[9]),
                    "pfam_summary": sanitize_text(r[10], 180),
                }
                if not blind_mode:
                    gitem["refseq_acc"] = r[1]
                    gitem["product"] = sanitize_text(r[7], 180)
                genes.append(gitem)

        out = {
            "found": True,
            "contig_id": self._anon_id("CONTIG", cid) if blind_mode else cid,
            "contig_length": c_len,
            "window_start": s_pos,
            "window_end": e_pos,
            "window_length_bp": len(dna),
            "window_gc": gc,
            "is_circular": bool(crow[5]),
            "genes_in_window": genes,
            "dna_sequence": dna,
        }
        if not blind_mode:
            out.update({
                "assembly_accession": crow[1],
                "description": sanitize_text(crow[2], 240),
                "domain": crow[6],
                "organism_name": sanitize_text(crow[7], 180),
                "seq_rel_date": crow[8],
            })
        return out

    def get_protein_family(
        self,
        cluster_or_protein_id: str,
        max_members: int = 20,
        include_sequences: bool = False,
        blind_mode: bool = False,
    ) -> dict[str, Any]:
        ident = validate_safe_id(cluster_or_protein_id, "cluster_or_protein_id")
        max_members = max(1, min(100, int(max_members)))
        con = self._con()

        cid = ident
        if not ident.startswith("MGC"):
            if blind_mode:
                if not ident.startswith("MGP"):
                    return {"found": False, "error": "Cluster or protein not found."}
                row = con.execute(
                    "SELECT cluster_id FROM proteins WHERE protein_id = ? LIMIT 1",
                    [ident],
                ).fetchone()
            else:
                row = con.execute(
                    "SELECT cluster_id FROM proteins WHERE protein_id = ? OR refseq_acc = ? LIMIT 1",
                    [ident, ident],
                ).fetchone()
            if row is None:
                return {"found": False, "error": "Cluster or protein not found."}
            cid = row[0]

        crow = con.execute("SELECT * FROM clusters WHERE cluster_id = ?", [cid]).fetchone()
        if crow is None:
            return {"found": False, "error": "Cluster not found."}
        ccols = [d[0] for d in con.description]
        cdict = dict(zip(ccols, crow))

        pfam_rows = con.execute(
            """
            SELECT pfam_acc, pfam_name, pfam_desc, clan, qstart, qend, evalue, bits
            FROM pfam_hits WHERE cluster_id = ? ORDER BY evalue ASC LIMIT 25
            """,
            [cid],
        ).fetchall()

        domain_breakdown = [
            {"domain": r[0], "proteins": int(r[1]), "genomes": int(r[2]), "genera": int(r[3])}
            for r in con.execute(
                """
                SELECT g.domain, COUNT(*) AS n_p, COUNT(DISTINCT p.assembly_accession) AS n_g,
                       COUNT(DISTINCT g.genus) AS n_gen
                FROM proteins p
                JOIN genomes g ON p.assembly_accession = g.assembly_accession
                WHERE p.cluster_id = ?
                GROUP BY g.domain
                ORDER BY n_p DESC
                """,
                [cid],
            ).fetchall()
        ]

        top_genera = []
        if not blind_mode:
            top_genera = [
                {"genus": sanitize_text(r[0], 100), "domain": r[1], "count": int(r[2])}
                for r in con.execute(
                    """
                    SELECT g.genus, g.domain, COUNT(*) AS n
                    FROM proteins p JOIN genomes g ON p.assembly_accession = g.assembly_accession
                    WHERE p.cluster_id = ?
                    GROUP BY g.genus, g.domain
                    ORDER BY n DESC
                    LIMIT 15
                    """,
                    [cid],
                ).fetchall()
            ]

        # Diverse member sample: pick rep first, then 1 per genus, then remaining
        mrows = con.execute(
            """
            SELECT protein_id, refseq_acc, contig_id, assembly_accession, gene_index,
                   length_aa, product, domain, organism_name, genus, seq_rel_date, aa_seq
            FROM (
                SELECT p.protein_id, p.refseq_acc, p.contig_id, p.assembly_accession, p.gene_index,
                       p.length_aa, p.product, g.domain, g.organism_name, g.genus, g.seq_rel_date, p.aa_seq,
                       row_number() OVER (PARTITION BY g.genus ORDER BY (p.protein_id = ?) DESC, p.protein_id) AS rn
                FROM proteins p
                JOIN genomes g ON p.assembly_accession = g.assembly_accession
                WHERE p.cluster_id = ?
            )
            ORDER BY (protein_id = ?) DESC, rn ASC, protein_id ASC
            LIMIT ?
            """,
            [cdict["rep_protein_id"], cid, cdict["rep_protein_id"], max_members],
        ).fetchall()

        named_genera_rows = con.execute(
            """
            SELECT DISTINCT g.genus
            FROM proteins p
            JOIN genomes g ON p.assembly_accession = g.assembly_accession
            WHERE p.cluster_id = ?
            """,
            [cid],
        ).fetchall()
        n_named_genera = sum(1 for (g,) in named_genera_rows if _is_named_genus(g))

        members = []
        for r in mrows:
            m: dict[str, Any] = {
                "protein_id": r[0],
                "is_representative": r[0] == cdict["rep_protein_id"],
                "contig_id": self._anon_id("CONTIG", r[2]) if blind_mode else r[2],
                "assembly_accession": self._anon_id("GENOME", r[3]) if blind_mode else r[3],
                "genus_id": self._anon_id("GENUS", r[9] or "") if blind_mode else sanitize_text(r[9], 100),
                "has_named_genus": _is_named_genus(r[9]),
                "gene_index": int(r[4]),
                "length_aa": int(r[5]),
                "domain": r[7],
            }
            if not blind_mode:
                m.update({
                    "refseq_acc": r[1],
                    "product": sanitize_text(r[6], 200),
                    "organism_name": sanitize_text(r[8], 160),
                    "genus": sanitize_text(r[9], 80),
                    "seq_rel_date": r[10],
                })
            if include_sequences:
                m["aa_seq"] = r[11]
            members.append(m)

        out = {
            "found": True,
            "cluster_id": cid,
            "rep_protein_id": cdict["rep_protein_id"],
            "size": int(cdict["size"]),
            "n_genomes": int(cdict["n_genomes"]),
            "n_genera": int(cdict["n_genera"]),
            "n_named_genera": int(n_named_genera),
            "n_domains": int(cdict["n_domains"]),
            "domains": cdict["domains"],
            "is_cross_domain": bool(cdict["is_cross_domain"]),
            "has_pfam": bool(cdict["has_pfam"]),
            "pfam_summary": sanitize_text(cdict["pfam_summary"], 240),
            "pfam_hits": [
                {
                    "pfam_acc": r[0], "pfam_name": sanitize_text(r[1], 80),
                    "pfam_desc": sanitize_text(r[2], 160), "clan": sanitize_text(r[3], 60),
                    "qstart": int(r[4]), "qend": int(r[5]), "evalue": float(r[6]), "bits": float(r[7]),
                }
                for r in pfam_rows
            ],
            "length_stats": {
                "min": int(cdict["min_len"]),
                "median": int(cdict["median_len"]),
                "max": int(cdict["max_len"]),
            },
            "selection": {
                "dn_ds": cdict["dn_ds"],
                "dn_ds_pairs": int(cdict["dn_ds_pairs"]),
                "mean_seq_id": round(float(cdict["mean_seq_id"]), 4),
            },
            "domain_breakdown": domain_breakdown,
            "effective_max_members": max_members,
            "members_returned": len(members),
            "members": members,
        }
        if not blind_mode:
            out["top_genera"] = top_genera
            out["release_date_range"] = [cdict["min_rel_date"], cdict["max_rel_date"]]
        return out

    def explore_clusters(
        self,
        domain: Optional[str] = None,
        domain_pure_only: bool = False,
        cross_domain_only: bool = False,
        unannotated_only: bool = False,
        max_pfam_count: Optional[int] = None,
        pfam_contains: Optional[str] = None,
        min_size: int = 5,
        max_size: Optional[int] = None,
        min_genera: int = 1,
        min_len: Optional[int] = None,
        max_len: Optional[int] = None,
        max_dn_ds: Optional[float] = None,
        min_dn_ds: Optional[float] = None,
        release_after: Optional[str] = None,
        release_before: Optional[str] = None,
        sort_by: str = "size",
        limit: int = 25,
        offset: int = 0,
        blind_mode: bool = False,
    ) -> dict[str, Any]:
        limit = max(1, min(100, int(limit)))
        offset = max(0, int(offset))
        where = ["size >= ?"]
        params: list[Any] = [max(1, int(min_size))]

        if domain:
            if domain not in ("Bacteria", "Archaea", "Viruses", "Eukaryota"):
                raise ValueError("domain must be one of Bacteria, Archaea, Viruses, Eukaryota")
            if domain_pure_only:
                where.append("domains = ?")
            else:
                where.append("contains(domains, ?)")
            params.append(domain)
        elif domain_pure_only:
            where.append("n_domains = 1")
        if cross_domain_only:
            where.append("is_cross_domain = true")
        if unannotated_only:
            where.append("has_pfam = false")
        if max_pfam_count is not None:
            mp = int(max_pfam_count)
            if mp < 0:
                raise ValueError("max_pfam_count must be >= 0")
            where.append("(SELECT COUNT(DISTINCT ph.pfam_acc) FROM pfam_hits ph WHERE ph.cluster_id = clusters.cluster_id) <= ?")
            params.append(mp)
        if pfam_contains:
            where.append("lower(pfam_summary) LIKE ?")
            params.append(f"%{pfam_contains.strip().lower()[:60]}%")
        if max_size is not None:
            where.append("size <= ?")
            params.append(int(max_size))
        if min_genera > 1:
            where.append("n_genera >= ?")
            params.append(int(min_genera))
        if min_len is not None:
            where.append("median_len >= ?")
            params.append(int(min_len))
        if max_len is not None:
            where.append("median_len <= ?")
            params.append(int(max_len))
        if max_dn_ds is not None:
            where.append("dn_ds IS NOT NULL AND dn_ds <= ?")
            params.append(float(max_dn_ds))
        if min_dn_ds is not None:
            where.append("dn_ds IS NOT NULL AND dn_ds >= ?")
            params.append(float(min_dn_ds))
        if release_after and not blind_mode:
            where.append("max_rel_date >= ?")
            params.append(release_after.strip()[:10])
        if release_before and not blind_mode:
            where.append("min_rel_date <= ?")
            params.append(release_before.strip()[:10])

        order_map = {
            "size": "size DESC, cluster_id ASC",
            "genera": "n_genera DESC, size DESC, cluster_id ASC",
            "dn_ds": "dn_ds DESC NULLS LAST, size DESC, cluster_id ASC",
            "dn_ds_asc": "dn_ds ASC NULLS LAST, size DESC, cluster_id ASC",
            "dn_ds_desc": "dn_ds DESC NULLS LAST, size DESC, cluster_id ASC",
            "length_desc": "median_len DESC, size DESC, cluster_id ASC",
            "cluster_id": "cluster_id ASC",
        }
        order_sql = order_map.get(sort_by)
        if order_sql is None:
            raise ValueError(f"sort_by must be one of {list(order_map.keys())}")

        where_sql = " AND ".join(where)
        con = self._con()
        total = int(con.execute(f"SELECT COUNT(*) FROM clusters WHERE {where_sql}", params).fetchone()[0])
        rows = con.execute(
            f"""
            SELECT cluster_id, rep_protein_id, size, n_genomes, n_genera, domains,
                   is_cross_domain, has_pfam, pfam_summary, median_len, dn_ds, dn_ds_pairs,
                   mean_seq_id, max_rel_date
            FROM clusters
            WHERE {where_sql}
            ORDER BY {order_sql}
            LIMIT ? OFFSET ?
            """,
            params + [limit, offset],
        ).fetchall()

        pfam_counts: dict[str, int] = {}
        if rows:
            cids = [r[0] for r in rows]
            ph_pl = ",".join(["?"] * len(cids))
            for cid, cnt in con.execute(
                f"SELECT cluster_id, COUNT(DISTINCT pfam_acc) FROM pfam_hits WHERE cluster_id IN ({ph_pl}) GROUP BY cluster_id",
                cids,
            ).fetchall():
                pfam_counts[cid] = int(cnt)

        clusters = []
        for r in rows:
            item = {
                "cluster_id": r[0],
                "rep_protein_id": r[1],
                "size": int(r[2]),
                "n_genomes": int(r[3]),
                "n_genera": int(r[4]),
                "domains": r[5],
                "is_cross_domain": bool(r[6]),
                "has_pfam": bool(r[7]),
                "pfam_count": pfam_counts.get(r[0], 0),
                "pfam_summary": sanitize_text(r[8], 200),
                "median_len": int(r[9]),
                "dn_ds": r[10],
                "dn_ds_pairs": int(r[11]),
                "mean_seq_id": round(float(r[12]), 4),
            }
            if not blind_mode:
                item["max_rel_date"] = r[13]
            clusters.append(item)

        return {
            "total_matching_clusters": total,
            "effective_limit": limit,
            "returned": len(clusters),
            "offset": offset,
            "clusters": clusters,
        }

    def search_sequence(
        self,
        query: str,
        max_hits: int = 25,
        min_seq_id: float = 0.0,
        evalue: float = 1e-3,
        sensitivity: float = 5.7,
        representatives_only: bool = False,
        target_domain: Optional[str] = None,
        blind_mode: bool = False,
    ) -> dict[str, Any]:
        max_hits = max(1, min(200, int(max_hits)))
        min_seq_id = max(0.0, min(1.0, float(min_seq_id)))
        evalue = max(1e-300, min(10.0, float(evalue)))
        sensitivity = max(1.0, min(7.5, float(sensitivity)))
        if target_domain is not None:
            target_domain = target_domain.strip() or None
        if target_domain and target_domain not in ("Bacteria", "Archaea", "Viruses", "Eukaryota"):
            raise ValueError("target_domain must be one of Bacteria, Archaea, Viruses, Eukaryota")

        q_clean = (query or "").strip()
        resolved_from = None
        if looks_like_protein_id(q_clean):
            if blind_mode and not q_clean.startswith("MGP"):
                raise ValueError("In blind mode, protein ID queries must use internal MGP identifiers.")
            rec = self._resolve_protein_row(q_clean, blind_mode=blind_mode)
            if rec is None:
                raise ValueError("Protein ID not found in openmgdb.")
            aa = rec["aa_seq"]
            resolved_from = rec["protein_id"]
        else:
            aa = validate_aa_sequence(q_clean)

        work = Path(tempfile.mkdtemp(prefix="mmseq_", dir=self.s.tmp_dir))
        try:
            q_faa = work / "query.faa"
            q_faa.write_text(f">query\n{aa}\n")
            out_tsv = work / "hits.tsv"
            mm_tmp = work / "tmp"
            mm_tmp.mkdir()

            target_db = self.s.mmseqs_reps_db if representatives_only else self.s.mmseqs_proteins_db
            if not target_db.exists():
                raise RuntimeError(f"MMseqs2 target database '{target_db.name}' is not built.")
            if target_domain:
                max_seqs_cap = max(max_hits * 15, 3000)
            else:
                max_seqs_cap = max(max_hits * 4, MMSEQS_REPS_MAX_SEQS) if representatives_only else max(max_hits * 2, 100)
            if not self.heavy_sem.acquire(timeout=self.s.heavy_wait_timeout_s):
                raise TimeoutError("Server busy: heavy search concurrency queue timed out; retry shortly.")
            try:
                self._run_subproc(
                    [
                        "mmseqs", "easy-search",
                        str(q_faa), str(target_db), str(out_tsv), str(mm_tmp),
                        "--threads", str(self.s.search_threads),
                        "-e", str(evalue),
                        "--min-seq-id", str(min_seq_id),
                        "-s", str(sensitivity),
                        "--max-seqs", str(max_seqs_cap),
                        "--format-output", "target,fident,alnlen,qstart,qend,tstart,tend,qcov,tcov,evalue,bits",
                        "-v", "0",
                    ],
                    timeout_s=120,
                )
            finally:
                self.heavy_sem.release()

            raw_hits = []
            if out_tsv.exists():
                with out_tsv.open() as f:
                    for line in f:
                        parts = line.rstrip("\n").split("\t")
                        if len(parts) < 11:
                            continue
                        raw_hits.append({
                            "protein_id": parts[0],
                            "fident": round(float(parts[1]), 4),
                            "alnlen": int(parts[2]),
                            "qstart": int(parts[3]),
                            "qend": int(parts[4]),
                            "tstart": int(parts[5]),
                            "tend": int(parts[6]),
                            "qcov": round(float(parts[7]), 4),
                            "tcov": round(float(parts[8]), 4),
                            "evalue": float(parts[9]),
                            "bits": float(parts[10]),
                        })
                        if not target_domain and len(raw_hits) >= max_hits:
                            break
                        if target_domain and len(raw_hits) >= max_seqs_cap:
                            break

            if not raw_hits:
                res_empty: dict[str, Any] = {"query_length_aa": len(aa), "resolved_from": resolved_from, "representatives_only": bool(representatives_only), "effective_max_hits": max_hits, "hit_count": 0, "hits": []}
                if target_domain:
                    res_empty["target_domain"] = target_domain
                return res_empty

            ids = [h["protein_id"] for h in raw_hits]
            placeholders = ",".join(["?"] * len(ids))
            con = self._con()
            sql_meta = f"""
                SELECT p.protein_id, p.refseq_acc, p.contig_id, p.assembly_accession, p.gene_index,
                       p.length_aa, p.product, p.cluster_id, p.has_pfam, p.pfam_summary,
                       c.size AS cluster_size, c.dn_ds,
                       g.domain, g.organism_name, g.genus, c.domains AS cluster_domains
                FROM proteins p
                JOIN clusters c ON p.cluster_id = c.cluster_id
                JOIN genomes g ON p.assembly_accession = g.assembly_accession
                WHERE p.protein_id IN ({placeholders})
            """
            sql_params: list[Any] = list(ids)
            if target_domain:
                sql_meta += " AND g.domain = ?"
                sql_params.append(target_domain)
            meta_rows = con.execute(sql_meta, sql_params).fetchall()
            meta_map = {r[0]: r for r in meta_rows}

            enriched = []
            for h in raw_hits:
                r = meta_map.get(h["protein_id"])
                if r is None:
                    continue
                item = {
                    **h,
                    "length_aa": int(r[5]),
                    "cluster_id": r[7],
                    "cluster_size": int(r[10]),
                    "cluster_domains": r[15],
                    "dn_ds": r[11],
                    "has_pfam": bool(r[8]),
                    "pfam_summary": sanitize_text(r[9], 180),
                    "contig_id": self._anon_id("CONTIG", r[2]) if blind_mode else r[2],
                    "gene_index": int(r[4]),
                    "domain": r[12],
                }
                if not blind_mode:
                    item.update({
                        "refseq_acc": r[1],
                        "assembly_accession": r[3],
                        "product": sanitize_text(r[6], 200),
                        "organism_name": sanitize_text(r[13], 160),
                        "genus": sanitize_text(r[14], 80),
                    })
                enriched.append(item)
                if len(enriched) >= max_hits:
                    break

            res_ok: dict[str, Any] = {
                "query_length_aa": len(aa),
                "resolved_from": resolved_from,
                "representatives_only": bool(representatives_only),
                "effective_max_hits": max_hits,
                "hit_count": len(enriched),
                "hits": enriched,
            }
            if target_domain:
                res_ok["target_domain"] = target_domain
            return res_ok
        finally:
            shutil.rmtree(work, ignore_errors=True)

    def _find_prostt5_model(self) -> Optional[Path]:
        # foldseek databases ProstT5 creates directory or weights prefix under data/structures/prostt5
        p = self.s.foldseek_prostt5_dir
        if p.exists():
            return p
        # Check for weights file/dir starting with prostt5
        for cand in sorted((self.s.data_dir / "structures").glob("prostt5*")):
            return cand
        return None

    def search_structure(
        self,
        query: str,
        query_type: str = "auto",
        target_db: str = "all",
        max_hits: int = 25,
        evalue: float = 1e-3,
        blind_mode: bool = False,
    ) -> dict[str, Any]:
        max_hits = max(1, min(100, int(max_hits)))
        evalue = max(1e-300, min(10.0, float(evalue)))
        if query_type not in ("auto", "protein_id", "sequence", "pdb_text"):
            raise ValueError("query_type must be one of: auto, protein_id, sequence, pdb_text")
        if target_db not in ("fast", "all", "pdb", "afdb_sp", "cath50", "bfvd"):
            raise ValueError("target_db must be one of: fast, all, pdb, afdb_sp, cath50, bfvd")

        db_map = {
            "pdb": self.s.foldseek_pdb_db,
            "afdb_sp": self.s.foldseek_afdb_sp_db,
            "cath50": self.s.foldseek_cath50_db,
            "bfvd": self.s.foldseek_bfvd_db,
        }
        fast_set = {"pdb", "afdb_sp", "cath50"}
        targets = [
            (k, v) for k, v in db_map.items()
            if v.exists() and (target_db == "all" or (target_db == "fast" and k in fast_set) or target_db == k)
        ]
        if not targets:
            raise RuntimeError(f"Requested Foldseek structure database(s) '{target_db}' not built yet.")

        q_raw = (query or "").strip()
        mode = query_type
        if mode == "auto":
            if "ATOM  " in q_raw:
                mode = "pdb_text"
            elif looks_like_protein_id(q_raw):
                mode = "protein_id"
            else:
                mode = "sequence"

        resolved_from = None
        work = Path(tempfile.mkdtemp(prefix="fseek_", dir=self.s.tmp_dir))
        try:
            q_db = work / "qdb"
            if mode == "pdb_text":
                pdb_clean = sanitize_pdb_text(q_raw)
                q_pdb = work / "query.pdb"
                q_pdb.write_text(pdb_clean)
                aa = None
                prostt5 = None
            else:
                if mode == "protein_id":
                    if blind_mode and not q_raw.startswith("MGP"):
                        raise ValueError("In blind mode, protein ID queries must use internal MGP identifiers.")
                    rec = self._resolve_protein_row(q_raw, blind_mode=blind_mode)
                    if rec is None:
                        raise ValueError("Protein ID not found in openmgdb.")
                    aa = rec["aa_seq"]
                    resolved_from = rec["protein_id"]
                else:
                    aa = validate_aa_sequence(q_raw)

                prostt5 = self._find_prostt5_model()
                if prostt5 is None:
                    raise RuntimeError("ProstT5 model not available locally for sequence-to-structure search.")
                q_faa = work / "query.faa"
                q_faa.write_text(f">query\n{aa}\n")

            all_hits = []
            if not self.heavy_sem.acquire(timeout=self.s.heavy_wait_timeout_s):
                raise TimeoutError("Server busy: heavy structure search concurrency queue timed out; retry shortly.")
            try:
                if mode == "pdb_text":
                    self._run_subproc(
                        ["foldseek", "createdb", str(q_pdb), str(q_db), "--threads", str(self.s.search_threads), "-v", "0"],
                        timeout_s=60,
                    )
                else:
                    self._run_subproc(
                        [
                            "foldseek", "createdb", str(q_faa), str(q_db),
                            "--prostt5-model", str(prostt5),
                            "--threads", str(self.s.search_threads),
                            "-v", "0",
                        ],
                        timeout_s=180,
                    )

                for tname, tpath in targets:
                    res_db = work / f"res_{tname}"
                    t_tmp = work / f"tmp_{tname}"
                    t_tmp.mkdir()
                    out_tsv = work / f"hits_{tname}.tsv"
                    self._run_subproc(
                        [
                            "foldseek", "search", str(q_db), str(tpath), str(res_db), str(t_tmp),
                            "--threads", str(self.s.search_threads),
                            "-e", str(evalue),
                            "--max-seqs", str(max(max_hits * 2, FOLDSEEK_MAX_SEQS)),
                            "-a",
                            "-v", "0",
                        ],
                        timeout_s=120,
                    )
                    has_ca = (mode == "pdb_text")
                    fmt = (
                        "target,fident,alnlen,qstart,qend,tstart,tend,qcov,tcov,evalue,bits,prob,alntmscore"
                        if has_ca
                        else "target,fident,alnlen,qstart,qend,tstart,tend,qcov,tcov,evalue,bits"
                    )
                    self._run_subproc(
                        [
                            "foldseek", "convertalis", str(q_db), str(tpath), str(res_db), str(out_tsv),
                            "--format-output", fmt,
                            "--threads", str(self.s.search_threads),
                            "-v", "0",
                        ],
                        timeout_s=60,
                    )
                    min_cols = 13 if has_ca else 11
                    if out_tsv.exists():
                        with out_tsv.open() as f:
                            for line in f:
                                parts = line.rstrip("\n").split("\t")
                                if len(parts) < min_cols:
                                    continue
                                tid = sanitize_text(parts[0], 100)
                                hit_rec: dict[str, Any] = {
                                    "target_db": tname,
                                    "target_id": tid,
                                    "fident": round(float(parts[1]), 4),
                                    "alnlen": int(parts[2]),
                                    "qstart": int(parts[3]),
                                    "qend": int(parts[4]),
                                    "tstart": int(parts[5]),
                                    "tend": int(parts[6]),
                                    "qcov": round(float(parts[7]), 4),
                                    "tcov": round(float(parts[8]), 4),
                                    "evalue": float(parts[9]),
                                    "bits": float(parts[10]),
                                    "prob": round(float(parts[11]), 4) if has_ca else None,
                                    "alntmscore": round(float(parts[12]), 4) if has_ca else None,
                                }
                                if tname == "cath50":
                                    hit_rec["cath_superfamily"] = self._get_cath_map().get(tid)
                                all_hits.append(hit_rec)
            finally:
                self.heavy_sem.release()

            # Sort each DB internally by (-bits, evalue), then interleave across DBs when multiple DBs
            # are queried so domain-level DBs (e.g. cath50) are never starved by full-length DBs (e.g. afdb_sp).
            by_db: dict[str, list[dict[str, Any]]] = {t[0]: [] for t in targets}
            for h in all_hits:
                by_db[h["target_db"]].append(h)
            for hs in by_db.values():
                hs.sort(key=lambda h: (-h["bits"], h["evalue"], h["target_id"]))

            if len(targets) == 1:
                top_hits = by_db[targets[0][0]][:max_hits]
            else:
                top_hits = []
                idx = 0
                while len(top_hits) < max_hits:
                    added = False
                    for tname, _ in targets:
                        hs = by_db[tname]
                        if idx < len(hs):
                            top_hits.append(hs[idx])
                            added = True
                            if len(top_hits) >= max_hits:
                                break
                    if not added:
                        break
                    idx += 1
                top_hits.sort(key=lambda h: (-h["bits"], h["evalue"], h["target_id"]))

            per_db_summary = {}
            for tname, _ in targets:
                hs = by_db[tname]
                ret_n = sum(1 for h in top_hits if h["target_db"] == tname)
                per_db_summary[tname] = {
                    "total_hits": len(hs),
                    "returned_hits": ret_n,
                    "truncated": len(hs) > ret_n,
                    "max_fident_top50": max((h["fident"] for h in hs[:50]), default=0.0),
                }
            return {
                "query_mode": mode,
                "resolved_from": resolved_from,
                "searched_dbs": [t[0] for t in targets],
                "effective_max_hits": max_hits,
                "per_db_summary": per_db_summary,
                "hit_count": len(top_hits),
                "hits": top_hits,
            }
        finally:
            shutil.rmtree(work, ignore_errors=True)
