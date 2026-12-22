from __future__ import annotations

import json
import logging
import os
import re
import shutil
import subprocess
import tempfile
import threading
import time
from pathlib import Path
from typing import Any, Optional

import httpx

from . import __version__
from .config import _default_root, env
from .backends import looks_like_protein_id, sanitize_pdb_text, sanitize_text, validate_aa_sequence, validate_safe_id

# Hardcoded SSRF-safe upstream allowlist + polite rate limits (min seconds between calls per host)
UPSTREAM_HOSTS = {
    "uniprot": ("https://rest.uniprot.org", 0.3),
    "interpro": ("https://www.ebi.ac.uk/interpro/api", 0.3),
    "ena": ("https://www.ebi.ac.uk/ena/portal/api", 0.3),
    "ncbi": ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils", 0.4),
    "mgnify": ("https://www.ebi.ac.uk/metagenomics/api/v1", 0.4),
    "pride": ("https://www.ebi.ac.uk/pride/ws/archive/v2", 0.4),
    "europepmc": ("https://www.ebi.ac.uk/europepmc/webservices/rest", 0.4),
    "ebi_hmmer": ("https://www.ebi.ac.uk/Tools/hmmer/api/v1", 1.0),
    "ncbi_blast": ("https://blast.ncbi.nlm.nih.gov", 10.0),
    "ensembl": ("https://rest.ensembl.org", 0.25),
    "logan": ("https://logan-pub.s3.amazonaws.com", 0.5),
    "rcsb": ("https://files.rcsb.org", 0.3),
    "alphafold": ("https://alphafold.ebi.ac.uk", 0.3),
    "gtdb": ("https://gtdb-api.ecogenomic.org", 0.5),
    "foldseek_remote": ("https://search.foldseek.com/api", 3.0),
    "spire": ("https://spire.embl.de/api/v1", 0.5),
    "jgi": ("https://files.jgi.doe.gov", 0.8),
}

RE_SRA_ACC = re.compile(r"^[SED]RR\d{5,12}$")
RE_SPECIES = re.compile(r"^[a-z][a-z0-9_]{2,60}$")
RE_UNIPROT_ACC = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$")
RE_SECRET_PARAM = re.compile(r"(?i)((?:api[_-]?key|token|authorization)\s*[=:]\s*(?:bearer\s+)?)([^\s&'\"<>]+)")
MAX_RESP_BYTES = 2_500_000
MAX_LOGAN_ZST_BYTES = 180_000_000  # 180 MB compressed cap
MAX_LOGAN_FASTA_BYTES = 800_000_000  # 800 MB decompressed DNA cap
MIN_LOGAN_FREE_BYTES = 1_500_000_000  # 1.5 GB free disk requirement


def redact_secrets(text: str) -> str:
    """Strip secret query parameters or bearer tokens before logging or returning errors."""
    return RE_SECRET_PARAM.sub(r"\1[REDACTED]", text or "")


class _SecretRedactingFilter(logging.Filter):
    """Ensure credential-bearing URLs or headers are never emitted by HTTP client loggers."""

    def filter(self, record: logging.LogRecord) -> bool:
        try:
            msg = record.getMessage()
            redacted = redact_secrets(msg)
            if redacted != msg:
                record.msg = redacted
                record.args = ()
        except Exception:
            pass
        return True


_REDACT_FILTER = _SecretRedactingFilter()
for _lname in ("httpx", "httpcore", "httpx2", "httpcore2", "openmgdb"):
    _lg = logging.getLogger(_lname)
    if _REDACT_FILTER not in _lg.filters:
        _lg.addFilter(_REDACT_FILTER)


def sanitize_proxy_response(obj: Any, *, key_name: str = "", depth: int = 0) -> Any:
    """Final recursive sanitization pass over all upstream proxy responses."""
    if depth > 8:
        return "[truncated]"
    if obj is None or isinstance(obj, (bool, int, float)):
        return obj
    if isinstance(obj, str):
        limit = 4500 if key_name in ("sequence", "dna_snippet") else 500
        return sanitize_text(obj, max_len=limit)
    if isinstance(obj, list):
        return [sanitize_proxy_response(x, key_name=key_name, depth=depth + 1) for x in obj[:100]]
    if isinstance(obj, dict):
        out: dict[str, Any] = {}
        for idx, (k, v) in enumerate(obj.items()):
            if idx >= 80:
                break
            clean_k = sanitize_text(k, 80)
            out[clean_k] = sanitize_proxy_response(v, key_name=clean_k, depth=depth + 1)
        return out
    return sanitize_text(str(obj), max_len=300)


def sanitize_query_str(q: str, field: str = "query", max_len: int = 200) -> str:
    s = (q or "").strip()
    if not s or len(s) > max_len:
        raise ValueError(f"{field} must be 1..{max_len} characters.")
    if any(ch in s for ch in ("\x00", "\n", "\r", "<", ">", ";")):
        raise ValueError(f"{field} contains forbidden control or delimiter characters.")
    return s


def sanitize_obj(obj: Any, max_str: int = 300, max_list: int = 40, depth: int = 0) -> Any:
    """Recursively sanitize untrusted upstream JSON against prompt injections & huge payloads."""
    if depth > 6:
        return "[truncated]"
    if obj is None or isinstance(obj, (bool, int, float)):
        return obj
    if isinstance(obj, str):
        return sanitize_text(obj, max_len=max_str)
    if isinstance(obj, list):
        return [sanitize_obj(x, max_str=max_str, max_list=max_list, depth=depth + 1) for x in obj[:max_list]]
    if isinstance(obj, dict):
        out = {}
        for idx, (k, v) in enumerate(obj.items()):
            if idx >= 60:
                break
            out[sanitize_text(k, 80)] = sanitize_obj(v, max_str=max_str, max_list=max_list, depth=depth + 1)
        return out
    return sanitize_text(str(obj), max_len=max_str)


class LiveProxyClient:
    """License-tiered live bioinformatics proxy client with strict SSRF, rate-limit, and sanitization guards."""

    def __init__(
        self,
        root: Optional[Path] = None,
        tmp_dir: Optional[Path] = None,
        search_threads: int = 16,
        heavy_sem: Optional[threading.Semaphore] = None,
        heavy_timeout_s: float = 30.0,
    ):
        self._locks = {k: threading.Lock() for k in UPSTREAM_HOSTS}
        self._last_ts = {k: 0.0 for k in UPSTREAM_HOSTS}
        self._ncbi_key = (os.environ.get("NCBI_API_KEY") or "").strip() or None
        self._jgi_token = (os.environ.get("JGI_API_TOKEN") or "").strip() or None
        self._ebi_email = (env("EMAIL") or "").strip() or "openmgdb-eval@example.org"
        self._ua = f"openmgdb/{__version__} (polite open-science/eval client)"
        self._root = root or _default_root()
        self._tmp_dir = tmp_dir or (self._root / "tmp/runtime")
        self._tmp_dir.mkdir(parents=True, exist_ok=True)
        self._threads = search_threads
        self._heavy_sem = heavy_sem or threading.Semaphore(2)
        self._heavy_timeout_s = max(1.0, float(heavy_timeout_s))
        self._env = os.environ.copy()
        self._env["PATH"] = f"{self._root / 'bin'}:{self._root / '.nix-tools/bin'}:{self._env.get('PATH', '')}"

    def _throttle(self, host_key: str) -> None:
        _, min_interval = UPSTREAM_HOSTS[host_key]
        with self._locks[host_key]:
            now = time.monotonic()
            scheduled = max(now, self._last_ts[host_key] + min_interval)
            self._last_ts[host_key] = scheduled
            wait = scheduled - now
        if wait > 0:
            time.sleep(wait)

    def _stream_bytes(
        self,
        client: httpx.Client,
        method: str,
        url: str,
        *,
        host_key: str,
        max_bytes: int,
        **kwargs: Any,
    ) -> bytes:
        try:
            with client.stream(method, url, **kwargs) as r:
                if r.status_code >= 400:
                    raise RuntimeError(f"Upstream {host_key} returned HTTP {r.status_code}.")
                chunks: list[bytes] = []
                total = 0
                for chunk in r.iter_bytes(chunk_size=65536):
                    total += len(chunk)
                    if total > max_bytes:
                        raise RuntimeError(f"Upstream {host_key} response exceeded {max_bytes} byte safety cap.")
                    chunks.append(chunk)
                return b"".join(chunks)
        except httpx.HTTPError as exc:
            raise RuntimeError(f"Upstream {host_key} request failed ({type(exc).__name__}).") from None

    def _get_json(self, host_key: str, path: str, params: Optional[dict[str, Any]] = None, timeout: float = 20.0, extra_headers: Optional[dict[str, str]] = None) -> Any:
        self._throttle(host_key)
        base, _ = UPSTREAM_HOSTS[host_key]
        if not path.startswith("/"):
            raise ValueError("Internal path must start with /")
        url = base + path
        headers = {"User-Agent": self._ua, "Accept": "application/json"}
        if extra_headers:
            headers.update(extra_headers)
        with httpx.Client(timeout=timeout, follow_redirects=False, headers=headers) as client:
            raw = self._stream_bytes(client, "GET", url, host_key=host_key, max_bytes=MAX_RESP_BYTES, params=params)
            return json.loads(raw.decode("utf-8", errors="replace"))

    def _get_text(
        self,
        host_key: str,
        path: str,
        params: Optional[dict[str, Any]] = None,
        timeout: float = 20.0,
        max_bytes: int = MAX_RESP_BYTES * 3,
    ) -> str:
        self._throttle(host_key)
        base, _ = UPSTREAM_HOSTS[host_key]
        if not path.startswith("/"):
            raise ValueError("Internal path must start with /")
        url = base + path
        headers = {"User-Agent": self._ua}
        with httpx.Client(timeout=timeout, follow_redirects=False, headers=headers) as client:
            raw = self._stream_bytes(client, "GET", url, host_key=host_key, max_bytes=max_bytes, params=params)
            return raw.decode("utf-8", errors="replace")

    # =========================================================================
    # TIER 1: PERMISSIVE LIVE APIs (PD / CC0 / CC BY 4.0 / Apache 2.0) -> CACHEABLE
    # =========================================================================

    def search_hmmer_global(
        self,
        sequence: str,
        database: str = "mgnify30_c2",
        max_hits: int = 25,
    ) -> dict[str, Any]:
        """Search EMBL-EBI HMMER v1 phmmer over MGnify30 (billions of metagenomic proteins), UniProtKB, RefProt, SwissProt, or PDB."""
        allowed = {"mgnify30_c2", "mgnify30_c5_fl", "mgnify30_c5_ppfam", "uniprot", "refprot", "swissprot", "pdb", "rp15", "rp35", "rp55", "rp75"}
        if database not in allowed:
            raise ValueError(f"Unsupported HMMER database '{database}'. Allowed: {sorted(allowed)}")
        aa = validate_aa_sequence(sequence)
        max_hits = max(1, min(100, int(max_hits)))

        self._throttle("ebi_hmmer")
        base, _ = UPSTREAM_HOSTS["ebi_hmmer"]
        headers = {"User-Agent": self._ua, "Accept": "application/json", "Content-Type": "application/json"}
        with httpx.Client(timeout=30.0, follow_redirects=False, headers=headers) as client:
            raw_sub = self._stream_bytes(
                client,
                "POST",
                f"{base}/search/phmmer",
                host_key="ebi_hmmer",
                max_bytes=MAX_RESP_BYTES,
                json={"database": database, "input": f">query\n{aa}\n"},
            )
            job_id = validate_safe_id(str(json.loads(raw_sub.decode("utf-8", errors="replace")).get("id", "")), "hmmer_job_id")

            deadline = time.monotonic() + 75.0
            data = None
            while time.monotonic() < deadline:
                time.sleep(2.0)
                self._throttle("ebi_hmmer")
                raw_res = self._stream_bytes(
                    client,
                    "GET",
                    f"{base}/result/{job_id}",
                    host_key="ebi_hmmer",
                    max_bytes=MAX_RESP_BYTES * 3,
                    params={"with_architecture": "false"},
                )
                body = json.loads(raw_res.decode("utf-8", errors="replace"))
                status = str(body.get("status", "")).upper()
                if status in ("SUCCESS", "DONE", "FINISHED") or body.get("result") is not None:
                    data = body.get("result") or {}
                    break
                if status in ("FAILURE", "ERROR", "REVOKED"):
                    raise RuntimeError(f"EBI HMMER job {job_id} failed with status={status}")
            if data is None:
                raise TimeoutError(f"EBI HMMER job {job_id} timed out after 75s.")

        raw_hits = (data.get("hits") or [])[:max_hits]
        hits = []
        for h in raw_hits:
            meta = h.get("metadata") or {}
            hits.append({
                "accession": sanitize_text(meta.get("accession") or h.get("acc") or h.get("name"), 80),
                "identifier": sanitize_text(meta.get("identifier") or h.get("name"), 80),
                "description": sanitize_text(meta.get("description") or h.get("desc"), 220),
                "species": sanitize_text(meta.get("species") or meta.get("organism") or h.get("species"), 120),
                "taxonomy_id": meta.get("taxonomy_id"),
                "pfam_architecture": sanitize_text(meta.get("architecture"), 160),
                "structures": sanitize_obj((meta.get("structures") or [])[:5], max_str=60, max_list=5),
                "evalue": h.get("evalue"),
                "score": h.get("score"),
                "ndom": h.get("ndom"),
            })
        stats = data.get("stats") or {}
        return {
            "job_id": job_id,
            "database": database,
            "total_hits": stats.get("nhits", len(raw_hits)),
            "db_nseqs": stats.get("Z"),
            "returned": len(hits),
            "hits": hits,
        }

    def search_ncbi_blast(
        self,
        sequence: Optional[str] = None,
        database: str = "nr",
        max_hits: int = 20,
        evalue: float = 1e-3,
        rid: Optional[str] = None,
        wait_s: int = 20,
    ) -> dict[str, Any]:
        """Run or poll NCBI QBLAST (blastp) against U.S. Gov Public Domain DBs (nr ~600M+, refseq_protein, refseq_select_prot, swissprot, pdb).

        If NCBI's public queue takes longer than wait_s, returns status='PENDING' with a rid you can re-pass to fetch results later.
        """
        allowed = {"nr", "refseq_protein", "refseq_select_prot", "swissprot", "pdb"}
        if database not in allowed:
            raise ValueError(f"Unsupported NCBI BLAST database '{database}'. Allowed: {sorted(allowed)}")
        max_hits = max(1, min(50, int(max_hits)))
        evalue = max(1e-300, min(10.0, float(evalue)))
        wait_s = max(0, min(60, int(wait_s)))

        base, _ = UPSTREAM_HOSTS["ncbi_blast"]
        with httpx.Client(timeout=30.0, follow_redirects=False, headers={"User-Agent": self._ua}) as client:
            fresh_submit = False
            if rid:
                req_id = validate_safe_id(rid, "rid")
            else:
                if not sequence:
                    raise ValueError("Provide either 'sequence' (or protein_id) or an existing 'rid' to poll.")
                aa = validate_aa_sequence(sequence)
                self._throttle("ncbi_blast")
                raw_put = self._stream_bytes(
                    client,
                    "POST",
                    f"{base}/Blast.cgi",
                    host_key="ncbi_blast",
                    max_bytes=MAX_RESP_BYTES,
                    data={
                        "CMD": "Put", "PROGRAM": "blastp", "DATABASE": database,
                        "QUERY": f">query\n{aa}\n", "EXPECT": str(evalue),
                        "HITLIST_SIZE": str(max_hits), "TOOL": "openmgdb", "EMAIL": self._ebi_email,
                    },
                )
                m_rid = re.search(r"RID = ([A-Za-z0-9_-]+)", raw_put.decode("utf-8", errors="replace"))
                if not m_rid:
                    raise RuntimeError("NCBI QBLAST did not return a request ID (RID).")
                req_id = m_rid.group(1)
                fresh_submit = True

            # Respect NCBI QBLAST developer guidelines: >=10s between contacts and >=60s between polls of the same RID.
            ready = False
            if not fresh_submit or wait_s >= 10:
                self._throttle("ncbi_blast")
                raw_st = self._stream_bytes(
                    client,
                    "GET",
                    f"{base}/Blast.cgi",
                    host_key="ncbi_blast",
                    max_bytes=MAX_RESP_BYTES,
                    params={"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": req_id},
                )
                st_txt = raw_st.decode("utf-8", errors="replace")
                if "Status=READY" in st_txt:
                    ready = True
                elif "Status=FAILED" in st_txt or "Status=UNKNOWN" in st_txt:
                    raise RuntimeError(f"NCBI QBLAST job {req_id} failed or expired.")

            if not ready:
                return {
                    "status": "PENDING",
                    "rid": req_id,
                    "database": database,
                    "returned": 0,
                    "hits": [],
                    "note": f"NCBI QBLAST job {req_id} is still queued on NCBI servers. Call search_ncbi_blast(rid='{req_id}') again in ~60s.",
                }

            self._throttle("ncbi_blast")
            raw_json = self._stream_bytes(
                client,
                "GET",
                f"{base}/Blast.cgi",
                host_key="ncbi_blast",
                max_bytes=MAX_RESP_BYTES * 3,
                params={"CMD": "Get", "FORMAT_OBJECT": "Alignment", "FORMAT_TYPE": "JSON2_S", "RID": req_id},
                timeout=45.0,
            )
            data = json.loads(raw_json.decode("utf-8", errors="replace"))

        reports = data.get("BlastOutput2") or []
        search_obj = (((reports[0].get("report") or {}).get("results") or {}).get("search") or {}) if reports else {}
        raw_hits = (search_obj.get("hits") or [])[:max_hits]
        hits = []
        for h in raw_hits:
            desc0 = (h.get("description") or [{}])[0]
            hsp0 = (h.get("hsps") or [{}])[0]
            aln_len = hsp0.get("align_len") or 1
            ident = hsp0.get("identity") or 0
            hits.append({
                "accession": sanitize_text(desc0.get("accession") or desc0.get("id"), 80),
                "title": sanitize_text(desc0.get("title"), 240),
                "organism": sanitize_text(desc0.get("sciname"), 120),
                "taxid": desc0.get("taxid"),
                "length_aa": h.get("len"),
                "evalue": hsp0.get("evalue"),
                "bits": hsp0.get("bit_score"),
                "fident": round(ident / aln_len, 4),
                "align_len": aln_len,
                "qstart": hsp0.get("query_from"),
                "qend": hsp0.get("query_to"),
                "tstart": hsp0.get("hit_from"),
                "tend": hsp0.get("hit_to"),
            })
        return {"status": "READY", "rid": req_id, "database": database, "returned": len(hits), "hits": hits}

    def lookup_ensembl(
        self,
        query: str,
        mode: str = "lookup_id",
        species: str = "homo_sapiens",
    ) -> dict[str, Any]:
        """Query Ensembl REST API (Apache 2.0 / Open EBI) for eukaryotic gene/exon/transcript structure or cross-species homologies."""
        if mode not in ("lookup_id", "symbol", "homology", "overlap_region"):
            raise ValueError("mode must be one of: lookup_id, symbol, homology, overlap_region")
        sp = (species or "homo_sapiens").strip().lower()
        if not RE_SPECIES.match(sp):
            raise ValueError("species must be lowercase Ensembl species name (e.g. homo_sapiens, danio_rerio)")

        if mode == "lookup_id":
            eid = validate_safe_id(query, "ensembl_id")
            data = self._get_json("ensembl", f"/lookup/id/{eid}", params={"expand": 1})
            return self._format_ensembl_lookup(data, mode="lookup_id")

        if mode == "symbol":
            sym = validate_safe_id(query, "symbol")
            data = self._get_json("ensembl", f"/lookup/symbol/{sp}/{sym}", params={"expand": 1})
            return self._format_ensembl_lookup(data, mode="symbol") if isinstance(data, dict) and data.get("id") else sanitize_obj(data)

        if mode == "homology":
            eid = validate_safe_id(query, "ensembl_id")
            data = self._get_json("ensembl", f"/homology/id/{sp}/{eid}", params={"sequence": "none"})
            raw = ((data.get("data") or [{}])[0]).get("homologies") or []
            homs = []
            for h in raw[:30]:
                tgt = h.get("target") or {}
                homs.append({
                    "type": h.get("type"),
                    "taxonomy_level": sanitize_text(h.get("taxonomy_level"), 80),
                    "dn_ds": h.get("dn_ds"),
                    "target_species": sanitize_text(tgt.get("species"), 80),
                    "target_id": tgt.get("id"),
                    "target_protein_id": tgt.get("protein_id"),
                    "perc_id": tgt.get("perc_id"),
                    "perc_pos": tgt.get("perc_pos"),
                })
            return {"mode": "homology", "id": eid, "total_homologies": len(raw), "returned": len(homs), "homologies": homs}

        # overlap_region e.g. "7:140424943-140624564"
        reg = sanitize_query_str(query, "region", 60)
        if not re.match(r"^[A-Za-z0-9._-]+:\d+-\d+$", reg):
            raise ValueError("region must match 'chrom:start-end', e.g. '17:7668421-7687490'")
        rows = self._get_json("ensembl", f"/overlap/region/{sp}/{reg}", params={"feature": "gene"})
        return {
            "mode": "overlap_region",
            "species": sp,
            "region": reg,
            "returned": len(rows[:30]) if isinstance(rows, list) else 0,
            "genes": sanitize_obj(rows[:30], max_str=200, max_list=30),
        }

    def _format_ensembl_lookup(self, data: dict[str, Any], mode: str) -> dict[str, Any]:
        transcripts = []
        for t in (data.get("Transcript") or [])[:15]:
            exons = t.get("Exon") or []
            transcripts.append({
                "id": t.get("id"),
                "biotype": sanitize_text(t.get("biotype"), 60),
                "is_canonical": t.get("is_canonical"),
                "start": t.get("start"),
                "end": t.get("end"),
                "length": t.get("length"),
                "exon_count": len(exons),
                "exon_lengths": [int(e["end"]) - int(e["start"]) + 1 for e in exons[:30] if "start" in e and "end" in e],
                "translation_id": (t.get("Translation") or {}).get("id"),
                "translation_length_aa": (t.get("Translation") or {}).get("length"),
            })
        return sanitize_obj({
            "mode": mode,
            "id": data.get("id"),
            "display_name": data.get("display_name"),
            "species": data.get("species"),
            "biotype": data.get("biotype"),
            "seq_region_name": data.get("seq_region_name"),
            "start": data.get("start"),
            "end": data.get("end"),
            "strand": data.get("strand"),
            "description": data.get("description"),
            "transcript_count": len(data.get("Transcript") or []),
            "transcripts": transcripts,
        }, max_str=260, max_list=30)

    def search_logan_run(
        self,
        sra_accession: str,
        query_protein: Optional[str] = None,
        assembly_type: str = "contigs",
        max_hits: int = 20,
        evalue: float = 1e-3,
    ) -> dict[str, Any]:
        """Stream assembled SRA contigs/unitigs directly from Logan AWS Open Data (s3://logan-pub) and optionally run 6-frame translated MMseqs2 search."""
        acc = (sra_accession or "").strip().upper()
        if not RE_SRA_ACC.match(acc):
            raise ValueError("sra_accession must be a valid SRA run accession (e.g. SRR19140257, ERR6338398, DRR111831).")
        if assembly_type not in ("contigs", "unitigs"):
            raise ValueError("assembly_type must be 'contigs' or 'unitigs'")
        max_hits = max(1, min(50, int(max_hits)))
        evalue = max(1e-300, min(10.0, float(evalue)))

        aa = validate_aa_sequence(query_protein) if query_protein else None
        prefix = "c" if assembly_type == "contigs" else "u"
        rel_path = f"/{prefix}/{acc}/{acc}.{assembly_type}.fa.zst"
        self._throttle("logan")
        base, _ = UPSTREAM_HOSTS["logan"]
        url = base + rel_path

        if not self._heavy_sem.acquire(timeout=self._heavy_timeout_s):
            raise TimeoutError("Server busy: heavy search concurrency queue timed out; retry shortly.")
        work = Path(tempfile.mkdtemp(prefix="logan_", dir=self._tmp_dir))
        try:
            if shutil.disk_usage(str(self._tmp_dir)).free < MIN_LOGAN_FREE_BYTES:
                raise RuntimeError("Insufficient free temporary disk space for Logan contig processing.")
            zst_path = work / f"{acc}.fa.zst"
            fa_path = work / f"{acc}.fa"

            # HEAD check size first
            with httpx.Client(timeout=30.0, follow_redirects=False, headers={"User-Agent": self._ua}) as client:
                try:
                    hr = client.head(url)
                    if hr.status_code == 404:
                        return {"found": False, "sra_accession": acc, "error": f"No Logan {assembly_type} found for {acc}."}
                    if hr.status_code >= 400:
                        raise RuntimeError(f"Upstream logan returned HTTP {hr.status_code}.")
                    cl = int(hr.headers.get("content-length", "0") or 0)
                    if cl > MAX_LOGAN_ZST_BYTES:
                        return {
                            "found": True,
                            "sra_accession": acc,
                            "error": f"Logan {assembly_type} archive for {acc} is {cl/1e6:.1f} MB compressed (exceeds {MAX_LOGAN_ZST_BYTES/1e6:.0f} MB on-demand safety cap).",
                            "compressed_bytes": cl,
                        }
                    with client.stream("GET", url, timeout=90.0) as sr:
                        if sr.status_code >= 400:
                            raise RuntimeError(f"Upstream logan returned HTTP {sr.status_code}.")
                        dl = 0
                        with zst_path.open("wb") as fout:
                            for chunk in sr.iter_bytes(chunk_size=1024 * 1024):
                                dl += len(chunk)
                                if dl > MAX_LOGAN_ZST_BYTES:
                                    raise RuntimeError("Logan download exceeded byte cap.")
                                fout.write(chunk)
                except httpx.HTTPError as exc:
                    raise RuntimeError(f"Upstream logan request failed ({type(exc).__name__}).") from None

            # Bounded streaming decompression (protects against zstd bombs / disk exhaustion)
            proc = subprocess.Popen(
                ["zstd", "-d", "-q", "-c", str(zst_path)],
                shell=False,
                env=self._env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            decomp_bytes = 0
            decomp_deadline = time.monotonic() + 90.0
            try:
                assert proc.stdout is not None
                with fa_path.open("wb") as fout:
                    while True:
                        if time.monotonic() > decomp_deadline:
                            proc.kill()
                            raise TimeoutError("Logan zstd decompression timed out.")
                        buf = proc.stdout.read(1024 * 1024)
                        if not buf:
                            break
                        decomp_bytes += len(buf)
                        if decomp_bytes > MAX_LOGAN_FASTA_BYTES:
                            proc.kill()
                            raise RuntimeError(
                                f"Logan decompressed archive exceeded {MAX_LOGAN_FASTA_BYTES // 1_000_000} MB safety cap."
                            )
                        fout.write(buf)
                rc = proc.wait(timeout=15)
                if rc != 0:
                    raise RuntimeError(f"zstd decompression failed (exit {rc}).")
            finally:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait(timeout=5)
                zst_path.unlink(missing_ok=True)

            if True:
                # Fast contig summary stats
                lengths = []
                top_contigs = []
                cur_id = None
                cur_len = 0
                with fa_path.open("r", encoding="utf-8", errors="replace") as f:
                    for line in f:
                        if line.startswith(">"):
                            if cur_id is not None:
                                lengths.append(cur_len)
                                if len(top_contigs) < 5 or cur_len > top_contigs[-1][0]:
                                    top_contigs.append((cur_len, cur_id))
                                    top_contigs.sort(reverse=True)
                                    top_contigs = top_contigs[:5]
                            cur_id = line[1:].strip().split()[0]
                            cur_len = 0
                        else:
                            cur_len += len(line.strip())
                    if cur_id is not None:
                        lengths.append(cur_len)
                        top_contigs.append((cur_len, cur_id))
                        top_contigs.sort(reverse=True)
                        top_contigs = top_contigs[:5]

                total_bp = sum(lengths)
                n50 = 0
                if lengths:
                    acc_bp = 0
                    for l in sorted(lengths, reverse=True):
                        acc_bp += l
                        if acc_bp >= total_bp / 2:
                            n50 = l
                            break

                out: dict[str, Any] = {
                    "found": True,
                    "sra_accession": acc,
                    "assembly_type": assembly_type,
                    "compressed_bytes": dl,
                    "contig_count": len(lengths),
                    "total_bp": total_bp,
                    "n50_bp": n50,
                    "longest_contigs": [{"contig_id": sanitize_text(cid, 80), "length_bp": clen} for clen, cid in top_contigs],
                }

                if aa is not None and lengths:
                    q_faa = work / "query.faa"
                    q_faa.write_text(f">query\n{aa}\n")
                    q_db = work / "q_db"
                    t_db = work / "t_db"
                    res_db = work / "res_db"
                    mm_tmp = work / "mm_tmp"
                    mm_tmp.mkdir()
                    out_tsv = work / "hits.tsv"

                    # 6-frame translated MMseqs2 search: protein query vs nucleotide contigs!
                    subprocess.run(["mmseqs", "createdb", str(q_faa), str(q_db), "-v", "0"], shell=False, env=self._env, timeout=30, check=True)
                    subprocess.run(["mmseqs", "createdb", str(fa_path), str(t_db), "--dbtype", "2", "-v", "0"], shell=False, env=self._env, timeout=60, check=True)
                    subprocess.run([
                        "mmseqs", "search", str(q_db), str(t_db), str(res_db), str(mm_tmp),
                        "--search-type", "2", "--threads", str(self._threads),
                        "-e", str(evalue), "--max-seqs", str(max_hits * 2), "-v", "0",
                    ], shell=False, env=self._env, timeout=120, check=True)
                    subprocess.run([
                        "mmseqs", "convertalis", str(q_db), str(t_db), str(res_db), str(out_tsv),
                        "--format-output", "target,fident,alnlen,qstart,qend,tstart,tend,tlen,evalue,bits",
                        "--threads", str(self._threads), "-v", "0",
                    ], shell=False, env=self._env, timeout=60, check=True)

                    hits = []
                    hit_ids = set()
                    if out_tsv.exists():
                        with out_tsv.open() as f:
                            for line in f:
                                parts = line.rstrip("\n").split("\t")
                                if len(parts) < 10:
                                    continue
                                tid = sanitize_text(parts[0], 80)
                                ts, te = int(parts[5]), int(parts[6])
                                hits.append({
                                    "contig_id": tid,
                                    "fident": round(float(parts[1]), 4),
                                    "alnlen_aa": int(parts[2]),
                                    "qstart_aa": int(parts[3]),
                                    "qend_aa": int(parts[4]),
                                    "tstart_bp": min(ts, te),
                                    "tend_bp": max(ts, te),
                                    "strand": "+" if ts <= te else "-",
                                    "contig_len_bp": int(parts[7]),
                                    "evalue": float(parts[8]),
                                    "bits": float(parts[9]),
                                })
                                hit_ids.add(parts[0])
                                if len(hits) >= max_hits:
                                    break

                    # Attach DNA snippet (up to 4kb) for top 3 matched contigs
                    if hit_ids:
                        top3_ids = {h["contig_id"] for h in hits[:3]}
                        seqs = {}
                        cur = None
                        buf = []
                        with fa_path.open("r", encoding="utf-8", errors="replace") as f:
                            for line in f:
                                if line.startswith(">"):
                                    if cur in top3_ids:
                                        seqs[cur] = "".join(buf)
                                    cur = line[1:].strip().split()[0]
                                    buf = []
                                elif cur in top3_ids:
                                    buf.append(line.strip())
                            if cur in top3_ids:
                                seqs[cur] = "".join(buf)
                        for h in hits[:3]:
                            seq = seqs.get(h["contig_id"], "")
                            if seq:
                                s0 = max(0, h["tstart_bp"] - 500)
                                e0 = min(len(seq), h["tend_bp"] + 500)
                                h["dna_snippet"] = seq[s0:e0][:4000]

                    out["query_length_aa"] = len(aa)
                    out["hit_count"] = len(hits)
                    out["hits"] = hits

            return out
        finally:
            self._heavy_sem.release()
            shutil.rmtree(work, ignore_errors=True)

    def lookup_uniprot(self, query: str, mode: str = "auto", limit: int = 10) -> dict[str, Any]:
        limit = max(1, min(25, int(limit)))
        q = sanitize_query_str(query, "query", 180)
        if mode not in ("auto", "accession", "search"):
            raise ValueError("mode must be 'auto', 'accession', or 'search'")

        is_acc = mode == "accession" or (
            mode == "auto" and re.match(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$", q)
        )
        if is_acc:
            acc = validate_safe_id(q, "accession")
            data = self._get_json("uniprot", f"/uniprotkb/{acc}.json")
            comments = [
                {
                    "type": c.get("commentType"),
                    "text": sanitize_text((c.get("texts") or [{}])[0].get("value", ""), 300),
                }
                for c in (data.get("comments") or [])[:8]
                if c.get("commentType") in ("FUNCTION", "CATALYTIC ACTIVITY", "SUBCELLULAR LOCATION", "SIMILARITY", "PATHWAY")
            ]
            xrefs = [
                {"db": x.get("database"), "id": x.get("id")}
                for x in (data.get("uniProtKBCrossReferences") or [])
                if x.get("database") in ("Pfam", "InterPro", "PDB", "AlphaFoldDB", "RefSeq", "EMBL")
            ][:30]
            return {
                "mode": "accession",
                "accession": data.get("primaryAccession"),
                "entry_type": sanitize_text(data.get("entryType"), 80),
                "uniprot_id": sanitize_text(data.get("uniProtkbId"), 80),
                "organism": sanitize_text((data.get("organism") or {}).get("scientificName"), 140),
                "protein_name": sanitize_text(
                    (((data.get("proteinDescription") or {}).get("recommendedName") or {}).get("fullName") or {}).get("value")
                    or ((((data.get("proteinDescription") or {}).get("submissionNames") or [{}])[0]).get("fullName") or {}).get("value"),
                    220,
                ),
                "gene_names": [sanitize_text((g.get("geneName") or {}).get("value"), 40) for g in (data.get("genes") or [])[:5]],
                "length_aa": (data.get("sequence") or {}).get("length"),
                "sequence": (data.get("sequence") or {}).get("value", "")[:4000],
                "annotations": comments,
                "cross_references": sanitize_obj(xrefs, max_str=80, max_list=30),
            }

        data = self._get_json(
            "uniprot",
            "/uniprotkb/search",
            params={
                "query": q,
                "format": "json",
                "size": limit,
                "fields": "accession,id,protein_name,gene_names,organism_name,length,reviewed,xref_pfam,xref_pdb",
            },
        )
        results = []
        for item in (data.get("results") or [])[:limit]:
            results.append({
                "accession": item.get("primaryAccession"),
                "uniprot_id": sanitize_text(item.get("uniProtkbId"), 60),
                "entry_type": sanitize_text(item.get("entryType"), 60),
                "organism": sanitize_text((item.get("organism") or {}).get("scientificName"), 120),
                "protein_name": sanitize_text(
                    (((item.get("proteinDescription") or {}).get("recommendedName") or {}).get("fullName") or {}).get("value")
                    or ((((item.get("proteinDescription") or {}).get("submissionNames") or [{}])[0]).get("fullName") or {}).get("value"),
                    180,
                ),
                "length_aa": (item.get("sequence") or {}).get("length"),
            })
        return {"mode": "search", "returned": len(results), "results": results}

    def lookup_interpro(self, accession: str, source_db: str = "auto") -> dict[str, Any]:
        acc = validate_safe_id(accession, "accession").upper()
        if source_db == "auto":
            if acc.startswith("PF"):
                source_db = "pfam"
            elif acc.startswith("IPR"):
                source_db = "interpro"
            else:
                raise ValueError("Specify source_db ('interpro', 'pfam', 'cathgene3d', 'panther', 'cdd') for non-PF/IPR accessions.")
        if source_db not in ("interpro", "pfam", "cathgene3d", "panther", "cdd", "ssf", "smart", "hamap", "prosite"):
            raise ValueError("Unsupported InterPro source_db.")
        data = self._get_json("interpro", f"/entry/{source_db}/{acc}", params={"format": "json"})
        meta = data.get("metadata") or {}
        return sanitize_obj({
            "accession": meta.get("accession"),
            "source_database": meta.get("source_database"),
            "type": meta.get("type"),
            "name": meta.get("name"),
            "integrated_in": meta.get("integrated"),
            "member_databases": meta.get("member_databases"),
            "go_terms": meta.get("go_terms"),
            "description": meta.get("description"),
            "counters": meta.get("counters"),
        }, max_str=400, max_list=25)

    def search_ena_sra(self, query: str, result_type: str = "read_run", limit: int = 20) -> dict[str, Any]:
        if result_type not in ("read_run", "sample", "study", "assembly"):
            raise ValueError("result_type must be one of: read_run, sample, study, assembly")
        limit = max(1, min(50, int(limit)))
        q = sanitize_query_str(query, "query", 200)
        if "=" not in q and " " not in q:
            if '"' in q:
                raise ValueError("Bare ENA query tokens must not contain quotes.")
            if q.startswith(("PRJ", "ERP", "SRP", "DRP")):
                q = f'study_accession="{q}"'
            elif q.startswith(("SRR", "ERR", "DRR")):
                q = f'run_accession="{q}"'
            elif q.startswith(("SAM", "ERS", "SRS", "DRS")):
                q = f'sample_accession="{q}"'
            elif q.startswith(("GCA_", "GCF_")):
                q = f'accession="{q}"'
            else:
                q = f'tax_name("{q}")'

        fields_map = {
            "read_run": "run_accession,experiment_accession,sample_accession,study_accession,scientific_name,library_strategy,library_source,instrument_platform,read_count,base_count,sample_title,sample_description,tissue_type,isolation_source,first_public",
            "sample": "sample_accession,secondary_sample_accession,scientific_name,tax_id,sample_title,description,tissue_type,isolation_source,collection_date,country,first_public",
            "study": "study_accession,secondary_study_accession,study_title,study_description,center_name,first_public",
            "assembly": "accession,scientific_name,tax_id,assembly_level,base_count,genome_representation,study_accession,first_public",
        }
        rows = self._get_json(
            "ena",
            "/search",
            params={"result": result_type, "query": q, "fields": fields_map[result_type], "format": "json", "limit": limit},
        )
        return {
            "result_type": result_type,
            "query_used": q,
            "returned": len(rows) if isinstance(rows, list) else 0,
            "records": sanitize_obj(rows, max_str=240, max_list=limit),
        }

    def lookup_ncbi(self, db: str, query: str, limit: int = 10) -> dict[str, Any]:
        if db not in ("bioproject", "biosample", "assembly", "nuccore", "gds", "pubmed"):
            raise ValueError("db must be one of: bioproject, biosample, assembly, nuccore, gds, pubmed")
        limit = max(1, min(25, int(limit)))
        q = sanitize_query_str(query, "query", 200)
        base_params: dict[str, Any] = {"db": db, "term": q, "retmax": limit, "retmode": "json"}
        if self._ncbi_key:
            base_params["api_key"] = self._ncbi_key
        es = self._get_json("ncbi", "/esearch.fcgi", params=base_params)
        sr = es.get("esearchresult") or {}
        ids = (sr.get("idlist") or [])[:limit]
        if not ids:
            return {"db": db, "total_count": int(sr.get("count", 0)), "returned": 0, "records": []}
        sum_params: dict[str, Any] = {"db": db, "id": ",".join(ids), "retmode": "json"}
        if self._ncbi_key:
            sum_params["api_key"] = self._ncbi_key
        sm = self._get_json("ncbi", "/esummary.fcgi", params=sum_params)
        res = sm.get("result") or {}
        recs = [res[i] for i in ids if i in res]
        return {
            "db": db,
            "total_count": int(sr.get("count", 0)),
            "returned": len(recs),
            "records": sanitize_obj(recs, max_str=260, max_list=limit),
        }

    def search_mgnify(self, endpoint: str = "studies", search: Optional[str] = None, biome: Optional[str] = None, limit: int = 10) -> dict[str, Any]:
        if endpoint not in ("studies", "biomes", "samples", "genomes"):
            raise ValueError("endpoint must be one of: studies, biomes, samples, genomes")
        limit = max(1, min(25, int(limit)))
        params: dict[str, Any] = {"page_size": limit}
        if search:
            params["search"] = sanitize_query_str(search, "search", 140)
        if biome:
            params["lineage"] = sanitize_query_str(biome, "biome", 140)
        data = self._get_json("mgnify", f"/{endpoint}", params=params)
        items = []
        for row in (data.get("data") or [])[:limit]:
            items.append({
                "id": row.get("id"),
                "type": row.get("type"),
                "attributes": sanitize_obj(row.get("attributes") or {}, max_str=240, max_list=15),
            })
        return {
            "endpoint": endpoint,
            "total_count": ((data.get("meta") or {}).get("pagination") or {}).get("count"),
            "returned": len(items),
            "records": items,
        }

    def search_pride(self, keyword: str, limit: int = 10) -> dict[str, Any]:
        limit = max(1, min(25, int(limit)))
        kw = sanitize_query_str(keyword, "keyword", 140)
        if re.match(r"^PXD\d{6,}$", kw.upper()):
            acc = kw.upper()
            proj = self._get_json("pride", f"/projects/{acc}")
            return {"mode": "accession", "returned": 1, "projects": [sanitize_obj(proj, max_str=280, max_list=15)]}
        rows = self._get_json("pride", "/projects", params={"keyword": kw, "pageSize": limit})
        projects = []
        for p in (rows if isinstance(rows, list) else [])[:limit]:
            projects.append({
                "accession": p.get("accession"),
                "title": sanitize_text(p.get("title"), 220),
                "project_description": sanitize_text(p.get("projectDescription"), 300),
                "organisms": sanitize_obj(p.get("organisms"), max_str=80, max_list=10),
                "instruments": sanitize_obj(p.get("instruments"), max_str=80, max_list=5),
                "publication_date": p.get("publicationDate"),
                "keywords": sanitize_obj(p.get("keywords"), max_str=60, max_list=10),
            })
        return {"mode": "search", "returned": len(projects), "projects": projects}

    def search_literature(self, query: str, limit: int = 10, preprints_only: bool = False) -> dict[str, Any]:
        limit = max(1, min(25, int(limit)))
        q = sanitize_query_str(query, "query", 200)
        if preprints_only:
            q = f"({q}) AND SRC:PPR"
        data = self._get_json(
            "europepmc",
            "/search",
            params={"query": q, "format": "json", "resultType": "core", "pageSize": limit},
            timeout=25.0,
        )
        res_list = ((data.get("resultList") or {}).get("result") or [])[:limit]
        papers = []
        for r in res_list:
            is_oa = str(r.get("isOpenAccess") or "").upper() == "Y"
            paper: dict[str, Any] = {
                "id": r.get("id"),
                "source": r.get("source"),
                "pmid": r.get("pmid"),
                "pmcid": r.get("pmcid"),
                "doi": r.get("doi"),
                "title": sanitize_text(r.get("title"), 260),
                "authors": sanitize_text(r.get("authorString"), 180),
                "journal": sanitize_text((r.get("journalInfo") or {}).get("journal", {}).get("title") or r.get("bookOrReportDetails", {}).get("publisher"), 120),
                "pub_year": r.get("pubYear"),
                "first_publication_date": r.get("firstPublicationDate"),
                "abstract": sanitize_text(r.get("abstractText"), 500) if is_oa else None,
                "is_open_access": r.get("isOpenAccess"),
            }
            if not is_oa:
                paper["abstract_omitted"] = "non_open_access_metadata_only"
            papers.append(paper)
        return {"hit_count": int(data.get("hitCount", 0)), "returned": len(papers), "papers": papers}

    # =========================================================================
    # TIER 2: SHAREALIKE (CC BY-SA 4.0) & CUSTOM TERMS (JGI) -> NEVER CACHED!
    # =========================================================================

    def proxy_gtdb(self, query: str, mode: str = "search", limit: int = 15) -> dict[str, Any]:
        if mode not in ("search", "genome_history"):
            raise ValueError("mode must be 'search' or 'genome_history'")
        limit = max(1, min(50, int(limit)))
        q = sanitize_query_str(query, "query", 120)
        if mode == "genome_history":
            gid = validate_safe_id(q, "genome_id")
            rows = self._get_json("gtdb", f"/genome/{gid}/taxon-history")
            return {"mode": "genome_history", "genome_id": gid, "history": sanitize_obj(rows, max_str=160, max_list=20)}
        data = self._get_json("gtdb", "/search/gtdb", params={"search": q, "page": 1, "itemsPerPage": limit})
        rows = data.get("rows") or []
        return {"mode": "search", "total_rows": data.get("totalRows"), "returned": len(rows[:limit]), "rows": sanitize_obj(rows[:limit], max_str=200, max_list=limit)}

    def proxy_foldseek_remote(
        self,
        query: str,
        databases: list[str] | None = None,
        mode: str = "3diaa",
        max_hits: int = 20,
    ) -> dict[str, Any]:
        allowed_dbs = {"mgnify_esm30", "afdb50", "afdb_swissprot", "afdb_proteome", "bfvd_v3", "cath50", "pdb100", "bfmd", "gmgcl_id"}
        dbs = databases or ["mgnify_esm30", "afdb50"]
        if not isinstance(dbs, list) or not dbs or len(dbs) > 4:
            raise ValueError("databases must be a list of 1..4 database names.")
        for d in dbs:
            if d not in allowed_dbs:
                raise ValueError(f"Unsupported database '{d}'. Allowed: {sorted(allowed_dbs)}")
        if mode not in ("3diaa", "tmalign"):
            raise ValueError("mode must be '3diaa' or 'tmalign'")
        max_hits = max(1, min(50, int(max_hits)))

        q_raw = (query or "").strip()
        if "ATOM  " in q_raw:
            payload_q = sanitize_pdb_text(q_raw)
        elif re.match(r"^[0-9][A-Za-z0-9]{3}$", q_raw):
            pdb_id = q_raw.upper()
            payload_q = sanitize_pdb_text(self._get_text("rcsb", f"/download/{pdb_id}.pdb"))
        elif re.match(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$", q_raw.upper()):
            acc = q_raw.upper()
            arr = self._get_json("alphafold", f"/api/prediction/{acc}")
            pdb_url = arr[0]["pdbUrl"] if isinstance(arr, list) and arr and isinstance(arr[0], dict) else ""
            af_prefix = "https://alphafold.ebi.ac.uk/files/"
            if not isinstance(pdb_url, str) or not pdb_url.startswith(af_prefix):
                raise ValueError(f"No AlphaFold PDB file available for {acc}")
            af_rel_file = validate_safe_id(pdb_url[len(af_prefix):], "alphafold_pdb_filename")
            payload_q = sanitize_pdb_text(self._get_text("alphafold", f"/files/{af_rel_file}"))
        else:
            raise ValueError("proxy_foldseek_remote requires raw PDB text (ATOM lines), a 4-char PDB ID (e.g. 1CRN), or a UniProt accession (e.g. P0A799). For raw AA sequences, use local search_structure (ProstT5).")

        self._throttle("foldseek_remote")
        base, _ = UPSTREAM_HOSTS["foldseek_remote"]
        with httpx.Client(timeout=30.0, follow_redirects=False, headers={"User-Agent": self._ua}) as client:
            raw_t = self._stream_bytes(
                client,
                "POST",
                f"{base}/ticket",
                host_key="foldseek_remote",
                max_bytes=MAX_RESP_BYTES,
                data={"q": payload_q, "mode": mode, "database[]": dbs},
            )
            ticket = json.loads(raw_t.decode("utf-8", errors="replace"))
            tid = validate_safe_id(str(ticket.get("id", "")), "ticket_id")

            status = ticket.get("status", "")
            deadline = time.monotonic() + 60.0
            while status in ("PENDING", "RUNNING", ""):
                if time.monotonic() > deadline:
                    raise TimeoutError(f"Remote Foldseek ticket {tid} still {status} after 60s.")
                time.sleep(2.0)
                self._throttle("foldseek_remote")
                raw_st = self._stream_bytes(
                    client,
                    "GET",
                    f"{base}/ticket/{tid}",
                    host_key="foldseek_remote",
                    max_bytes=MAX_RESP_BYTES,
                )
                status = json.loads(raw_st.decode("utf-8", errors="replace")).get("status", "")
            if status != "COMPLETE":
                raise RuntimeError(f"Remote Foldseek ticket {tid} ended with status={status}")

            self._throttle("foldseek_remote")
            raw_res = self._stream_bytes(
                client,
                "GET",
                f"{base}/result/{tid}/0",
                host_key="foldseek_remote",
                max_bytes=MAX_RESP_BYTES * 3,
            )
            data = json.loads(raw_res.decode("utf-8", errors="replace"))

        merged = []
        for block in (data.get("results") or []):
            db_name = sanitize_text(block.get("db"), 60)
            for aln_group in (block.get("alignments") or []):
                for hit in (aln_group if isinstance(aln_group, list) else []):
                    merged.append({
                        "db": db_name,
                        "target": sanitize_text(hit.get("target"), 120),
                        "seq_id": hit.get("seqId"),
                        "aln_length": hit.get("alnLength"),
                        "evalue": hit.get("eval"),
                        "score": hit.get("score"),
                        "prob": hit.get("prob"),
                        "q_start": hit.get("qStartPos"),
                        "q_end": hit.get("qEndPos"),
                        "t_start": hit.get("dbStartPos"),
                        "t_end": hit.get("dbEndPos"),
                        "tax_name": sanitize_text(hit.get("taxName"), 120),
                    })
        merged.sort(key=lambda x: (-(x.get("score") or 0), x.get("evalue") or 1.0))
        return {"ticket_id": tid, "searched_dbs": dbs, "hit_count": len(merged[:max_hits]), "hits": merged[:max_hits]}

    def proxy_spire(self, query: str = "", limit: int = 10) -> dict[str, Any]:
        limit = max(1, min(25, int(limit)))
        params: dict[str, Any] = {"limit": limit, "offset": 0}
        if query.strip():
            params["search"] = sanitize_query_str(query, "query", 120)
        data = self._get_json("spire", "/studies", params=params)
        studies = (data.get("studies") or [])[:limit]
        return {"returned": len(studies), "studies": sanitize_obj(studies, max_str=220, max_list=limit)}

    def proxy_jgi_portal(self, query: str, limit: int = 10) -> dict[str, Any]:
        limit = max(1, min(25, int(limit)))
        q = sanitize_query_str(query, "query", 140)
        headers = {}
        if self._jgi_token:
            headers["Authorization"] = f"Bearer {self._jgi_token}"
        data = self._get_json(
            "jgi",
            "/search/",
            params={"q": q, "a": "false", "h": "false", "p": 1, "x": limit, "api_version": 2},
            timeout=25.0,
            extra_headers=headers,
        )
        orgs = (data.get("organisms") or [])[:limit]
        summary = []
        for o in orgs:
            summary.append({
                "id": o.get("id"),
                "name": sanitize_text(o.get("name"), 180),
                "portal": sanitize_text((o.get("top_hit") or {}).get("portal_display_location"), 80),
                "file_count": o.get("file_count"),
                "ncbi_taxon_id": (o.get("top_hit") or {}).get("metadata", {}).get("ncbi_taxon_id"),
            })
        return {"total_hits": data.get("hits_total"), "returned": len(summary), "organisms": summary}

    # =========================================================================
    # PERMISSIVE LIVE FALLBACKS FOR TIER 0 TOOLS (ZERO-DOWNLOAD PROXY MODE)
    # =========================================================================

    @staticmethod
    def _parse_single_fasta(raw_text: str) -> tuple[str, str]:
        header = ""
        seq_parts: list[str] = []
        for line in (raw_text or "").splitlines():
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if header:
                    break
                header = s[1:].strip()
            else:
                seq_parts.append(s)
        return header, "".join(seq_parts).upper()

    @staticmethod
    def _parse_ncbi_feature_table(ft_text: str, window_start: int = 1) -> list[dict[str, Any]]:
        """Parse NCBI 5-column feature table (rettype=ft) into CDS records."""
        genes: list[dict[str, Any]] = []
        cur: Optional[dict[str, Any]] = None

        def _clean_coord(val: str) -> Optional[int]:
            c = val.strip().lstrip("<>")
            return int(c) if c.isdigit() else None

        def _flush() -> None:
            nonlocal cur
            if cur is not None:
                s_pos = cur["start_pos"]
                e_pos = cur["end_pos"]
                cur["length_aa"] = max(0, (e_pos - s_pos + 1) // 3 - 1)
                genes.append(cur)
                cur = None

        for raw_line in (ft_text or "").splitlines():
            if not raw_line or raw_line.startswith(">Feature"):
                continue
            cols = raw_line.split("\t")
            if len(cols) >= 3 and cols[0].strip() and cols[1].strip():
                _flush()
                ftype = cols[2].strip()
                if ftype == "CDS":
                    c1 = _clean_coord(cols[0])
                    c2 = _clean_coord(cols[1])
                    if c1 is not None and c2 is not None:
                        strand = "+" if c1 <= c2 else "-"
                        lo, hi = (c1, c2) if c1 <= c2 else (c2, c1)
                        cur = {
                            "protein_id": "",
                            "gene_index": len(genes),
                            "start_pos": window_start + lo - 1,
                            "end_pos": window_start + hi - 1,
                            "strand": strand,
                            "length_aa": 0,
                            "product": "",
                            "locus_tag": "",
                        }
            elif cur is not None and len(cols) >= 5:
                key = cols[3].strip()
                val = cols[4].strip()
                if key == "protein_id" and not cur["protein_id"]:
                    parts = [p for p in val.split("|") if p]
                    cur["protein_id"] = sanitize_text(parts[-1] if parts else val, 80)
                elif key == "product" and not cur["product"]:
                    cur["product"] = sanitize_text(val, 200)
                elif key == "locus_tag" and not cur["locus_tag"]:
                    cur["locus_tag"] = sanitize_text(val, 60)
        _flush()
        genes.sort(key=lambda g: (g["start_pos"], g["end_pos"]))
        for idx, g in enumerate(genes):
            g["gene_index"] = idx
        return genes[:200]

    def proxy_get_protein_details(self, protein_id: str, include_cds: bool = False) -> dict[str, Any]:
        """Zero-download permissive fallback for get_protein_details via UniProtKB or NCBI Entrez efetch."""
        ident = validate_safe_id(protein_id, "protein_id")
        if ident.startswith("MGP"):
            return {
                "found": False,
                "error": (
                    f"Internal openmgdb ID '{ident}' requires the local Core snapshot "
                    "(pull with `scripts/pull_from_r2.py --profile lite` or `--profile full`). "
                    "In proxy mode, pass a UniProt or RefSeq accession (e.g. P0A799, NP_414542.1)."
                ),
            }

        if RE_UNIPROT_ACC.match(ident.upper()):
            u = self.lookup_uniprot(ident.upper(), mode="accession")
            pfam_hits = [
                {"pfam_acc": x["id"], "pfam_name": x["id"]}
                for x in (u.get("cross_references") or [])
                if x.get("db") == "Pfam" and x.get("id")
            ]
            return {
                "found": True,
                "protein_id": u.get("accession") or ident.upper(),
                "uniprot_id": u.get("uniprot_id"),
                "product": u.get("protein_name") or "",
                "organism_name": u.get("organism") or "",
                "gene_names": u.get("gene_names") or [],
                "length_aa": u.get("length_aa") or len(u.get("sequence") or ""),
                "aa_seq": u.get("sequence") or "",
                "has_pfam": bool(pfam_hits),
                "pfam_summary": "; ".join(p["pfam_acc"] for p in pfam_hits[:10]),
                "pfam_hits": pfam_hits,
                "annotations": u.get("annotations") or [],
                "cross_references": u.get("cross_references") or [],
                "has_cds": False,
                "fallback_backend": "uniprot",
            }

        params: dict[str, Any] = {"db": "protein", "id": ident, "rettype": "fasta", "retmode": "text"}
        if self._ncbi_key:
            params["api_key"] = self._ncbi_key
        raw = self._get_text("ncbi", "/efetch.fcgi", params=params, timeout=25.0)
        hdr, seq = self._parse_single_fasta(raw)
        if not hdr or not seq:
            return {"found": False, "error": f"Protein '{ident}' not found in NCBI protein archive."}
        acc_token = hdr.split()[0]
        rest = hdr[len(acc_token):].strip()
        organism = ""
        m_org = re.search(r"\[([^\]]+)\]\s*$", rest)
        if m_org:
            organism = sanitize_text(m_org.group(1), 160)
            rest = rest[:m_org.start()].strip()
        return {
            "found": True,
            "protein_id": sanitize_text(acc_token, 80),
            "refseq_acc": sanitize_text(acc_token, 80),
            "product": sanitize_text(rest, 240),
            "organism_name": organism,
            "length_aa": len(seq),
            "aa_seq": seq[:25000],
            "has_cds": False,
            "fallback_backend": "ncbi_efetch",
        }

    def proxy_get_contig_dna(
        self,
        contig_id: str,
        start: int = 1,
        end: int = 64000,
        include_genes: bool = True,
    ) -> dict[str, Any]:
        """Zero-download permissive fallback for get_contig_dna via NCBI nuccore efetch (U.S. Gov PD)."""
        cid = validate_safe_id(contig_id, "contig_id")
        s_pos = max(1, int(start))
        e_pos = int(end)
        if e_pos < s_pos:
            raise ValueError("end must be >= start")
        if e_pos - s_pos + 1 > 64000:
            e_pos = s_pos + 63999

        fa_params: dict[str, Any] = {
            "db": "nuccore", "id": cid, "seq_start": s_pos, "seq_stop": e_pos,
            "rettype": "fasta", "retmode": "text",
        }
        if self._ncbi_key:
            fa_params["api_key"] = self._ncbi_key
        raw_fa = self._get_text("ncbi", "/efetch.fcgi", params=fa_params, timeout=30.0)
        hdr, dna = self._parse_single_fasta(raw_fa)
        if not dna:
            return {"found": False, "error": f"Contig '{cid}' not found in NCBI nuccore."}
        gc = round((dna.count("G") + dna.count("C")) / len(dna), 4) if dna else 0.0

        genes: list[dict[str, Any]] = []
        if include_genes:
            ft_params: dict[str, Any] = {
                "db": "nuccore", "id": cid, "seq_start": s_pos, "seq_stop": e_pos,
                "rettype": "ft", "retmode": "text",
            }
            if self._ncbi_key:
                ft_params["api_key"] = self._ncbi_key
            try:
                raw_ft = self._get_text("ncbi", "/efetch.fcgi", params=ft_params, timeout=30.0)
                genes = self._parse_ncbi_feature_table(raw_ft, window_start=s_pos)
            except Exception:
                genes = []

        return {
            "found": True,
            "contig_id": cid,
            "description": sanitize_text(hdr, 240),
            "window_start": s_pos,
            "window_end": s_pos + len(dna) - 1,
            "window_length_bp": len(dna),
            "window_gc": gc,
            "genes_in_window": genes,
            "dna_sequence": dna,
            "fallback_backend": "ncbi_efetch_nuccore",
        }

    def proxy_get_genomic_neighborhood(
        self,
        protein_id: str,
        window_genes: int = 10,
        include_dna: bool = False,
        dna_flank_bp: int = 0,
    ) -> dict[str, Any]:
        """Zero-download permissive fallback for get_genomic_neighborhood via NCBI IPG + nuccore efetch."""
        ident = validate_safe_id(protein_id, "protein_id")
        if ident.startswith("MGP"):
            return {
                "found": False,
                "error": (
                    f"Internal openmgdb ID '{ident}' requires the local Core snapshot "
                    "(pull with `scripts/pull_from_r2.py --profile lite`). "
                    "In proxy mode, pass a RefSeq/INSDC protein accession (e.g. NP_414542.1, WP_000000001.1)."
                ),
            }
        window_genes = max(1, min(30, int(window_genes)))
        dna_flank_bp = max(0, min(10000, int(dna_flank_bp)))

        ipg_params: dict[str, Any] = {"db": "protein", "id": ident, "rettype": "ipg", "retmode": "text"}
        if self._ncbi_key:
            ipg_params["api_key"] = self._ncbi_key
        raw_ipg = self._get_text("ncbi", "/efetch.fcgi", params=ipg_params, timeout=25.0)
        lines = [ln for ln in raw_ipg.splitlines() if ln.strip()]
        if len(lines) < 2:
            return {"found": False, "error": f"No genomic locus found in NCBI IPG for '{ident}'."}

        header_cols = [c.strip().lower() for c in lines[0].split("\t")]
        col_idx = {name: i for i, name in enumerate(header_cols)}
        best: Optional[dict[str, Any]] = None
        for ln in lines[1:50]:
            parts = ln.split("\t")
            nuc = parts[col_idx["nucleotide accession"]].strip() if "nucleotide accession" in col_idx and col_idx["nucleotide accession"] < len(parts) else ""
            st = parts[col_idx["start"]].strip() if "start" in col_idx and col_idx["start"] < len(parts) else ""
            sp = parts[col_idx["stop"]].strip() if "stop" in col_idx and col_idx["stop"] < len(parts) else ""
            if not nuc or not st.isdigit() or not sp.isdigit():
                continue
            src = parts[col_idx["source"]].strip() if "source" in col_idx and col_idx["source"] < len(parts) else ""
            cand = {
                "source": src,
                "contig_id": nuc,
                "start": int(st),
                "stop": int(sp),
                "strand": parts[col_idx["strand"]].strip() if "strand" in col_idx and col_idx["strand"] < len(parts) else "+",
                "organism": parts[col_idx["organism"]].strip() if "organism" in col_idx and col_idx["organism"] < len(parts) else "",
                "assembly": parts[col_idx["assembly"]].strip() if "assembly" in col_idx and col_idx["assembly"] < len(parts) else "",
            }
            if best is None or (src == "RefSeq" and best["source"] != "RefSeq"):
                best = cand
                if src == "RefSeq":
                    break

        if best is None:
            return {"found": False, "error": f"No coordinate-bearing locus found in NCBI IPG for '{ident}'."}

        span = min(30000, max(5000, window_genes * 1500) + dna_flank_bp)
        win_start = max(1, best["start"] - span)
        win_end = best["stop"] + span
        if win_end - win_start + 1 > 64000:
            mid = (best["start"] + best["stop"]) // 2
            win_start = max(1, mid - 32000)
            win_end = win_start + 63999

        contig_res = self.proxy_get_contig_dna(best["contig_id"], win_start, win_end, include_genes=True)
        if not contig_res.get("found"):
            return {"found": False, "error": f"Could not fetch locus contig '{best['contig_id']}' from NCBI."}

        all_genes = contig_res.get("genes_in_window") or []
        q_idx = next(
            (
                i for i, g in enumerate(all_genes)
                if g.get("protein_id") == ident
                or (g["start_pos"] <= best["stop"] and g["end_pos"] >= best["start"])
            ),
            len(all_genes) // 2 if all_genes else 0,
        )
        lo = max(0, q_idx - window_genes)
        hi = min(len(all_genes), q_idx + window_genes + 1)
        sliced = all_genes[lo:hi]
        neighbors = []
        prev_end: Optional[int] = None
        for idx, g in enumerate(sliced):
            s_pos, e_pos = int(g["start_pos"]), int(g["end_pos"])
            intergenic = (s_pos - prev_end - 1) if prev_end is not None else None
            prev_end = max(prev_end, e_pos) if prev_end is not None else e_pos
            neighbors.append({
                "is_query": (lo + idx) == q_idx,
                "protein_id": g.get("protein_id") or "",
                "gene_index": int(g["gene_index"]),
                "start_pos": s_pos,
                "end_pos": e_pos,
                "strand": g["strand"],
                "length_aa": int(g["length_aa"]),
                "intergenic_bp_from_prev": intergenic,
                "product": g.get("product") or "",
                "locus_tag": g.get("locus_tag") or "",
            })

        out: dict[str, Any] = {
            "found": True,
            "query_protein_id": ident,
            "contig": {
                "contig_id": best["contig_id"],
                "assembly_accession": sanitize_text(best["assembly"], 60),
                "description": contig_res.get("description") or "",
                "organism_name": sanitize_text(best["organism"], 180),
            },
            "neighbor_count": len(neighbors),
            "neighbors": neighbors,
            "fallback_backend": "ncbi_ipg_nuccore",
        }
        if include_dna:
            out["dna_window"] = {
                "start": contig_res["window_start"],
                "end": contig_res["window_end"],
                "length_bp": contig_res["window_length_bp"],
                "wraps_origin": False,
                "sequence": contig_res["dna_sequence"],
            }
        return out

    def proxy_get_protein_family(
        self,
        cluster_or_protein_id: str,
        max_members: int = 20,
        include_sequences: bool = False,
    ) -> dict[str, Any]:
        """Zero-download permissive fallback for get_protein_family via UniProt UniRef50 or InterPro."""
        ident = validate_safe_id(cluster_or_protein_id, "cluster_or_protein_id")
        max_members = max(1, min(50, int(max_members)))
        if ident.startswith(("MGC", "MGP")):
            return {
                "found": False,
                "error": (
                    f"Internal openmgdb ID '{ident}' requires the local Core snapshot "
                    "(pull with `scripts/pull_from_r2.py --profile lite`). "
                    "In proxy mode, pass a UniRef ID (e.g. UniRef50_P0A799), UniProt accession (P0A799), or Pfam/InterPro ID (PF00078)."
                ),
            }

        if ident.upper().startswith(("PF", "IPR")):
            ip = self.lookup_interpro(ident.upper())
            return {
                "found": True,
                "cluster_id": ip.get("accession") or ident.upper(),
                "name": ip.get("name"),
                "source_database": ip.get("source_database"),
                "description": ip.get("description"),
                "counters": ip.get("counters"),
                "go_terms": ip.get("go_terms"),
                "fallback_backend": "interpro",
            }

        if ident.startswith(("UniRef50_", "UniRef90_", "UniRef100_")):
            data = self._get_json("uniprot", f"/uniref/{ident}.json")
        elif RE_UNIPROT_ACC.match(ident.upper()):
            srch = self._get_json(
                "uniprot",
                "/uniref/search",
                params={"query": f"uniprot_id:{ident.upper()} AND identity:0.5", "format": "json", "size": 1},
            )
            hits = srch.get("results") or []
            if not hits:
                return {"found": False, "error": f"No UniRef50 cluster found for '{ident}'."}
            data = hits[0]
        else:
            return {
                "found": False,
                "error": "In proxy mode, pass a UniRef ID (UniRef50_*), UniProt accession, or Pfam/InterPro accession.",
            }

        rep = data.get("representativeMember") or {}
        raw_members = (data.get("members") or [])[:max_members]
        members = []
        if rep:
            rep_entry: dict[str, Any] = {
                "protein_id": sanitize_text(rep.get("memberId"), 80),
                "is_representative": True,
                "organism_name": sanitize_text(rep.get("organismName"), 160),
                "length_aa": rep.get("sequenceLength"),
                "product": sanitize_text(rep.get("proteinName"), 200),
            }
            if include_sequences and (rep.get("sequence") or {}).get("value"):
                rep_entry["aa_seq"] = (rep["sequence"]["value"])[:4000]
            members.append(rep_entry)
        for m in raw_members:
            mid = m.get("memberId")
            if rep and mid == rep.get("memberId"):
                continue
            members.append({
                "protein_id": sanitize_text(mid, 80),
                "is_representative": False,
                "organism_name": sanitize_text(m.get("organismName"), 160),
                "length_aa": m.get("sequenceLength"),
                "product": sanitize_text(m.get("proteinName"), 200),
            })
            if len(members) >= max_members:
                break

        return {
            "found": True,
            "cluster_id": sanitize_text(data.get("id"), 80),
            "name": sanitize_text(data.get("name"), 200),
            "rep_protein_id": sanitize_text(rep.get("memberId"), 80),
            "size": int(data.get("memberCount") or len(members)),
            "common_taxon": sanitize_text((data.get("commonTaxon") or {}).get("scientificName"), 140),
            "members_returned": len(members),
            "members": members,
            "fallback_backend": "uniprot_uniref",
        }

    def proxy_search_sequence(
        self,
        query: str,
        max_hits: int = 25,
        evalue: float = 1e-3,
    ) -> dict[str, Any]:
        """Zero-download permissive fallback for search_sequence via EMBL-EBI HMMER phmmer (UniProtKB)."""
        q_clean = (query or "").strip()
        resolved_from: Optional[str] = None
        if RE_UNIPROT_ACC.match(q_clean.upper()) or looks_like_protein_id(q_clean):
            det = self.proxy_get_protein_details(q_clean)
            if not det.get("found") or not det.get("aa_seq"):
                raise ValueError(det.get("error") or f"Could not resolve sequence for '{q_clean}'.")
            aa = det["aa_seq"]
            resolved_from = det.get("protein_id") or q_clean
        else:
            aa = validate_aa_sequence(q_clean)

        hm = self.search_hmmer_global(sequence=aa, database="uniprot", max_hits=max_hits)
        filtered = []
        for h in hm.get("hits") or []:
            ev = h.get("evalue")
            try:
                if ev is not None and float(ev) > float(evalue):
                    continue
            except (TypeError, ValueError):
                pass
            filtered.append(h)
        return {
            "query_length_aa": len(aa),
            "resolved_from": resolved_from,
            "database": "uniprot",
            "total_hits": hm.get("total_hits"),
            "hit_count": len(filtered),
            "hits": filtered,
            "fallback_backend": "ebi_hmmer",
        }

    def proxy_search_structure(
        self,
        query: str,
        target_db: str = "fast",
        max_hits: int = 25,
    ) -> dict[str, Any]:
        """Zero-download permissive fallback for search_structure via Foldseek Web (CC0 / CC BY 4.0 DBs only)."""
        db_map = {
            "fast": ["pdb100", "afdb_swissprot", "cath50"],
            "all": ["pdb100", "afdb_swissprot", "cath50", "bfvd_v3"],
            "pdb": ["pdb100"],
            "afdb_sp": ["afdb_swissprot"],
            "cath50": ["cath50"],
            "bfvd": ["bfvd_v3"],
        }
        dbs = db_map.get(target_db)
        if dbs is None:
            raise ValueError("target_db must be one of: fast, all, pdb, afdb_sp, cath50, bfvd")
        res = self.proxy_foldseek_remote(query=query, databases=dbs, mode="3diaa", max_hits=max_hits)
        return {
            "query_mode": "pdb_text" if "ATOM  " in (query or "") else "remote_structure_id",
            "searched_dbs": res.get("searched_dbs") or dbs,
            "hit_count": res.get("hit_count", 0),
            "hits": res.get("hits") or [],
            "ticket_id": res.get("ticket_id"),
            "fallback_backend": "foldseek_remote_permissive",
        }
