# open-mgdb

An open-source, license-tiered bioinformatics database and MCP server built for **fixed-budget, reproducible AI scientific discovery evaluations** and open-ended protein/genome exploration.

- **MIT-licensed software** (`LICENSE`)
- **100% permissive Core data snapshot** (`PD / CC0 / CC BY 4.0 / MIT / AFL-3.0`, zero `BY-SA` / `NC` / JGI taint; see [`ATTRIBUTION.md`](ATTRIBUTION.md))
- **23 MCP tools** spanning local RefSeq + EukProt v3 TCS (**7.23M proteins**, **5.0M clusters**, **263k `dN/dS`**, **4 local Foldseek 3D DBs + ProstT5**), live permissive billion-protein & petabase-SRA tools (**EMBL-EBI HMMER MGnify30/UniProtKB**, **NCBI QBLAST `nr`**, **Logan AWS Open Data + local 6-frame `MMseqs2`**, **Ensembl**, **ENA/SRA**, **PRIDE**, **Europe PMC**), and strictly uncached pass-through proxies for ShareAlike / custom-terms archives (**GTDB R232**, **remote Foldseek ESM Atlas / AFDB50**, **SPIRE**, **DOE JGI**).
- **Deterministic SQLite cache + telemetry + hard call/compute budgets + blind-eval redaction (`X-Eval-Blind: 1`) + strict eval mode gates (`X-Eval-Mode`)**.

---

## Architecture & License Tiers

| Tier | Tools | Data Licenses | Caching & R2 Core Policy |
|---|---|---|---|
| **Tier 0: Local Frozen Core** (8 tools) | `search_sequence`, `search_structure`, `get_genomic_neighborhood`, `get_protein_family`, `get_protein_details`, `get_contig_dna`, `explore_clusters`, `get_run_budget` | U.S. Gov PD (RefSeq) · CC0 (Pfam, PDB) · CC BY 4.0 (EukProt v3 TCS, AFDB/Swiss-Prot, CATH50, BFVD) · MIT / AFL-3.0 (ProstT5 / ProtT5) | **Cached in SQLite + mirrored in R2 Core** |
| **Tier 1: Permissive Live APIs** (11 tools) | `search_hmmer_global` (MGnify30 128.7M clusters / UniProtKB 245M), `search_ncbi_blast` (`nr`/RefSeq/SwissProt), `search_logan_run` (Logan S3 + 6-frame `MMseqs2`), `lookup_ensembl`, `lookup_uniprot`, `lookup_interpro`, `search_ena_sra`, `lookup_ncbi`, `search_mgnify`, `search_pride`, `search_literature` | PD · CC0 · CC BY 4.0 · Apache 2.0 · INSDC / NIH Open Data | **Cached in SQLite** (`cacheable=True`); not bundled in R2 Core |
| **Tier 2: ShareAlike / Custom Terms** (4 tools) | `proxy_gtdb` (GTDB R232), `proxy_foldseek_remote` (ESM Atlas `mgnify_esm30` / AFDB50 / BFMD / GMGCL), `proxy_spire`, `proxy_jgi_portal` | `CC BY-SA 4.0` · DOE JGI Data Policy | **Strict live pass-through (`cacheable=False` hard-enforced)** — never written to SQLite cache or R2 Core |

---

## Core Snapshot v0.3 (`open-mgdb-v0.3-676c3574c360`)

- **7,232,485 proteins** (`MMseqs2` prefilter-indexed) across **20,318 genomes/proteomes**:
  - **Viruses:** 19,637 RefSeq viral/phage genomes (717,771 proteins)
  - **Bacteria:** 350 diverse genera (1,224,755 proteins, including 100+ `>=2025` assemblies for temporal-holdout evals)
  - **Archaea:** 120 diverse genera (314,693 proteins)
  - **Eukaryota:** 211 species across the eukaryotic tree of life (4,975,266 proteins: 196 EukProt v3 TCS + 15 RefSeq protists)
- **5,000,437 clusters** (30% seq id, 80% coverage) · **38,922 Pfam-less dark-matter families (≥5 members)** · **28,996 cross-domain clusters** · **263,032 clusters with Nei-Gojobori `dN/dS`**
- **Local Foldseek + `ProstT5` 3D DBs:** `pdb`, `afdb_sp`, `cath50`, `bfvd` (`target_db="fast"` searches `pdb+afdb_sp+cath50`; `target_db="all"` adds `bfvd`)
- **Total Core footprint:** `56.71 GiB` (198 SHA256-verified files + 21 relative symlinks)

---

## Quickstart

### 1. Install external bioinformatics binaries & Python package
Requires `mmseqs2`, `foldseek`, `samtools`, `bgzip` (`htslib`), `zstd`, and Python `>=3.12`:

```bash
uv venv --python python3 .venv
uv pip install --python .venv/bin/python -e .
```

### 2. Pull a prebuilt Core snapshot from R2 (or build from scratch)
```bash
# Option A: Pull verified Core snapshot from the public Cloudflare R2 mirror (56.71 GiB)
# Preview first with --dry-run, then omit --dry-run to download & SHA256-verify:
.venv/bin/python scripts/pull_from_r2.py --dest . --dry-run
.venv/bin/python scripts/pull_from_r2.py --dest .
# Public mirror default: https://pub-2deaeb11c5a9496cb752ac28e57b2d1b.r2.dev (override with --base-url)

# Option B: Build from upstream NCBI RefSeq + EukProt v3 TCS + Pfam-A + Foldseek DBs
.venv/bin/python scripts/select_and_download.py
.venv/bin/python scripts/build_indexes.py
.venv/bin/python scripts/ingest_eukprot.py
```

### 3. Run the MCP + Telemetry Server
```bash
./scripts/start_server.sh                # Streamable HTTP on 127.0.0.1:8765/mcp
# Or over stdio:
.venv/bin/open-mgdb stdio
```

Connect remotely via SSH tunnel:
```bash
ssh -N -L 8765:127.0.0.1:8765 <your-host>
```

---

## Eval Harness Headers & Telemetry

Pass optional per-run HTTP headers to `/mcp`:

| Header | Values | Behavior |
|---|---|---|
| `X-Eval-Run-Id` | string | Unique run ID tracked in `db/telemetry.sqlite` |
| `X-Eval-Model` | string | Model identifier logged in every trace row |
| `X-Eval-Name` | string | Benchmark name |
| `X-Eval-Mode` | `local-only` \| `permissive-only` \| `full-coverage` | Enforces offline frozen core vs. permissive-only vs. full 3-tier coverage |
| `X-Eval-Blind` | `0` \| `1` | Redacts species/product/accessions/release dates, HMAC-anonymizes genome/contig IDs, and blocks external literature/organism-leaking APIs |
| `X-Eval-Budget-Calls` | integer (`0` = unlimited) | Hard call cap (`BUDGET_EXHAUSTED_CALLS`) |
| `X-Eval-Budget-Compute-Ms` | integer (`0` = unlimited) | Hard fair-compute cap — cache hits serve in ~1 ms while billing `original_backend_ms` deterministically |

### REST Telemetry & Admin Endpoints
- `GET /health` — DB version, counts, loaded structure DBs, tier summary
- `GET /stats` — global cache hit rate, call totals, recent eval runs
- `POST /runs` — pre-register an eval run with fixed budgets
- `GET /runs/{run_id}` — per-tool telemetry breakdown and remaining budget
- `GET /runs/{run_id}/export.jsonl` — complete tool-call audit trace for automated scoring
- `GET /cache/stats` — cache entries & hit rates by tool

### Security & Prompt-Injection Hardening
- Loopback-only default bind (`127.0.0.1:8765`) + optional `OPEN_MGDB_API_KEY` Bearer auth.
- Zero `shell=True` subprocess calls; strict regex allowlists on IDs, sequences, and SRA accessions; parameterized DuckDB/SQLite queries; PDB coordinate-only filtering (`ATOM`/`HETATM`).
- Hardcoded SSRF-proof upstream allowlist + polite per-host rate limiters + recursive sanitization of untrusted upstream biological metadata fields.

---

## License & Attribution
- Software: **MIT License** ([`LICENSE`](LICENSE))
- Core snapshot datasets & citations: [`ATTRIBUTION.md`](ATTRIBUTION.md)
- Verbatim bundled third-party licenses (ProstT5 MIT, ProtT5 AFL-3.0): [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md)
