# openmgdb

openmgdb is a self-hostable MCP server that lets AI models search public protein sequences, genomes, and 3D structures.

- **Live APIs** let you search beyond the local snapshot. By default, `search_hmmer_global` queries [128.7 million MGnify30-C2 cluster representatives](https://docs.mgnify.org/src/docs/mgnify-proteins-sequence-search.html) through EMBL-EBI’s HMMER API. Each representative stands for a group of related sequences. You can also search UniProtKB and NCBI databases.
- **Local search** covers **7.23 million proteins across 20,318 genomes and proteomes**. The 69.88 GiB Core snapshot includes prebuilt indexes for offline searches against a fixed dataset.

## Why we built this

When Anthropic released [Claude Conjectures](https://conjectures.claude.com/), they also exposed `mgdb`, a hosted MCP server that lets Claude search public protein, genome, and structure archives. We wanted to point other models (Gemini, GPT, open-weights models) at the same kind of scientific search setup and run controlled, fixed-budget evaluations to see what different models actually find.

Anthropic's hosted `mgdb` doesn't let you do that. Its OAuth Dynamic Client Registration at `mgdb.mcp.claude.com/mcp` rejects `localhost` and third-party redirect URIs, restricting access to first-party `claude.ai` connectors. Even if you could connect external models, a black-box hosted API gives you no frozen snapshot for reproducibility, no per-call trace exports, no compute budget enforcement, and no blind mode to stop models from pattern-matching famous species names or papers.

So we built `openmgdb`: a local, open-source counterpart you can run on your own box and connect to any MCP client.

## What work is already done for you

Rebuilding a useful bioinformatics backend from raw public archives is mostly slow plumbing and licensing cleanup. We packaged that work so you don't have to repeat it.

First, the **69.88 GiB Core snapshot on public Cloudflare R2** (`https://data.openmgdb.com`) ships with all the heavy search and random-access indexes already built. Raw protein sequences are only ~2.5 GiB; almost all the rest is precomputed indexes so queries return in milliseconds to seconds instead of scanning flat files or waiting on public web queues: prebuilt MMseqs2 k-mer prefilter indexes for sub-second searches across 7.23M proteins and 5.00M cluster representatives, a DuckDB database indexing genomes, clusters, Pfam annotations, and `dN/dS` scores, BGZF + `.fai`/`.gzi` indexed contigs and CDS for random-access DNA slicing, and four local Foldseek 3D structure databases plus ProstT5 weights and CATH50 superfamily mappings. On top of that, a local SQLite cache deduplicates repeated queries (~1 ms on cache hits). `scripts/pull_from_r2.py` downloads, resumes, and SHA256-verifies the whole snapshot in one step.

Second, the **license split is enforced in code**. Public biology databases mix Public Domain, CC0, and CC BY 4.0 datasets with ShareAlike (`CC BY-SA 4.0`, like GTDB and ESM Atlas) and custom institutional policies (like DOE JGI). Dropping ShareAlike records into a compiled snapshot creates downstream legal headaches. Instead, `openmgdb` separates its 23 tools into three tiers: the local Core snapshot (Tier 0) and local SQLite cache for live permissive APIs (Tier 1) only ever hold permissive data, while ShareAlike and custom-terms archives (Tier 2) are wired as live pass-through proxies with caching disabled.

Third, the **binaries and guardrails are packaged**. `Dockerfile` pins checksum-verified upstream release archives for `MMseqs2` (`18-8cc5c`, MIT) and `Foldseek` (`11-b853a93`, GPL-3.0) on Debian slim, and `flake.nix` provides a pinned Nix dev shell for Linux and macOS (note Debian base OS packages remain subject to upstream distro updates). Upstream biological archives also contain arbitrary user-submitted text (study notes, organism fields, PDB headers), so the server runs a uniform recursive sanitizer over Tier 1/2 upstream responses before handing them to a model, strips PDB inputs to `ATOM`/`HETATM` coordinate lines, never calls `shell=True`, pins outbound HTTP to a hardcoded host allowlist without redirects, bounds streamed response sizes and concurrent heavy search subprocesses, enables Host/Origin DNS-rebinding protection across all routes by default, and binds to `127.0.0.1` by default.

## Architecture

```mermaid
flowchart TB
    Clients["MCP Clients<br/>Streamable HTTP (/mcp) or stdio"]
    Harness["Eval Harness & Admin<br/>REST API Clients"]

    subgraph Server["openmgdb Server (server.py)"]
        Guard["HTTP Security Middleware<br/>Host/Origin DNS-Rebinding · Bearer Auth · X-Admin-Token"]
        Dispatch["_dispatch() MCP Gateway (23 tools)<br/>Locked Run Tokens · Eval Mode · Blind Mode · Atomic Budgets"]
        AdminREST["REST Telemetry & Admin Routes<br/>/health · /runs* · /stats · /cache/stats"]
        Guard --> Dispatch
        Guard --> AdminREST
    end

    SQLite[("SQLite WAL (telemetry.py)<br/>eval_runs · tool_calls JSONL · Bounded LRU Cache (512 MiB default)")]

    subgraph Tier0["Tier 0: Optional Local Core (8 tools · cached)"]
        Backend["OpenMGDBBackend (backends.py)<br/>Read-only DuckDB · faidx · Heavy Search Semaphore"]
        Snapshot[("Optional R2 Core Snapshot (--profile lite 5.1 GiB | full 69.9 GiB)<br/>DuckDB 3.8 GiB · BGZF DNA 1.3 GiB<br/>MMseqs2 37.6 GiB · Foldseek + ProstT5 24.5 GiB")]
        Backend --> Snapshot
    end

    subgraph Live["Default Live Proxy Layer (proxies.py · 0 GiB required)"]
        Proxy["LiveProxyClient<br/>17-Host SSRF Allowlist · Rate Limiter · Response Sanitizer"]
        T1["Tier 1 + Tier 0 Auto-Fallback (permissive · cached 7d + LRU)<br/>EBI HMMER (MGnify30/UniProt) · NCBI QBLAST & Entrez efetch/IPG<br/>Foldseek Permissive DBs · UniProt/UniRef · InterPro · Ensembl<br/>Logan S3 + 6-frame MMseqs2 · ENA · MGnify · PRIDE · Europe PMC"]
        T2["Tier 2: ShareAlike / Custom (4 tools · NEVER cached)<br/>GTDB R232 · Remote Foldseek (ESM Atlas, AFDB50)<br/>EMBL SPIRE · DOE JGI Portal"]
        Proxy -->|"cacheable=True"| T1
        Proxy -.->|"cacheable=False · args hashed"| T2
    end

    Clients -->|"HTTP /mcp"| Guard
    Clients -.->|"stdio"| Dispatch
    Harness --> Guard
    Dispatch <-->|"atomic reserve/finalize + bounded T0/T1 cache"| SQLite
    AdminREST <-->|"run lifecycle & exports"| SQLite
    Dispatch -->|"Tier 0 (when local Core present)"| Backend
    Dispatch -->|"Tier 1 & 2 (or Tier 0 auto-fallback)"| Proxy
```

## Tools and license tiers (23 MCP tools)

| Tier | Tools | Licenses | Storage / Cache |
|---|---|---|---|
| **0. Local Core** (8) | `search_sequence`, `search_structure`, `get_genomic_neighborhood`, `get_protein_family`, `get_protein_details`, `get_contig_dna`, `explore_clusters`, `get_run_budget` | U.S. Gov PD, CC0, CC BY 4.0, MIT, AFL-3.0 | Frozen R2 snapshot + local SQLite cache |
| **1. Permissive Live APIs** (11) | `search_hmmer_global` (MGnify30, UniProtKB), `search_ncbi_blast` (`nr`/RefSeq), `search_logan_run` (AWS Logan S3 + local 6-frame `MMseqs2`), `lookup_ensembl`, `lookup_uniprot`, `lookup_interpro`, `search_ena_sra`, `lookup_ncbi`, `search_mgnify`, `search_pride`, `search_literature` | PD, CC0, CC BY 4.0, Apache 2.0, INSDC / NIH Open Data | Cached locally in SQLite (7-day default TTL); not bundled in R2 |
| **2. ShareAlike / Custom** (4) | `proxy_gtdb`, `proxy_foldseek_remote` (ESM Atlas, AFDB50, BFMD, GMGCL), `proxy_spire`, `proxy_jgi_portal` | CC BY-SA 4.0, DOE JGI Data Policy | Live pass-through only (`cacheable=False`; zero upstream responses cached, Tier 2 request args hashed in telemetry) |

> **Zero-download proxy mode works out of the box (0 GiB):** Start `openmgdb serve` immediately without pulling the R2 snapshot. All 15 live Tier 1/2 tools plus `get_run_budget` work immediately, and 6 of the 7 local Core tools (`search_sequence`, `search_structure`, `get_protein_details`, `get_contig_dna`, `get_genomic_neighborhood`, `get_protein_family`) automatically fall back to permissive live APIs (EBI HMMER, Foldseek permissive DBs, UniProt/UniRef, NCBI Entrez `efetch`/IPG) with bounded LRU SQLite caching (`OPENMGDB_CACHE_MAX_MB=512`). Strict `local-only` and `blind_mode=1` eval runs never fall back to external APIs. Pull `--profile lite` (~5.1 GiB) for local `explore_clusters` + instant DuckDB/DNA lookups, or `--profile full` (69.88 GiB) for local MMseqs2 + Foldseek + ProstT5 and offline blind evals.

### Core snapshot `v0.3` (`open-mgdb-v0.3-676c3574c360`)

- **7,232,485 proteins** (`MMseqs2` prefilter-indexed) across **20,318 genomes/proteomes**:
  - Viruses: 19,637 RefSeq genomes (717,771 proteins)
  - Bacteria: 350 genera (1,224,755 proteins, including 100+ `>=2025` assemblies for temporal-holdout evals)
  - Archaea: 120 genera (314,693 proteins)
  - Eukaryota: 211 species (4,975,266 proteins: 196 EukProt v3 TCS + 15 RefSeq protists)
- **5,000,437 clusters** (30% identity, 80% coverage), including 38,922 unannotated clusters with `>=5` members, 28,996 cross-domain clusters, and 263,032 clusters with Nei-Gojobori `dN/dS`.
- **Prebuilt indexes on disk (69.88 GiB total**, 202 SHA256-verified files + 21 relative symlinks, [`LATEST.json`](https://data.openmgdb.com/LATEST.json)):
  - `37.59 GiB`: MMseqs2 protein + cluster-representative databases and prebuilt k-mer prefilter indexes (`proteins_db.idx`, `reps_db.idx`)
  - `24.48 GiB`: 4 local Foldseek 3D DBs (`pdb`, `afdb_sp`, `cath50`, `bfvd`, `22.23 GiB`), `ProstT5` weights (`2.25 GiB`), and CATH50 superfamily mappings (`1.5 MiB`)
  - `3.77 GiB`: DuckDB analytical database (`open_mgdb.duckdb`) for fast neighborhood, family, and cluster filtering
  - `2.71 GiB`: raw protein FASTA (`2.52 GiB`) and Pfam-A profiles (`0.18 GiB`)
  - `1.33 GiB`: BGZF-compressed + `.fai`/`.gzi`-indexed contigs and CDS for O(1) genomic window slicing

## Quickstart

`openmgdb` runs immediately with **0 GiB downloaded** (live-proxying with bounded 512 MiB LRU caching). Optionally pull the R2 snapshot for local speed and offline/blind evals: `--profile lite` (~5.1 GiB: DuckDB + BGZF DNA) or `--profile full` (69.88 GiB: + MMseqs2 + 4 Foldseek DBs + ProstT5; plan for ~80 GiB free disk and 16+ GiB RAM).

### Docker Compose

```bash
git clone https://github.com/openmgdb/openmgdb.git
cd openmgdb

# Create data directory owned by your host UID/GID
mkdir -p openmgdb-data
export OPENMGDB_UID=$(id -u) OPENMGDB_GID=$(id -g)

# Start immediately in zero-download proxy mode on http://127.0.0.1:8765/mcp
docker compose up -d

# Optional: pull the local Core snapshot for millisecond local search & blind evals
# (full 69.88 GiB, or append `--profile lite` for ~5.1 GiB DuckDB + DNA only)
docker compose --profile setup run --rm pull
```

For older x86_64 CPUs without AVX2, build with `docker compose build --build-arg X86_SIMD=sse41`. Set `OPENMGDB_DATA_DIR=/path/to/data` to keep the snapshot elsewhere.

### Nix Flake / Local Python (Linux & macOS)

```bash
git clone https://github.com/openmgdb/openmgdb.git
cd openmgdb

nix develop   # or use any Python >=3.12 environment for zero-download proxy mode
uv venv --python python3 .venv
uv pip install --python .venv/bin/python -e .

# Start immediately (0 GiB proxy mode)
./scripts/start_server.sh

# Optional: pull ~5.1 GiB lite core (DuckDB + contigs/CDS) or full 69.88 GiB snapshot
.venv/bin/python scripts/pull_from_r2.py --dest . --profile lite --dry-run
.venv/bin/python scripts/pull_from_r2.py --dest . --profile full
```

### Manual install / rebuilding from scratch

If you already have `mmseqs`, `foldseek`, `samtools`, `bgzip`, `zstd`, and Python `>=3.12`, run `uv pip install -e .` and pull the snapshot with `scripts/pull_from_r2.py --dest .`.

To rebuild the Core snapshot directly from upstream archives instead of using the R2 mirror, enter `nix develop .#build` (or install `hmmer`, `mafft`, `pigz`, `aria2`) and prepare the external annotation/structure inputs first:

1. Download Pfam-A (`Pfam-A.seed.gz` converted to an MMseqs2 profile DB at `data/pfam/pfam_a_seed`, plus `data/pfam/Pfam-A.clans.tsv.gz`).
2. Download EukProt v3 TCS proteomes into `data/eukprot/fastas/` (and `data/eukprot/TCS.txt`).
3. Download Foldseek local databases (`foldseek databases PDB/Alphafold/Swiss-Prot/CATH50/BFVD/ProstT5`) into `data/structures/` and CATH domain superfamilies to `data/cath/cath50_superfamilies.tsv.gz`.
4. Run the cohort selection, indexing, and EukProt ingestion scripts (`select_and_download.py` automatically downloads NCBI RefSeq assembly summaries if missing):

```bash
OPENMGDB_ROOT="$PWD" .venv/bin/python scripts/select_and_download.py
OPENMGDB_ROOT="$PWD" .venv/bin/python scripts/build_indexes.py
OPENMGDB_ROOT="$PWD" .venv/bin/python scripts/ingest_eukprot.py
```

## Connecting an MCP client

Verify the server is healthy:

```bash
curl http://127.0.0.1:8765/health
```

- **Streamable HTTP MCP:** `http://127.0.0.1:8765/mcp`
- **Local stdio MCP:** `OPENMGDB_ROOT=/path/to/openmgdb /path/to/openmgdb/.venv/bin/openmgdb stdio` (when run from inside the repo/data directory, `OPENMGDB_ROOT` is auto-detected)
- **Remote server over SSH:** `ssh -N -L 8765:127.0.0.1:8765 <host>`

### Example client configurations

**Streamable HTTP (Claude Code / Cursor / MCP HTTP clients):**

```json
{
  "mcpServers": {
    "openmgdb": {
      "type": "http",
      "url": "http://127.0.0.1:8765/mcp"
    }
  }
}
```

**Local stdio (Claude Desktop / local MCP clients):**

```json
{
  "mcpServers": {
    "openmgdb": {
      "command": "/path/to/openmgdb/.venv/bin/openmgdb",
      "args": ["stdio"],
      "env": {
        "OPENMGDB_ROOT": "/path/to/openmgdb"
      }
    }
  }
}
```

## Configuration & CLI

| Environment Variable | Default | Purpose |
|---|---|---|
| `OPENMGDB_ROOT` | CWD (if DB/repo present) else `~/src/openmgdb` | Data & index root directory |
| `OPENMGDB_SEARCH_THREADS` | `16` (`8` in Docker) | Threads per MMseqs2 / Foldseek invocation |
| `OPENMGDB_MAX_CONCURRENT_HEAVY` | `2` | Semaphore cap on simultaneous MMseqs2 / Foldseek / Logan runs |
| `OPENMGDB_HEAVY_WAIT_TIMEOUT_S` | `30` | Max seconds a heavy search waits for a semaphore slot before failing fast |
| `OPENMGDB_TIER1_CACHE_TTL_S` | `604800` (7 days) | Cache TTL in seconds for Tier 1 live APIs and proxy fallbacks (`0` = never expire; locked eval runs never expire) |
| `OPENMGDB_CACHE_MAX_MB` | `512` | Max SQLite response cache size in MiB before LRU eviction of unlocked entries (`0` = unlimited; locked eval evidence is never evicted) |
| `OPENMGDB_API_KEY` | unset | Require `Authorization: Bearer <secret>` on all routes except `/health` |
| `OPENMGDB_ADMIN_TOKEN` | unset | Require `X-Admin-Token: <secret>` on `/stats`, `/runs*`, and `/cache/stats` (mandatory when `OPENMGDB_STRICT_EVAL_ONLY=1`) |
| `OPENMGDB_STRICT_EVAL_ONLY` | `0` | Reject any `/mcp` call not bound to a pre-registered locked, token-authenticated run matching current server policy & salt |
| `OPENMGDB_BLIND_SALT` | `open-mgdb-blind-v1` | HMAC salt for blinded contig/assembly IDs (set a private random secret for real evals) |
| `OPENMGDB_ALLOWED_HOSTS` | localhost / `127.0.0.1` | Comma-separated extra `Host` values allowed by DNS-rebinding protection (e.g. `mcp.example.com:8765`) |
| `OPENMGDB_ALLOWED_ORIGINS` | localhost / `127.0.0.1` | Comma-separated extra `Origin` values allowed on HTTP/MCP requests |
| `OPENMGDB_EMAIL` | `openmgdb-eval@example.org` | Contact email sent to NCBI QBLAST (set your own email for heavy Tier 1 use) |
| `NCBI_API_KEY` | unset | Optional NCBI E-utilities API key for higher Entrez rate limits |
| `JGI_API_TOKEN` | unset | Optional DOE JGI portal token for `proxy_jgi_portal` |

CLI commands (`openmgdb --help`):

- `openmgdb serve [--host 127.0.0.1] [--port 8765] [--stateless]`: run Streamable HTTP MCP + REST server
- `openmgdb stdio`: run MCP over stdio
- `openmgdb smoke-test`: run local end-to-end backend smoke checks against the Core snapshot
- `openmgdb stats [--run-id ID]`: print global or per-run telemetry and cache stats
- `openmgdb create-run --run-id ID [--locked] [--issue-token] [--ttl-seconds N] ...`: pre-register an eval run
- `openmgdb clear-cache [--tool NAME] [--include-locked]`: purge cached responses from `db/telemetry.sqlite` (preserves locked eval run provenance by default)

## Running evals

The official comparative genomics and structural biology discovery benchmark suite (`open-mgdb-hunt-v2`, spec `2.1.1`) and container-isolated Harbor harness live in [`openmgdb/evals`](https://github.com/openmgdb/evals). `openmgdb >= 0.5.2` adds exact cluster-purity/Pfam-count filters (`domain_pure_only`, `max_pfam_count`), target-domain sequence filtering with `cluster_domains`, per-database structural search saturation/twilight summaries (`per_db_summary`), blind-safe `genus_id`/`n_named_genera` metadata, and effective limit reporting.

Pass optional per-run HTTP headers to `/mcp` to log traces, enforce budgets, and lock down data access:

| Header | Values | Behavior |
|---|---|---|
| `X-Eval-Run-Id` | string | Groups calls under one run in `db/telemetry.sqlite` |
| `X-Eval-Run-Token` | hex string | Required for locked runs created with `issue_token: true` |
| `X-Eval-Model` | string | Recorded on every call trace |
| `X-Eval-Name` | string | Benchmark name |
| `X-Eval-Mode` | `local-only` \| `permissive-only` \| `full-coverage` | Restricts which tiers are callable |
| `X-Eval-Blind` | `0` \| `1` | Redacts organism, product, accession, and date fields; anonymizes IDs; blocks organism/literature APIs |
| `X-Eval-Budget-Calls` | integer (`0` = unlimited) | Hard call limit (`BUDGET_EXHAUSTED_CALLS`) |
| `X-Eval-Budget-Compute-Ms` | integer (`0` = unlimited) | Soft compute cap checked against completed calls; cache hits return in ~1 ms while still billing original backend latency |

REST endpoints for eval harnesses (protected by `X-Admin-Token` when `OPENMGDB_ADMIN_TOKEN` is set):

- `GET /health`: snapshot version, readiness flags, row counts, loaded 3D DBs
- `GET /stats`: cache hit rate, call totals, recent runs
- `POST /runs`: pre-register a run with locked policies, budgets, `issue_token`, and optional `ttl_seconds`
- `POST /runs/{run_id}/close`: permanently close a run so its token can no longer execute tool calls
- `GET /runs/{run_id}`: per-tool counts and remaining budget
- `GET /runs/{run_id}/export.jsonl`: full JSONL call trace
- `GET /cache/stats`: cache entries and hit rates by tool

## Testing

```bash
# Offline unit and security tests (no R2 download or internet access required)
uv pip install --python .venv/bin/python -e ".[dev]"
.venv/bin/python -m pytest -v

# Live integration tests against a running server with the Core snapshot
.venv/bin/python scripts/test_mcp_http.py http://127.0.0.1:8765
.venv/bin/python scripts/test_tiered_coverage.py http://127.0.0.1:8765
.venv/bin/python scripts/test_openmgdb.py http://127.0.0.1:8765
```

## License and attribution

- Code: MIT + NO CLAUDE (MITNC-1.0) ([`LICENSE`](LICENSE)) — MIT-style permissive terms for everyone except Anthropic, PBC.
- Core snapshot provenance and dataset citations: [`ATTRIBUTION.md`](ATTRIBUTION.md).
- Bundled third-party model licenses (ProstT5 MIT, ProtT5 AFL-3.0): [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).
- Default R2 mirror: `https://data.openmgdb.com` (override with `--base-url`).
