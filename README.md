# open-mgdb

A self-hostable biology database and MCP server for running any AI model on public genomic, protein, and 3D structure data.

## Why we built this

When Anthropic released [Claude Conjectures](https://conjectures.claude.com/), they also exposed `mgdb`, a hosted MCP server that lets Claude search public protein, genome, and structure archives. We wanted to point other models (Gemini, GPT, open-weights models) at the same kind of scientific search setup and run controlled, fixed-budget evaluations to see what different models actually find.

Anthropic's hosted `mgdb` doesn't let you do that. Its OAuth Dynamic Client Registration at `mgdb.mcp.claude.com/mcp` rejects `localhost` and third-party redirect URIs, restricting access to first-party `claude.ai` connectors. Even if you could connect external models, a black-box hosted API gives you no frozen snapshot for reproducibility, no per-call trace exports, no compute budget enforcement, and no blind mode to stop models from pattern-matching famous species names or papers.

So we built `open-mgdb`: a local, open-source counterpart you can run on your own box and connect to any MCP client.

## What work is already done for you

Rebuilding a useful bioinformatics backend from raw public archives is mostly slow plumbing and licensing cleanup. We packaged that work so you don't have to repeat it.

First, the prebuilt **56.71 GiB Core snapshot** is hosted on a public Cloudflare R2 bucket (`https://pub-2deaeb11c5a9496cb752ac28e57b2d1b.r2.dev`). Curating genomes from RefSeq and EukProt, clustering 7.2M proteins with MMseqs2, annotating Pfam domains, calculating `dN/dS` selection estimates, and indexing four local Foldseek 3D structure databases (plus ProstT5 weights) takes hours of scripting and compute. `scripts/pull_from_r2.py` downloads, resumes, and SHA256-verifies the finished snapshot in one step.

Second, the **license split is enforced in code**. Public biology databases mix Public Domain, CC0, and CC BY 4.0 datasets with ShareAlike (`CC BY-SA 4.0`, like GTDB and ESM Atlas) and custom institutional policies (like DOE JGI). Dropping ShareAlike records into a compiled snapshot creates downstream legal headaches. Instead, `open-mgdb` separates its 23 tools into three tiers: the local Core snapshot (Tier 0) and local SQLite cache for live permissive APIs (Tier 1) only ever hold permissive data, while ShareAlike and custom-terms archives (Tier 2) are wired as live pass-through proxies with caching disabled.

Third, the **binaries and guardrails are packaged**. `Dockerfile` and `flake.nix` pin checksum-verified builds of `MMseqs2`, `Foldseek`, `samtools`, `bgzip`, and `zstd` for Linux and macOS. Upstream biological archives also contain arbitrary user-submitted text (study notes, organism fields, PDB headers), so the server recursively sanitizes upstream metadata before handing it to a model, strips PDB inputs to `ATOM`/`HETATM` coordinate lines, never calls `shell=True`, pins outbound HTTP to a hardcoded host allowlist, and binds to `127.0.0.1` by default.

## Tools and license tiers (23 MCP tools)

| Tier | Tools | Licenses | Storage / Cache |
|---|---|---|---|
| **0. Local Core** (8) | `search_sequence`, `search_structure`, `get_genomic_neighborhood`, `get_protein_family`, `get_protein_details`, `get_contig_dna`, `explore_clusters`, `get_run_budget` | U.S. Gov PD, CC0, CC BY 4.0, MIT, AFL-3.0 | Frozen R2 snapshot + local SQLite cache |
| **1. Permissive Live APIs** (11) | `search_hmmer_global` (MGnify30, UniProtKB), `search_ncbi_blast` (`nr`/RefSeq), `search_logan_run` (AWS Logan S3 + local 6-frame `MMseqs2`), `lookup_ensembl`, `lookup_uniprot`, `lookup_interpro`, `search_ena_sra`, `lookup_ncbi`, `search_mgnify`, `search_pride`, `search_literature` | PD, CC0, CC BY 4.0, Apache 2.0, INSDC / NIH Open Data | Cached locally in SQLite; not bundled in R2 |
| **2. ShareAlike / Custom** (4) | `proxy_gtdb`, `proxy_foldseek_remote` (ESM Atlas, AFDB50, BFMD, GMGCL), `proxy_spire`, `proxy_jgi_portal` | CC BY-SA 4.0, DOE JGI Data Policy | Live pass-through only (`cacheable=False` enforced) |

### Core snapshot `v0.3` (`open-mgdb-v0.3-676c3574c360`)

- **7,232,485 proteins** (`MMseqs2` prefilter-indexed) across **20,318 genomes/proteomes**:
  - Viruses: 19,637 RefSeq genomes (717,771 proteins)
  - Bacteria: 350 genera (1,224,755 proteins, including 100+ `>=2025` assemblies for temporal-holdout evals)
  - Archaea: 120 genera (314,693 proteins)
  - Eukaryota: 211 species (4,975,266 proteins: 196 EukProt v3 TCS + 15 RefSeq protists)
- **5,000,437 clusters** (30% identity, 80% coverage), including 38,922 unannotated clusters with `>=5` members, 28,996 cross-domain clusters, and 263,032 clusters with Nei-Gojobori `dN/dS`.
- **4 local Foldseek 3D DBs** (`pdb`, `afdb_sp`, `cath50`, `bfvd`) plus `ProstT5` weights, so `search_structure` accepts raw amino-acid sequences as well as PDB coordinates.
- **Size:** 56.71 GiB across 198 SHA256-verified files and 21 relative symlinks ([`LATEST.json`](https://pub-2deaeb11c5a9496cb752ac28e57b2d1b.r2.dev/LATEST.json)).

## Quickstart

Plan for ~65 GiB of free disk space and 16+ GiB RAM.

### Docker Compose

```bash
git clone https://github.com/loglogai/open-mgdb.git
cd open-mgdb

# Pull and verify the 56.71 GiB Core snapshot into ./open-mgdb-data (resumes if interrupted)
docker compose --profile setup run --rm pull

# Start the MCP + REST server on http://127.0.0.1:8765/mcp
docker compose up -d
```

For older x86_64 CPUs without AVX2, build with `docker compose build --build-arg X86_SIMD=sse41`. Set `OPEN_MGDB_DATA_DIR=/path/to/data` to keep the snapshot elsewhere.

### Nix Flake (Linux & macOS)

```bash
git clone https://github.com/loglogai/open-mgdb.git
cd open-mgdb

nix develop
uv venv --python python3 .venv
uv pip install --python .venv/bin/python -e .

# Optional preview before downloading 56.71 GiB
.venv/bin/python scripts/pull_from_r2.py --dest . --dry-run
.venv/bin/python scripts/pull_from_r2.py --dest .

./scripts/start_server.sh
```

### Manual install / rebuilding from scratch

If you already have `mmseqs`, `foldseek`, `samtools`, `bgzip`, `zstd`, and Python `>=3.12`, run `uv pip install -e .` and pull the snapshot with `scripts/pull_from_r2.py --dest .`.

To rebuild a snapshot directly from RefSeq, EukProt v3 TCS, Pfam-A, and Foldseek instead of using our R2 mirror, enter `nix develop .#build` (or install `hmmer`, `mafft`, `pigz`, `aria2`) and run:

```bash
.venv/bin/python scripts/select_and_download.py
.venv/bin/python scripts/build_indexes.py
.venv/bin/python scripts/ingest_eukprot.py
```

### Connecting a client

```bash
curl http://127.0.0.1:8765/health
```

- Streamable HTTP MCP: `http://127.0.0.1:8765/mcp`
- Local stdio MCP: `.venv/bin/open-mgdb stdio`
- Remote server over SSH: `ssh -N -L 8765:127.0.0.1:8765 <host>`
- Optional auth: set `OPEN_MGDB_API_KEY=<secret>` to require `Authorization: Bearer <secret>` (except `/health`).

## Running evals

Pass optional per-run HTTP headers to `/mcp` to log traces, enforce budgets, and lock down data access:

| Header | Values | Behavior |
|---|---|---|
| `X-Eval-Run-Id` | string | Groups calls under one run in `db/telemetry.sqlite` |
| `X-Eval-Model` | string | Recorded on every call trace |
| `X-Eval-Name` | string | Benchmark name |
| `X-Eval-Mode` | `local-only` \| `permissive-only` \| `full-coverage` | Restricts which tiers are callable |
| `X-Eval-Blind` | `0` \| `1` | Redacts organism, product, accession, and date fields; anonymizes IDs; blocks organism/literature APIs |
| `X-Eval-Budget-Calls` | integer (`0` = unlimited) | Hard call limit (`BUDGET_EXHAUSTED_CALLS`) |
| `X-Eval-Budget-Compute-Ms` | integer (`0` = unlimited) | Compute cap; cache hits return in ~1 ms while still billing original backend latency |

REST endpoints for eval harnesses:

- `GET /health`: snapshot version, row counts, loaded 3D DBs
- `GET /stats`: cache hit rate, call totals, recent runs
- `POST /runs`: pre-register a run with fixed budgets
- `GET /runs/{run_id}`: per-tool counts and remaining budget
- `GET /runs/{run_id}/export.jsonl`: full JSONL call trace
- `GET /cache/stats`: cache entries and hit rates by tool

## License and attribution

- Code: MIT ([`LICENSE`](LICENSE)).
- Core snapshot provenance and dataset citations: [`ATTRIBUTION.md`](ATTRIBUTION.md).
- Bundled third-party model licenses (ProstT5 MIT, ProtT5 AFL-3.0): [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).
- Default R2 mirror: `https://pub-2deaeb11c5a9496cb752ac28e57b2d1b.r2.dev` (override with `--base-url`).
