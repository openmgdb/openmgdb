# open-mgdb

**An open-source, self-hostable biology database and MCP server — built so any AI model can explore public genomics, proteins, and 3D structures on equal footing.**

When Anthropic launched [Claude Conjectures](https://conjectures.claude.com/), one of the coolest parts wasn't just the discoveries — it was **mgdb**, the biology MCP connector that gave Claude fast, structured access to public genomes, protein clusters, and 3D structures.

Naturally, we wanted to point *other* models at the same kind of scientific sandbox — Gemini, GPT, open-weights models, and custom research agents — and run reproducible, fixed-budget evaluations to see what different models actually discover.

That turned out not to be possible with Anthropic's hosted `mgdb`, so we built `open-mgdb`.

---

## Why hosted `mgdb` didn't fit

1. **It is locked to `claude.ai`.** Anthropic's hosted endpoint (`mgdb.mcp.claude.com/mcp`) enforces OAuth Dynamic Client Registration rules that reject third-party and `localhost` redirect URIs. You can't connect non-Claude models to it, and you can't put an external eval harness in front of it.
2. **You can't run controlled experiments against a black box.** Comparing models fairly on scientific discovery requires a frozen dataset, deterministic caching, hard call/compute budgets, per-call trace exports, and a blind mode (so models can't just recognize a famous species name from pretraining).
3. **No local ownership or transparency.** You can't inspect the exact indexes, freeze a snapshot for a paper, or keep sensitive queries local.

---

## What work this saves you

Rebuilding a useful bioinformatics MCP server from raw public archives is mostly unglamorous plumbing and legal detective work. `open-mgdb` packages that work so you can go from zero to a working server in minutes instead of days:

- **A prebuilt, SHA256-verified 56.71 GiB Core snapshot on public Cloudflare R2.** Instead of downloading tens of thousands of genomes, clustering millions of proteins, annotating Pfam domains, calculating evolutionary selection (`dN/dS`), and indexing four 3D structure databases from scratch, you can pull a ready-to-query snapshot with one script (`pull_from_r2.py`, with resume and checksum verification built in).
- **Zero dependency-hell bioinformatics binaries.** Both `Dockerfile` / `docker-compose.yml` and `flake.nix` ship pinned, verified versions of `MMseqs2`, `Foldseek`, `samtools`, `bgzip`, and `zstd` out of the box — no compiling C++ alignment engines or hunting down AVX2/ARM64 static builds.
- **The license minefield is already separated for you.** Public biology databases are a patchwork of U.S. Public Domain, CC0, CC BY 4.0, ShareAlike (`CC BY-SA 4.0`), and custom institutional terms (like DOE JGI). Bundling ShareAlike data into a redistributable snapshot would drag ShareAlike obligations across the whole archive. `open-mgdb` enforces a **hard three-tier license wall in code** (see below) so you get full coverage without tainting your local cache or redistributable snapshot.
- **Battle-tested wrappers around flaky upstream APIs.** EMBL-EBI HMMER v1 metadata quirks, non-blocking NCBI QBLAST RID polling, on-the-fly streaming of AWS Logan petabase metagenomes into local 6-frame `MMseqs2` search, Foldseek web API payloads, and JGI Portal filtering are already wired up with rate limiters and timeouts.
- **Prompt-injection and security hardening.** Public biological records contain arbitrary free text (study descriptions, organism notes, PDB headers). `open-mgdb` recursively sanitizes untrusted upstream fields, strips PDB uploads to coordinate lines (`ATOM`/`HETATM`), bans `shell=True` subprocesses, pins outbound HTTP to a hardcoded host allowlist, and binds to `127.0.0.1` by default.

---

## How it works: three license tiers, 23 MCP tools

Rather than trying to mirror petabytes locally *or* giving up coverage of ShareAlike archives, `open-mgdb` splits its **23 MCP tools** into three tiers:

| Tier | What it covers | Licenses | Caching & Snapshot Policy |
|---|---|---|---|
| **Tier 0: Local Frozen Core** *(8 tools)* | Fast local search over our curated 7.23M-protein database, 5M clusters, 263k `dN/dS` estimates, genomic neighborhoods, and 4 local 3D structure DBs (`PDB`, `AFDB/Swiss-Prot`, `CATH50`, `BFVD`) + `ProstT5`. | U.S. Gov PD · CC0 · CC BY 4.0 · MIT · AFL-3.0 | **SQLite cached + hosted on public R2 Core** |
| **Tier 1: Permissive Live APIs** *(11 tools)* | Billion-protein and petabase-SRA reach without storing terabytes locally: EMBL-EBI HMMER (`MGnify30` 128.7M clusters, `UniProtKB` 245M), NCBI `nr` BLAST, AWS Logan S3 metagenome streaming + 6-frame `MMseqs2`, Ensembl, UniProt, InterPro, ENA/SRA, NCBI, MGnify, PRIDE, Europe PMC. | PD · CC0 · CC BY 4.0 · Apache 2.0 · INSDC / NIH Open Data | **SQLite cached** (`cacheable=True`); not bundled in R2 Core |
| **Tier 2: ShareAlike & Custom Terms** *(4 tools)* | Live access to GTDB R232, remote Foldseek (`ESM Atlas` / `AFDB50` / `BFMD` / `GMGCL`), SPIRE, and DOE JGI Portal. | CC BY-SA 4.0 · DOE JGI Data Policy | **Strict uncached pass-through** (`cacheable=False` hard-enforced) |

### What an agent can actually do

- **Sequence & 3D structure discovery:** Run local `MMseqs2` searches (`search_sequence`), search 4 local 3D structure DBs even from a *raw amino-acid sequence* via `ProstT5` (`search_structure`), or escalate globally to hundreds of millions of proteins (`search_hmmer_global`, `search_ncbi_blast`) and remote structural databases (`proxy_foldseek_remote`).
- **Genomic & evolutionary context:** Inspect operons and surrounding genes (`get_genomic_neighborhood`), pull raw contig DNA slices (`get_contig_dna`), inspect full protein families with Pfam domains and Nei-Gojobori `dN/dS` selection scores (`get_protein_family`), or mine unannotated "dark-matter" clusters (`explore_clusters`).
- **Petabase metagenomes & multi-omics:** Stream a raw SRA assembly directly from AWS Open Data's Logan bucket and run a local 6-frame translated search against it (`search_logan_run`), or cross-check hits against Ensembl, UniProt, InterPro, ENA/SRA, MGnify, PRIDE mass-spec proteomics, GTDB, SPIRE, JGI, and Europe PMC literature.

### What's inside Core Snapshot `v0.3` (`open-mgdb-v0.3-676c3574c360`)

- **7,232,485 proteins** (`MMseqs2` prefilter-indexed) across **20,318 genomes/proteomes**:
  - **Viruses:** 19,637 RefSeq viral & phage genomes (717,771 proteins)
  - **Bacteria:** 350 diverse genera (1,224,755 proteins, including 100+ `>=2025` assemblies for temporal-holdout evals)
  - **Archaea:** 120 diverse genera (314,693 proteins)
  - **Eukaryota:** 211 species spanning the eukaryotic tree of life (4,975,266 proteins: 196 EukProt v3 TCS + 15 RefSeq protists)
- **5,000,437 clusters** (30% identity, 80% coverage) · **38,922 Pfam-less dark-matter families (≥5 members)** · **28,996 cross-domain clusters** · **263,032 clusters with `dN/dS`**
- **4 local Foldseek 3D DBs + `ProstT5` weights:** `pdb`, `afdb_sp`, `cath50`, `bfvd`
- **Footprint:** **56.71 GiB** across 198 SHA256-verified files + 21 relative symlinks (`LATEST.json` at [`pub-2deaeb11c5a9496cb752ac28e57b2d1b.r2.dev`](https://pub-2deaeb11c5a9496cb752ac28e57b2d1b.r2.dev/LATEST.json))

---

## Self-hosting quickstart

You need ~65 GiB of free disk space (57 GiB for the Core snapshot plus scratch/cache room) and 16+ GiB RAM recommended for fast `MMseqs2`/`Foldseek` queries.

### Option 1: Docker Compose (easiest — zero host dependencies)

```bash
git clone https://github.com/loglogai/open-mgdb.git
cd open-mgdb

# 1. Pull and SHA256-verify the 56.71 GiB Core snapshot into ./open-mgdb-data
#    (resumes cleanly if interrupted; add --dry-run to preview first)
docker compose --profile setup run --rm pull

# 2. Start the MCP + REST server on http://127.0.0.1:8765/mcp
docker compose up -d
```

*(On older x86_64 CPUs without AVX2, build with `docker compose build --build-arg X86_SIMD=sse41`. To store the 57 GiB snapshot elsewhere, set `OPEN_MGDB_DATA_DIR=/path/to/data`.)*

### Option 2: Nix Flake (Linux x86_64/arm64 & macOS)

```bash
git clone https://github.com/loglogai/open-mgdb.git
cd open-mgdb

# Enters a shell with pinned python 3.12, uv, mmseqs2, foldseek, samtools, bgzip, zstd
nix develop

uv venv --python python3 .venv
uv pip install --python .venv/bin/python -e .

# Preview or pull the Core snapshot from public R2
.venv/bin/python scripts/pull_from_r2.py --dest . --dry-run
.venv/bin/python scripts/pull_from_r2.py --dest .

# Start the server on http://127.0.0.1:8765/mcp (or use `.venv/bin/open-mgdb stdio`)
./scripts/start_server.sh
```

### Option 3: Manual install (or rebuilding from scratch)

If you already manage your own binaries (`mmseqs`, `foldseek`, `samtools`, `bgzip`, `zstd`, Python `>=3.12`), install with `uv pip install -e .` and run `scripts/pull_from_r2.py --dest .`.

Want to build your own custom snapshot directly from NCBI RefSeq, EukProt v3 TCS, Pfam-A, and Foldseek instead of pulling our R2 mirror? Enter `nix develop .#build` (or install `hmmer`, `mafft`, `pigz`, `aria2`) and run:

```bash
.venv/bin/python scripts/select_and_download.py
.venv/bin/python scripts/build_indexes.py
.venv/bin/python scripts/ingest_eukprot.py
```

### Connecting an AI client

Verify the server is healthy:

```bash
curl http://127.0.0.1:8765/health
```

- **Streamable HTTP MCP endpoint:** `http://127.0.0.1:8765/mcp`
- **Local `stdio` transport:** `.venv/bin/open-mgdb stdio`
- **Remote server over SSH (keeps the server loopback-only):**
  ```bash
  ssh -N -L 8765:127.0.0.1:8765 <your-host>
  ```
- Optional Bearer auth: set `OPEN_MGDB_API_KEY=<secret>` before starting the server.

---

## Using `open-mgdb` for reproducible AI evals

If you're benchmarking models head-to-head on biological discovery, pass optional HTTP headers to `/mcp` per eval run:

| Header | Values | What it does |
|---|---|---|
| `X-Eval-Run-Id` | string | Groups tool calls into one tracked run in `db/telemetry.sqlite` |
| `X-Eval-Model` | string | Records which model made each call |
| `X-Eval-Name` | string | Tags the benchmark suite |
| `X-Eval-Mode` | `local-only` \| `permissive-only` \| `full-coverage` | Locks a run to the offline frozen core, permissive-only APIs, or all 3 tiers |
| `X-Eval-Blind` | `0` \| `1` | Redacts species, product names, accessions, and release dates; anonymizes genome/contig IDs; blocks external literature/organism-leaking tools |
| `X-Eval-Budget-Calls` | integer (`0` = unlimited) | Hard tool-call ceiling (`BUDGET_EXHAUSTED_CALLS`) |
| `X-Eval-Budget-Compute-Ms` | integer (`0` = unlimited) | Fair compute budget — cache hits return in ~1 ms for fast eval loops while still billing the original uncached backend time |

### Telemetry & inspection endpoints

- `GET /health` — snapshot version, database counts, loaded 3D DBs, tier summary
- `GET /stats` — global cache hit rate, call totals, recent eval runs
- `POST /runs` — pre-register an eval run with fixed call/compute budgets
- `GET /runs/{run_id}` — per-tool breakdown and remaining budget
- `GET /runs/{run_id}/export.jsonl` — full JSONL tool-call trace for automated grading
- `GET /cache/stats` — cache entries and hit rates by tool

---

## License & Attribution

- **Software:** MIT License ([`LICENSE`](LICENSE)).
- **Core snapshot data & upstream citations:** All datasets bundled in the R2 Core snapshot are strictly permissive (`U.S. Gov Public Domain`, `CC0 1.0`, `CC BY 4.0`, `MIT`, `AFL-3.0`) with full provenance and citations in [`ATTRIBUTION.md`](ATTRIBUTION.md).
- **Bundled third-party model licenses:** Verbatim MIT (`ProstT5`) and AFL-3.0 (`ProtT5-XL-U50`) texts are in [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).
- **Public R2 mirror:** `https://pub-2deaeb11c5a9496cb752ac28e57b2d1b.r2.dev` (default in `scripts/pull_from_r2.py`; override with `--base-url` for custom mirrors).
