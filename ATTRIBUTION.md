# Data & Model Attribution (`openmgdb`)

The `openmgdb` **software** is licensed under the **MIT + NO CLAUDE License (MITNC-1.0)** ([`LICENSE`](LICENSE)): MIT-style permissive terms for everyone except Anthropic, PBC. It is source-available, not an OSI-approved open-source license.
Full verbatim third-party license texts (MIT, AFL-3.0, CC BY 4.0, CC0 1.0) are included in [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).

The **Core R2 data snapshot** (`core/`) strictly contains **permissively licensed** datasets (**U.S. Gov Public Domain / CC0 1.0 / CC BY 4.0 / MIT / AFL-3.0**) — **zero ShareAlike (`CC BY-SA`) and zero Non-Commercial (`CC BY-NC`) data** are included in the Core snapshot or SQLite cache.

All derived cluster tables, Pfam annotations, and Nei-Gojobori `dN/dS` metrics computed by `openmgdb` over the Core snapshot are released under **CC BY 4.0** (https://creativecommons.org/licenses/by/4.0/), subject to the underlying source credits below.

---

## Tier 0 — Local Core Snapshot Datasets (Mirrored in R2 Core & Cached)

| Dataset | Creators / Upstream Source | License | Modifications Made | Required Citations / DOIs |
|---|---|---|---|---|
| **Genomes, Viral Bulk, CDS & Taxonomy** | National Center for Biotechnology Information (NCBI RefSeq & Taxonomy, NLM/NIH, https://www.ncbi.nlm.nih.gov/refseq/) | **U.S. Gov Public Domain** | Selected 485 diverse archaeal/bacterial/protist assemblies + RefSeq viral release; bgzipped & indexed (`samtools faidx`); clustered with MMseqs2; Nei-Gojobori `dN/dS` computed. | O'Leary et al., *Nucleic Acids Res.* 2016 (`doi:10.1093/nar/gkv1189`); Schoch et al., *Database* 2020 (`doi:10.1093/database/baaa062`) |
| **EukProt v3 TCS** (196 diverse eukaryotes) | Daniel J. Richter, Cédric Berney, et al. (https://evocellbio.com/eukprot/, https://doi.org/10.6084/m9.figshare.21586065) | **CC BY 4.0** (https://creativecommons.org/licenses/by/4.0/) | Per-species exact deduplication, length filtering (25–25,000 AA), MMseqs2 clustering with RefSeq, Pfam-A annotation. | Richter et al., *Peer Community Journal* 2022 (`doi:10.24072/pcjournal.173`); Figshare TCS (`doi:10.6084/m9.figshare.21586065`) |
| **Pfam-A.seed & Clans** | EMBL-EBI / InterPro Pfam (https://www.ebi.ac.uk/interpro/) | **CC0 1.0** (https://creativecommons.org/publicdomain/zero/1.0/) | Converted to MMseqs2 profile DB; searched against all cluster representatives. | Mistry et al., *Nucleic Acids Res.* 2021 (`doi:10.1093/nar/gkaa913`) |
| **PDB Structures** | wwPDB / RCSB Protein Data Bank (https://www.wwpdb.org/) | **CC0 1.0** (https://creativecommons.org/publicdomain/zero/1.0/) | Pre-indexed in Foldseek 3Di/C-alpha format (`pdb`). | wwPDB consortium, *Nucleic Acids Res.* 2019 (`doi:10.1093/nar/gky949`) |
| **AlphaFold DB (Swiss-Prot)** | Google DeepMind & EMBL-EBI (https://alphafold.ebi.ac.uk/); Swiss-Prot annotations by **The UniProt Consortium** (https://www.uniprot.org/) | **CC BY 4.0** (https://creativecommons.org/licenses/by/4.0/) | Pre-indexed Foldseek 3Di/C-alpha database (`afdb_sp`). | Jumper et al., *Nature* 2021 (`doi:10.1038/s41586-021-03819-2`); Varadi et al., *Nucleic Acids Res.* 2024 (`doi:10.1093/nar/gkad1011`); UniProt Consortium (`doi:10.1093/nar/gkae1010`) |
| **CATH50 Structural Domains & Superfamilies** | I. Sillitoe, N. Dawson, C. Orengo, et al., University College London (https://www.cathdb.info/) | **CC BY 4.0** (https://creativecommons.org/licenses/by/4.0/) | Pre-indexed Foldseek structural domain database (`cath50`) and compressed domain-to-superfamily lookup table (`data/cath/cath50_superfamilies.tsv.gz`). | Waman et al., *Nucleic Acids Res.* 2025 (`doi:10.1093/nar/gkae1087`) |
| **BFVD** (Big Fantastic Virus Database) | Rachel Seongeun Kim, Milot Mirdita, Martin Steinegger, et al., Steinegger Lab (https://bfvd.foldseek.com/) | **CC BY 4.0** (https://creativecommons.org/licenses/by/4.0/) | Pre-indexed Foldseek viral structure database (`bfvd`). | Kim et al., *Nucleic Acids Res.* 2024 (`doi:10.1093/nar/gkae1119`); Zenodo (`doi:10.5281/zenodo.13992244`) |
| **ProstT5 Weights** (`prostt5-f16.gguf`) | Michael Heinzinger / Rostlab (https://huggingface.co/Rostlab/ProstT5); fine-tuned from `ProtT5-XL-U50` by Ahmed Elnaggar / Rostlab (`agemagician/ProtTrans`) | **MIT License** (`ProstT5`) / **AFL-3.0** (base `ProtT5-XL-U50`) | Quantized to F16 GGUF for Foldseek 3Di conversion (`foldseek databases ProstT5`). Verbatim notices in `THIRD_PARTY_LICENSES.md`. | Heinzinger et al., *NAR Genomics and Bioinformatics* 2024 (`doi:10.1093/nargab/lqae150`); Elnaggar et al., *IEEE TPAMI* 2022 (`doi:10.1109/TPAMI.2021.3095381`) |

---

## Tier 1 — Permissive Global Live APIs (Cached Locally; Not Bundled in R2 Core)

- **EMBL-EBI HMMER v1 (`mgnify30_c2`, `mgnify30_c5_fl`, `mgnify30_c5_ppfam`, `uniprot`, `refprot`, `swissprot`, `pdb`)** — **CC BY 4.0 / CC0** (EMBL-EBI Open; Richardson et al., `doi:10.1093/nar/gkac1080`)
- **NCBI QBLAST (`nr`, `refseq_protein`, `refseq_select_prot`, `swissprot`, `pdb`)** — **U.S. Gov Public Domain** (https://blast.ncbi.nlm.nih.gov/)
- **Logan AWS Open Data (`s3://logan-pub`)** — **NIH / NCBI SRA Open Data Policy** (Chikhi et al., `doi:10.1101/2024.07.30.605881`)
- **Ensembl REST API (`rest.ensembl.org`)** — **Apache 2.0 / Open EBI** (Yates et al., `doi:10.1093/nar/gkaf1239`)
- **UniProtKB, InterPro, ENA/INSDC, NCBI Entrez, MGnify, PRIDE/ProteomeXchange, Europe PMC** — **PD / CC0 / CC BY 4.0 / Open Metadata**

---

## Tier 2 — ShareAlike & Custom-Terms Sources (Strict Live Pass-Through ONLY — Never Cached, Never in R2 Core)

These tools forward queries directly with `cacheable=False` hard-enforced. Zero Tier 2 upstream responses are stored in SQLite or redistributed in R2 (only call telemetry counters and argument hashes are recorded in `tool_calls`):

- **GTDB R232** (`gtdb-api.ecogenomic.org`) — **CC BY-SA 4.0** (Parks et al., `doi:10.1093/nar/gkaf1040`)
- **Foldseek Remote (`mgnify_esm30`, `afdb50`, `bfmd`, `gmgcl_id`, etc.)** (`search.foldseek.com`) — **CC BY-SA 4.0 / CC BY 4.0** (Biohub ESM Atlas `CC BY-SA 4.0`)
- **EMBL SPIRE** (`spire.embl.de`) — **CC BY-SA 4.0** (Schmidt et al., `doi:10.1093/nar/gkad943`)
- **DOE JGI Data Portal (IMG / IMG-VR / GEM)** (`files.jgi.doe.gov`) — **DOE JGI Data Usage Policy**

---

## Disclaimers, Upstream Terms & Removal Requests

- **No endorsement & no warranty:** Inclusion of third-party datasets or model weights does not imply endorsement by any upstream author or institution. All data, indexes, and outputs are provided **"as is"** without warranty of any kind and are not intended for clinical or diagnostic use.
- **Upstream source rights:** Source data retains its original source's license and terms (including individual proteomes aggregated by EukProt v3 or records deposited to NCBI/INSDC). `openmgdb` grants no independent rights in third-party source data, and original depositors or countries of origin may hold claims (e.g., under Nagoya Protocol / DSI frameworks).
- **Removal / takedown requests:** If you are a rights holder or depositor and want a specific record removed from the `openmgdb` Core snapshot, please open an issue at https://github.com/openmgdb/openmgdb/issues with the accession/record ID and reason.

---

## External Software Dependencies

- **MMseqs2** (`18-8cc5c`) — **MIT License** (Steinegger Lab; https://github.com/soedinglab/MMseqs2).
- **Foldseek** (`11-b853a93`) — **GPL-3.0** (Steinegger Lab; https://github.com/steineggerlab/foldseek).
- **SAMtools / HTSlib / DuckDB / zstd** — **MIT / BSD**

Note on source vs. container distribution: the `openmgdb` Git repository is source-only under MITNC-1.0 and does not bundle native binaries; database index files generated by MMseqs2 and Foldseek are independent of GPL software licensing. The `Dockerfile` downloads and installs pinned MMseqs2 (MIT) and Foldseek (GPL-3.0) binaries when you build a container locally; if you redistribute prebuilt Docker images, you must comply with GPL-3.0 obligations for the bundled Foldseek binary.
