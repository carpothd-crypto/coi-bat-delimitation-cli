# coi-bat-delimitation-cli

> **Reproducible CLI pipeline for Sanger *COI* curation, Maximum Likelihood phylogenetics, and dual species delimitation (GMYC + mPTP) in Neotropical bats**  
> *(Versión en español / Manual didáctico paso a paso: [README_ES.md](README_ES.md))*

[![License: MIT (code)](https://img.shields.io/badge/Code%20License-MIT-blue.svg)](LICENSE)
[![License: CC BY 4.0 (data/docs)](https://img.shields.io/badge/Data%20%26%20Docs-CC--BY--4.0-lightgrey.svg)](LICENSE)
[![Open Science: Diamond OA / PCJ ready](https://img.shields.io/badge/Open%20Science-FAIR%20%7C%20PCJ%20Ready-brightgreen.svg)](CITATION.cff)

---

## Overview

`coi-bat-delimitation-cli` is a modular, resumable command-line workflow (Bash, Python 3, R) developed to re-analyze mitochondrial *COI* barcodes across **15 Neotropical bat genera** (**9,011 aligned sequences**, **606–657 bp**, **29 curated Sanger samples**). It enforces four automated quality-control gates to prevent common pitfalls in single-locus DNA barcoding:

1. **QC 1 · Sanger & NUMT Integrity:** Mott M1 trimming (`0.001` ≈ Q30) in `sangeranalyseR` + Vertebrate Mitochondrial translation verification (**Genetic Code Table 2**, `0` N, `0` internal stops).
2. **QC 2 · Taxonomic Hygiene:** Word-boundary (`\b`) synonym exclusion filters in `config/generos_outgroups.tsv` (removing *Vampyriscus*, *Tonatia*, and *Dermanura*/*Enchisthenes*/*Koopmania* from *Vampyressa*, *Lophostoma*, and *Artibeus sensu stricto*, respectively — `405` records removed) plus BOLD v5 API complementation.
3. **QC 3 · Coding-Frame Trim & Automatic NN `>15%` Outlier Filter:** Trims MAFFT alignments to Frame `+1` (`0` internal indels, `0` stops) and automatically removes GenBank contaminants exceeding `15%` minimum *p*-distance to their nearest ingroup neighbor (including duplicate contaminant haplotypes, while always protecting user samples).
4. **QC 4 · Dual Independent Delimitation & Branch Diagnostics:** Runs **IQ-TREE2** (`-m MFP -B 1000 --alrt 1000`) on unique haplotypes and validates **ultrametric `chronos` + GMYC** against clock-free **`mPTP --ml --multi`** alongside **normalized Kendall-Colijn distances** (`ML_ingroup` mean height normalized to `1.0`, $\lambda = 0$ and $\lambda = 1$).

---

## Workflow Map

```text
Raw Sanger (.ab1)                 GenBank (550–750 bp) + BOLD v5
       │                                         │
[01] sangeranalyseR (Mott 0.001)     [03] GenBank download + synonym filter + clean outgroup
       │                             [04] BOLD v5 complementation (optional)
[02] Table 2 NUMT audit                          │
       └──────────────────┬──────────────────────┘
                          ▼
               [05] MAFFT --auto alignment
                          │
               [02] Frame +1 trim · 0 indels/stops · NN >15% outlier filter · unique haplotypes
                          │
               [05] IQ-TREE2 (-m MFP -B 1000 --alrt 1000, rooted on outgroup)
                    ┌─────┴─────────────────────────────┐
                    ▼                                   ▼
     [05] mPTP --ml --multi              [06] Outgroup prune + d < 1e-5 collapse
          (--minbr_auto, no outgroup)         chronos (strict / correlated / relaxed)
          [Clock-free validator]              Normalized Kendall-Colijn (λ=0, λ=1)
                    │                         GMYC single-threshold (splits)
                    └───────────────┬───────────────────┘
                                    ▼
               [07] Master Tables (.csv/.md) + Vector Figures (.svg/.pdf/.png)
```

---

## Installation

### Option 1: Conda / Mamba (Recommended)
```bash
git clone https://github.com/OWNER/coi-bat-delimitation-cli.git
cd coi-bat-delimitation-cli

# 1. Create environment with exact validated CLI & CRAN tool versions
conda env create -f env/environment.yml
conda activate coi-bat-delimitation-cli

# 2. Install Bioconductor (sangeranalyseR 1.20.0, Biostrings 2.78.0) and splits/treespace
Rscript env/install_r_deps.R
```

### Validated Tool Versions (Ubuntu WSL)
* **CLI binaries:** `MAFFT 7.525`, `IQ-TREE2 2.0.7`, `mPTP 0.2.5`, `Python 3.14.4`, `R 4.5.2`
* **R packages:** `ape 5.8.1`, `phangorn 2.12.1`, `splits 1.0.20`, `treescape 1.10.19` (or `treespace`), `sangeranalyseR 1.20.0`, `Biostrings 2.78.0`, `ggplot2 4.0.2`, `svglite 2.2.2`, `patchwork 1.3.2`, `ggrepel 0.9.7`, `scales 1.4.0`

---

## Quickstart: Offline `--demo` Mode (< 2 minutes)

Verify your entire installation offline on the bundled **`Glyphonycteris` + sample `58co`** dataset (`18` sequences: 15 GenBank + 1 BOLD v5 `ABGYH020-12` + `58co` + outgroup *Trinycteris nicefori* `EU097060`):

```bash
./scripts/run_pipeline.sh --demo
```

Expected outputs in `demo_output/glyphonycteris/`:
* `glyphonycteris_audit_numts.csv` (`18/18` sequences with `0` stops under Table 2)
* `glyphonycteris_bloque_coi.fas` (`18` seqs × `654 bp`, `0` indels, `0` stops) and `outliers_excluidos.csv` (`0` outliers)
* `glyphonycteris_ml.treefile` (`HKY+F+G4`; `58co` sister to *G. sylvestris* `KX910802` with `SH-aLRT / UFBoot ≈ 97.7 / 88`)
* `glyphonycteris_mptp_multi.txt`, `glyphonycteris_kendall_colijn.csv`, `glyphonycteris_resumen_chronos_gmyc.csv`

---

## Running Full Genera or Batches

```bash
# Inspect all 15 configured genera, approved outgroups, and taxonomic exclusion rules
./scripts/run_pipeline.sh --list

# Run a single genus (downloads GenBank COI + outgroup -> MAFFT -> IQ-TREE2 -> mPTP -> chronos/KC/GMYC)
./scripts/run_pipeline.sh --genus Saccopteryx --threads 6

# Run a full batch (Piloto, 1, 2, or 3) integrating your own curated FASTA
./scripts/run_pipeline.sh --lote 1 --own-fasta path/to/consensos_curados.fas --threads 6

# Optional: complement a low-coverage genus with public BOLD v5 records
python3 scripts/04_consulta_bold_v5.py --taxon Glyphonycteris --dir work/glyphonycteris --prefix glyphonycteris

# Regenerate vector figures (SVG, PDF, 300 dpi PNG) into results/figuras/
for s in scripts/07_generar_tablas_figuras/fig*.R; do Rscript "$s"; done
```

*(Tip: Export `NCBI_EMAIL` and/or `NCBI_API_KEY` in your shell to increase NCBI Entrez rate limits.)*

---

## Repository Structure

```text
coi-bat-delimitation-cli/
├── README.md                              # English overview & quickstart
├── README_ES.md                           # Spanish step-by-step didactic terminal manual
├── LICENSE                                # Dual license: MIT (code) / CC-BY-4.0 (data & docs)
├── CITATION.cff                           # Machine-readable citation metadata (GitHub + Zenodo)
├── .gitignore
├── config/
│   └── generos_outgroups.tsv              # Master config for 15 genera, outgroups & synonym filters
├── env/
│   ├── environment.yml                    # Conda environment with exact validated versions
│   └── install_r_deps.R                   # Installer for Bioconductor & R-Forge/CRAN R packages
├── scripts/
│   ├── run_pipeline.sh                    # Master CLI orchestrator (--demo, --list, --genus, --lote)
│   ├── 01_ensamblaje_sanger.R             # Sanger .ab1 assembly (Mott M1) + per-sample audit
│   ├── 02_auditoria_traduccion_numts.py   # Table 2 NUMT audit, Frame +1 trim, NN >15% outlier filter
│   ├── 03_descarga_curaduria_genbank.py   # GenBank COI harvesting, synonym filter & clean outgroup
│   ├── 04_consulta_bold_v5.py             # BOLD Systems v5/v4 public API complementation
│   ├── 05_filogenia_ml_mptp.sh            # MAFFT -> trim/filter -> IQ-TREE2 -> mPTP --ml --multi
│   ├── 06_chronos_kc_gmyc.R               # chronos + normalized Kendall-Colijn + GMYC + mPTP join
│   └── 07_generar_tablas_figuras/         # Master table builder + Fig 1–4 publication R scripts
├── demo_data/                             # Offline demo dataset (Glyphonycteris + 58co)
├── results/
│   ├── tabla_maestra_15_generos.{csv,md}  # 15-genus comparative table (2015 307 bp vs. 2026 ~650 bp)
│   ├── tabla_29_muestras_curadas.{csv,md} # Individual-level audit of all 29 curated bat vouchers
│   └── figuras/                           # Vector figures Fig1–Fig4 (.svg, .pdf, .png 300 dpi)
└── docs/
    ├── manuscript_code_map.md             # Exact manuscript section/table/figure-to-code mapping
    └── multilocus_extension.md            # Bilingual CLI guide for CytB + nuclear loci (AMAS/ASTRAL/BPP)
```

---

## Documentation & Extensions

* **Spanish didactic manual:** [README_ES.md](README_ES.md)
* **Manuscript-to-code traceability map:** [docs/manuscript_code_map.md](docs/manuscript_code_map.md)
* **Multilocus scaling guide (`CytB`, `Rag2`, nuclear introns with `AMAS`, `IQ-TREE2 --gcf/--scf`, `ASTRAL`, `BPP`):** [docs/multilocus_extension.md](docs/multilocus_extension.md)

## License & Citation

* **Code (`scripts/`, `env/`, `config/`):** [MIT License](LICENSE)
* **Data, tables, figures, and documentation (`results/`, `demo_data/`, `docs/`, `README*.md`):** [CC-BY-4.0](LICENSE)
* **Citation:** See [CITATION.cff](CITATION.cff) (ready for GitHub "Cite this repository" and Zenodo DOI archiving).
