# nanopore-mock-metagenomics

![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)
![Bash](https://img.shields.io/badge/Bash-pipeline-4EAA25?logo=gnubash&logoColor=white)
![R](https://img.shields.io/badge/R-statistics-276DC3?logo=r&logoColor=white)
![Data: ENA](https://img.shields.io/badge/data-ENA%20API-orange)

A small, laptop-friendly **Oxford Nanopore shotgun-metagenomics pipeline** that
classifies reads from two ZymoBIOMICS mock communities and **benchmarks the
result against the known composition**. It covers the full path from public raw
reads to statistics: ENA download → read QC → Kraken2/Bracken → alpha/beta
diversity, compositional (CLR) analysis and PERMANOVA in R.

Runtime on a 4-core / 16 GB laptop: **~30–60 min**, most of it the one-time
download of the 6 GB Kraken2 database.

## Why a mock community?

A mock community is a mixture of known bacteria in known proportions, so every
number the pipeline produces can be checked against the truth:

| Run | ENA accession | Community | Expected composition |
|-----|---------------|-----------|----------------------|
| EVEN | [ERR3152364](https://www.ebi.ac.uk/ena/browser/view/ERR3152364) | Zymo-EVEN, GridION | 8 bacteria × 12 % (+ 2 yeasts × 2 %) |
| LOG  | [ERR3152366](https://www.ebi.ac.uk/ena/browser/view/ERR3152366) | Zymo-LOG, GridION  | 8 bacteria from 89.1 % down to 0.000089 % |

Data: Nicholls *et al.* (2019) *GigaScience* 8:giz043. The expected values are
in [`resources/zymo_expected.tsv`](resources/zymo_expected.tsv).

## Pipeline

| Step | Script | Tools | Output |
|------|--------|-------|--------|
| 1. Setup & download | `scripts/01_setup_and_download.sh` | conda/mamba, ENA Portal API, S3 listing API, curl | conda envs, first *N* reads of each run, Kraken2 Standard-8 DB |
| 2. QC | `scripts/02_run_analysis.sh` | NanoPlot | read length / quality report |
| 3. Replicates | 〃 | seqkit sample | *N_REPS* random sub-samples per run |
| 4. Classification | 〃 | Kraken2 → Bracken (genus) | per-replicate abundance |
| 5. Merge | 〃 | awk | `results/genus_counts_long.tsv` |
| 6. Statistics | `scripts/03_statistics.R` | R: vegan, ggplot2 | figures + tables |
| 7. Summary | `scripts/summarize_results.sh` | bash/awk | `showcase/SUMMARY.md` (generated) |

```
ENA API ──► 50k reads/run ──► NanoPlot
                         └─► 5 sub-samples ──► Kraken2 ──► Bracken ──► counts table ──► R:
                                                                   composition · accuracy vs truth
                                                                   alpha (Shannon, Wilcoxon)
                                                                   beta (Bray–Curtis PCoA, PERMANOVA)
                                                                   CLR + PCA (Aitchison)
```

### Statistics performed

* **Filtering** by prevalence (≥ 20 % of samples) and abundance (≥ 0.01 %).
* **Accuracy**: observed vs. expected abundance of the 8 mock bacteria.
* **Alpha diversity**: richness, Shannon, Simpson; EVEN vs. LOG with the
  Wilcoxon rank-sum test.
* **Beta diversity**: Bray–Curtis dissimilarity, PCoA, PERMANOVA (`adonis2`).
* **Compositional analysis**: centred log-ratio (CLR) transform, PCA,
  PERMANOVA on Aitchison distance.

> **Caveat.** The replicates are random sub-samples of the *same* sequencing run
> (technical replicates). They show how stable the classification is, but they
> are not independent biological samples, so the p-values illustrate the method
> rather than prove a biological effect.

## Results

Run on a laptop (WSL2, 12 threads) with 50 000 reads per community, 5 sub-samples
of ~25 000 reads each, Kraken2 Standard-8 (build 2025-04-02). Full,
code-generated table: [`showcase/SUMMARY.md`](showcase/SUMMARY.md).

| Metric | EVEN | LOG |
|--------|-----:|----:|
| Mean read length / N50 | 4 212 / 5 348 nt | 4 563 / 5 390 nt |
| Mean read quality (2019 chemistry) | Q9.9 | Q9.6 |
| Reads classified by Kraken2 | 83.8 % | 88.0 % |
| Classified reads that hit the 8 expected genera | 99.3 % | 99.8 % |
| Shannon index (median) | 2.03 | 0.31 |

* **Specificity is excellent**: >99 % of classified reads land on the eight
  bacteria that are really in the tube; the remainder is mostly closely related
  Enterobacteriaceae (*Shigella*, *Citrobacter*, *Klebsiella*) and a trace of
  human DNA.
* **Abundance has a systematic bias** (EVEN: mean absolute error 4.3 percentage
  points vs. 12.5 % per genus). Gram-positive *Bacillus*, *Listeria* and
  *Limosilactobacillus* are over-represented, Gram-negative *Pseudomonas*,
  *Escherichia* and *Salmonella* under-represented. A bias in this direction is
  typical of DNA-extraction and genome-size effects in mock-community studies
  and is not a pipeline error.
* **Detection limit**: in the LOG community the dominant genera and *Bacillus*
  (0.9 %) are recovered well. At 0.09 % *Salmonella* is still accurate while
  *Escherichia* is under-estimated. Genera at 0.009 % and below are missed, and
  *Enterococcus* is over-called (0.2 % vs. 0.0009 % expected), most likely reads
  mis-assigned from relatives. At ~25 000 reads per replicate this is the
  expected limit.
* **Diversity statistics** separate the communities cleanly: Shannon EVEN > LOG
  (Wilcoxon p = 0.012), Bray–Curtis PERMANOVA R² = 1.00 (p = 0.008), Aitchison
  (CLR) PERMANOVA R² = 0.93 (p = 0.012).

| | |
|---|---|
| ![composition](showcase/figures/01_composition.png) | ![accuracy](showcase/figures/02_accuracy_vs_expected.png) |
| ![alpha](showcase/figures/03_alpha_diversity.png) | ![CLR PCA](showcase/figures/05_pca_clr.png) |

## Requirements

* Linux, or Windows 10/11 with **WSL2 (Ubuntu)**.
* [Miniforge](https://github.com/conda-forge/miniforge) (conda + mamba).
* ~15 GB free disk space (database: 6 GB download, 8 GB unpacked), ≥ 8 GB RAM.
* Internet connection for the first run.

## Installation

```bash
# Windows only: in PowerShell run `wsl --install -d Ubuntu`, restart, open Ubuntu.
# Inside Linux/WSL:
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b && ~/miniforge3/bin/conda init bash && exec bash

git clone https://github.com/koncevojdanila10-source/nanopore-mock-metagenomics.git
cd nanopore-mock-metagenomics
```

Keep the project in the Linux home folder (`~/`), not under `/mnt/c/...`: it is
much faster and avoids problems with non-ASCII Windows paths.

## Usage

```bash
bash run_all.sh                          # everything, with a log in logs/
# or step by step:
bash scripts/01_setup_and_download.sh
bash scripts/02_run_analysis.sh
conda run -n nmeta-r Rscript scripts/03_statistics.R results resources/zymo_expected.tsv
bash scripts/summarize_results.sh
```

Every step skips work that is already done, so an interrupted run can simply be
restarted. All parameters live in [`config.sh`](config.sh) and can be
overridden from the command line:

```bash
THREADS=8 N_READS=20000 N_REPS=10 bash run_all.sh
KRAKEN_DB_URL=https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08gb_20250402.tar.gz bash run_all.sh  # pin DB
```

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `N_READS` | 50000 | reads streamed from the start of each ENA run |
| `N_REPS` | 5 | sub-samples per run |
| `SUBSAMPLE_FRACTION` | 0.5 | fraction of reads in each sub-sample |
| `THREADS` | 4 | CPU threads |
| `KRAKEN_DB_URL` | *(empty)* | empty = newest Standard-8 build found via the S3 API |
| `KRAKEN_MMAP` | 1 | `--memory-mapping`, so the DB does not have to fit in RAM |
| `BRACKEN_LEVEL` | G | genus (`S` for species) |
| `DATA_DIR` | `./data` | where reads and the database go (keep it outside OneDrive/Dropbox) |

## Repository structure

```
├── run_all.sh                     # end-to-end runner
├── config.sh                      # all parameters
├── envs/                          # conda environments (tools, R)
├── resources/zymo_expected.tsv    # known mock composition (ground truth)
├── scripts/
│   ├── 01_setup_and_download.sh   # envs, ENA reads, Kraken2 DB
│   ├── 02_run_analysis.sh         # NanoPlot, seqkit, Kraken2, Bracken
│   ├── 03_statistics.R            # diversity, accuracy, CLR, PERMANOVA
│   └── summarize_results.sh       # builds showcase/SUMMARY.md
├── showcase/                      # small curated outputs (committed)
├── data/      (ignored)           # reads + database
└── results/   (ignored)           # all generated outputs
```

## License

MIT — see [LICENSE](LICENSE).
