# CRISPR screening data analysis

A computational workflow for pooled CRISPR screen sequencing data. It extracts sgRNA spacer sequences from raw FASTQ files, quantifies sgRNA abundance with [MAGeCK](https://sourceforge.net/p/mageck/), runs every directional pairwise enrichment/depletion comparison defined by your sample metadata, and generates quality-control plots and summary reports with [MAGeCKFlute](https://bioconductor.org/packages/MAGeCKFlute/).

Everything you need is in this README. The `docs/` folder holds the same information in separate files for reference and can be ignored.

---

## Contents

- [What this workflow does](#what-this-workflow-does)
- [Quick start](#quick-start)
- [Installation](#installation)
- [Input files](#input-files)
- [Running the analysis step by step](#running-the-analysis-step-by-step)
- [Output files](#output-files)
- [Analysing the complete dataset](#analysing-the-complete-dataset)
- [Quality thresholds](#quality-thresholds)
- [Troubleshooting and notes](#troubleshooting-and-notes)
- [Citation](#citation)
- [License](#license)

---

## What this workflow does

```
  Raw FASTQ                    meta.data.csv
       │                             │
       ▼                             │
  ┌──────────┐                       │
  │ cutadapt │  extract sgRNA        │
  │   (R1)   │  spacer sequences     │
  └────┬─────┘                       │
       │  cutadapt/*.trm.fq.gz       │
       ▼                             ▼
  ┌──────────────────────────────────────┐
  │        screening_run_all.py          │
  │  - all pairwise group comparisons    │
  │  - generates commands.sh + run.slurm │
  └────────────────┬─────────────────────┘
                   │  (parallel, per comparison)
                   ▼
  ┌──────────────────────────────────────┐
  │              mageck.py               │
  │   count → test                       │
  │   writes run_flute.sh per comparison │
  └────────────────┬─────────────────────┘
                   ▼
  ┌──────────────────────────────────────┐
  │           postprocess.py             │
  │  - merge counts → all_samples.count  │
  │  - per-sample library QC             │
  │  - per-comparison MAGeCKFlute report │
  └──────────────────────────────────────┘
```

For `n` sample groups the pipeline generates `n × (n - 1)` directional comparisons. With the demo metadata (Input, Day7.5_Total, Day7.5_Tpex) that is 6 comparisons.

---

## Quick start

```bash
# 1. Clone the repository
git clone https://github.com/li1311139481/CRISPR-screening-data-analysis.git
cd CRISPR-screening-data-analysis
DIR=$(pwd)

# 2. Create the conda environment
conda env create -f environment.yml
conda activate crispr-screen-analysis

#    Confirm that `python` resolves into this environment. An unrelated
#    tool earlier in PATH can shadow it, and the pipeline would then run
#    under the wrong interpreter.
python -c "import sys; print(sys.executable)"

# 3. Run the demo on the 7 downsampled samples shipped in rawdata/
bash examples/demo_run.sh ${DIR}

# 4. Submit the generated job
sbatch run.slurm        # Slurm cluster
bash run.slurm          # no Slurm: run.slurm is plain bash

# Outputs: per-comparison directories TF_<groupA>.vs.<groupB>/,
#          all_samples.count.txt, library_qc_<sample>.pdf
```

To analyse your own data, replace `rawdata/` and `meta.data.csv` as described in [Input files](#input-files) before step 3.

---

## Installation

### Prerequisites

A Linux machine with **Miniconda** or **Anaconda**. If it is not installed:

```bash
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
# restart the shell, then:
conda config --add channels conda-forge
conda config --add channels bioconda
conda config --set channel_priority flexible
```

**Slurm** is optional. It is used when available, and the generated `run.slurm` also runs as a plain bash script without it.

### Create the environment

```bash
conda env create -f environment.yml
conda activate crispr-screen-analysis
```

The environment pins the versions used to produce `expected_results/`:

| Software | Version |
|---|---|
| Python | 3.10 |
| MAGeCK | 0.5.9.5 |
| R | 4.4 |
| MAGeCKFlute | 2.9.0 |
| clusterProfiler | 4.14.0 |
| org.Mm.eg.db | 3.20.0 |
| cutadapt, GNU parallel | unpinned |

Python packages: `pandas`, `numpy`, `matplotlib`, `scipy`. R packages: `ggplot2`, `dplyr`, `data.table`, `scales`, `MAGeCKFlute`, `clusterProfiler`, `org.Mm.eg.db`. All of them are declared in `environment.yml`.

If MAGeCKFlute fails to install through conda, install it from Bioconductor instead:

```bash
Rscript -e 'BiocManager::install("MAGeCKFlute")'
```

`requirements.txt` is a lightweight alternative when you only need the Python components and prefer to manage MAGeCK and R yourself.

### Verify the installation

```bash
cutadapt --version
mageck --version                                                 # 0.5.9.5
parallel --version
python -c "import pandas; print('pandas', pandas.__version__)"
Rscript -e 'library(MAGeCKFlute); message("OK")'
```

---

## Input files

### Project directory layout

The pipeline expects a project directory containing `rawdata/` and a metadata file. The repository itself is a valid project directory, which is why `${DIR}` can be `$(pwd)`.

```text
project/
├── rawdata/
│   ├── S1/
│   │   └── S1_1.fq.gz
│   ├── S2/
│   │   └── S2_1.fq.gz
│   └── ...                          # one subdirectory per sample
└── meta.data.csv
```

### Raw FASTQ files

Three rules, all mandatory:

1. **One subdirectory per sample** under `rawdata/`.
2. **The subdirectory name equals the sample's `sample_number`** in the metadata file (`S1`, `S2`, …).
3. **The file name is `<sample_number>_1.fq.gz`**. Only the R1 file is read; R2 is not used by this workflow.

Why the names matter: `run_cutadapt.sh` derives the trimmed file name from the input file name, producing `cutadapt/<sample_number>_1.trm.fq.gz`, and `screening_run_all.py` afterwards looks up those trimmed files using the `sample_number` column of the metadata. If the file name and the metadata disagree, the downstream step stops with a missing-file error.

The adapter sequence, `TTGTGGAAAGGACGAAACACCG...GTTTTAGAGCTAGAAATAGCAA`, targets the vector backbone used in this protocol. Adjust it in `scripts/run_cutadapt.sh` if you use a different backbone.

> **Note:** the files in `rawdata/` are **downsampled demo data** (about 800,000 reads per sample) so the example runs quickly. Replace them with full-size data for a real analysis.

### Metadata file — `meta.data.csv`

Three required columns:

| Column | Description | Example |
|---|---|---|
| `sample_name` | Biological replicate label used by MAGeCK | `Day7.5_Tpex_1` |
| `sample_number` | Sample ID; must match the `rawdata/` subdirectory and FASTQ prefix | `S6` |
| `group_name` | Biological group; every group is compared against every other group | `Day7.5_Tpex` |

Example — the 7-sample metadata used by the demo:

```csv
sample_name,sample_number,group_name
Input_1,S1,Input
Input_2,S2,Input
Day7.5_Total_1,S3,Day7.5_Total
Day7.5_Total_2,S4,Day7.5_Total
Day7.5_Total_3,S5,Day7.5_Total
Day7.5_Tpex_1,S6,Day7.5_Tpex
Day7.5_Tpex_2,S7,Day7.5_Tpex
```

Replicates of the same group share a `group_name`. Every pair of distinct groups becomes two directional comparisons (A vs B and B vs A), so three groups produce 6 comparisons.

### Gene grouping reference — `meta.data_all.csv`

`meta.data_all.csv` contains the sample grouping for the **complete dataset reported in the accompanying paper**: 22 samples spread over two time points (Day 7.5 and Day 12) and their sorted populations — Total, Tpex, Tex, Texeff-like(-fb) and Texterm(-fb) — plus the Input library. It uses the same three columns and is included so readers can see the full experimental design.

It is a reference file, not the file the pipeline reads. `meta.data.csv` is what the scripts load by default, and in this repository it covers only the 7 samples that have FASTQ files in `rawdata/`. To analyse the full dataset, follow [Analysing the complete dataset](#analysing-the-complete-dataset).

### sgRNA library file — `config/TF_library.csv`

Three comma-separated columns, **no header row**:

```csv
MEM.mAebp1.g1101,TATGCCAGGAGTACCGCGAT,Aebp1
MEM.mAebp1.g1102,GATGTACACCAATGGCTACG,Aebp1
MEM.mAebp1.g1103,TGGACACCCGAAGGACAACT,Aebp1
```

The bundled `config/TF_library.csv` describes the transcription-factor library used in this study: **3,560 sgRNAs targeting 815 mouse transcription factors, plus 300 non-targeting controls**. Replace it with your own library annotation before running your own screen.

### Control sgRNA file — `config/TF_library_control_id.txt`

A single column with header `Name`, listing the non-targeting control sgRNA IDs. Every ID must also appear in the first column of the library file.

```text
Name
Neg_control_1
Neg_control_2
...
```

These IDs are passed to `mageck test` as `--control-sgrna` and are used to calibrate the null distribution.

---

## Running the analysis step by step

The demo script `examples/demo_run.sh` performs steps 1 and 2 in one call. Run the steps individually when you want more control.

### Step 1 — Extract sgRNA spacers with cutadapt

```bash
DIR=/path/to/project
bash scripts/run_cutadapt.sh ${DIR}          # threads chosen automatically
bash scripts/run_cutadapt.sh ${DIR} 8        # or request a specific count
```

The script reads `rawdata/*/*_1.f*q.gz`, extracts the spacer between the two adapter flanks, and writes `cutadapt/<sample_number>_1.trm.fq.gz`.

The thread count defaults to a budget of **the smaller of 16 and half the available CPUs**, so a run does not monopolise a shared machine. A larger value is lowered to the budget; a smaller one is kept.

### Step 2 — Generate and run all pairwise MAGeCK comparisons

```bash
python3 scripts/screening_run_all.py \
    -d ${DIR} \
    -l config/TF_library.csv \
    -c config/TF_library_control_id.txt \
    -p 8 \
    -n TF \
    --with-postprocess \
    --submit
```

| Flag | Description |
|---|---|
| `-d` | Project directory containing `cutadapt/` |
| `-l` | sgRNA library annotation (CSV) |
| `-c` | Control sgRNA ID list |
| `-m` | Metadata CSV path (default: `DIR/meta.data.csv`) |
| `-n` | Prefix for result directory names |
| `-p` | Number of concurrent MAGeCK jobs. `mageck count`/`test` have no threading option, so each job is single-threaded and this is also the thread count. Lowered to the thread budget if larger |
| `--with-postprocess` | After count/test, also merge counts, run library QC and generate MAGeCKFlute reports |
| `--submit` | Run the job automatically: submits with `sbatch` when Slurm works, otherwise runs `run.slurm` with `bash` |
| `--nodelist` | Slurm nodelist (e.g. `node2`) |
| `--partition` | Slurm partition (omit for the cluster default) |
| `--python` | Interpreter embedded in the generated commands (default: the interpreter running the script, i.e. `sys.executable`) |
| `--mageck-wrapper` | Path to `mageck.py` (default: auto-detect) |

The script writes `commands.sh` and `run.slurm` and, if `--submit` is given, submits the job. A comparison that already has `VolcanoView.pdf` is skipped, so an interrupted run can be restarted safely without recomputing finished comparisons.

> **Tip:** always call the scripts with an explicit `python3`. On some servers an unrelated tool earlier in `PATH` provides a `python` that is still Python 2, and the script then fails with a `SyntaxError` on its first type annotation. The `--python` option is only needed when the interpreter's absolute path is not visible on the compute nodes.

#### Running without Slurm

Apart from its `#SBATCH` comment lines, `run.slurm` is an ordinary bash script:

```bash
bash run.slurm
```

This runs the same two stages as a Slurm submission. Doing it by hand is equivalent:

```bash
# 1) MAGeCK count/test (GNU parallel, -p jobs at a time)
parallel --jobs 8 < ${DIR}/commands.sh

# no GNU parallel? run sequentially
bash ${DIR}/commands.sh

# 2) post-processing (only when --with-postprocess was used)
python3 scripts/postprocess.py -d ${DIR} -n TF --qc --flute
```

`--submit` runs the job for you, choosing the mechanism automatically:

- **Slurm available and the submission succeeds** — the job is queued with `sbatch`.
- **`sbatch` missing from `PATH`** (workstation, local server, container) — a warning is printed and the same `run.slurm` is executed with `bash`.
- **`sbatch` present but the submission is rejected** (no partition, account or QOS problem, controller unreachable) — the reason is printed and the same `run.slurm` is executed with `bash`.

`run.slurm` is an ordinary bash script apart from its `#SBATCH` comment lines, so all three paths run exactly the same analysis. Without `--submit`, nothing is executed and the script only generates the two files.

### Step 3 — Inspect the results

Each comparison is written to a directory named `{prefix}_{treatment}.vs.{control}/`, for example `TF_Day7.5_Total.vs.Input/`. See [Output files](#output-files) for the full list.

### Step 4 — Re-generate figures on demand

`run.slurm` already produces every figure. To rebuild them later without rerunning MAGeCK:

**All-samples library QC** — one PDF per sample, written to the project root:

```bash
python3 scripts/plot_library_qc.py \
  -i ${DIR}/all_samples.count.txt \
  --all \
  -o ${DIR}/
```

**MAGeCKFlute report for every comparison:**

```bash
python3 scripts/postprocess.py -d ${DIR} -n TF --flute-only
```

Both commands overwrite existing PDFs, so there is no need to delete old output first.

For a single comparison, run that comparison's own generated script:

```bash
Rscript scripts/mageck_flute.R ${DIR}/TF_Day7.5_Total.vs.Input/ \
  Input_1,Input_2,Day7.5_Total_1,Day7.5_Total_2,Day7.5_Total_3 Day7.5_Total.vs.Input
```

---

## Output files

### Per comparison

Each of the `n × (n - 1)` comparisons gets its own directory with these files:

| File | Description |
|---|---|
| `*_count.count.txt` | Raw sgRNA count matrix |
| `*_count.count_normalized.txt` | Normalized count matrix |
| `*_count.countsummary.txt` | Mapping rate, total sgRNAs, zero-count sgRNAs, Gini index |
| `*_count.log` | MAGeCK count log |
| `*_test.gene_summary.txt` | Gene-level RRA statistics |
| `*_test.sgrna_summary.txt` | sgRNA-level statistics |
| `*_test.log` | MAGeCK test log |
| `*_gene_summary.csv` | Full gene summary with ENTREZID annotation |
| `*_mix_gene_summary.csv` | Unified positive/negative gene summary |
| `MapRatesView.pdf` | sgRNA mapping rate |
| `GiniIndexView.pdf` | Read distribution evenness |
| `MissedsgRNAView.pdf` | Missed sgRNA ratio |
| `VolcanoView.pdf` | Volcano plot — **also the completion marker** |
| `*_MAGeCKFlute_report.pdf` | Integrated report |
| `run_flute.sh` | The MAGeCKFlute command for this comparison |

### Project level

| File | Description |
|---|---|
| `all_samples.count.txt` | Merged sgRNA count table across all samples |
| `library_qc_<sample>.pdf` | Per-sample library QC: read-count KDE, skew ratio, Lorenz AUC |
| `commands.sh` | All MAGeCK commands, one per line |
| `run.slurm` | Job script wrapping `commands.sh` and post-processing |

### Reference output

`expected_results/` contains the complete output of the workflow run on the demo data: 6 comparison directories plus the 7 per-sample library QC plots. Diff a new run against it to confirm your installation reproduces the published results. These files are tracked on purpose and are exempt from the output-ignoring rules in `.gitignore`.

---

## Analysing the complete dataset

The full dataset behind the accompanying paper is deposited in GEO under accession **[GSE346314](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE346314)** — 22 samples: the Input library, Day 7.5 and Day 12 samples of the Total population, and the sorted Tpex, Tex, Texeff-like(-fb) and Texterm(-fb) populations. The repository ships only 7 downsampled samples so the demo stays small.

To run the workflow on the complete dataset:

**1. Download the FASTQ files** for the 22 samples from GSE346314. Only R1 files are used.

**2. Reorganise them into the layout the pipeline expects.** Create one subdirectory per sample under `rawdata/`, named with that sample's `sample_number` from `meta.data_all.csv` (`S1` … `S22`), and name each R1 file `<sample_number>_1.fq.gz`:

```text
rawdata/
├── S1/
│   └── S1_1.fq.gz
├── S2/
│   └── S2_1.fq.gz
├── ...
└── S22/
    └── S22_1.fq.gz
```

**3. Use the full metadata file.** The scripts read `meta.data.csv`, so point that name at the complete grouping:

```bash
cp meta.data_all.csv meta.data.csv
```

**4. Continue with the normal workflow** — [Step 1](#step-1--extract-sgrna-spacers-with-cutadapt) onwards. The pipeline now generates `22 × 21 = 462` directional comparisons. Consider raising `-p` for that many jobs.

> **Important:** the subdirectory name and the FASTQ prefix must both equal the `sample_number` value. This is the single most common reason a run fails at step 2 with a missing-file error.

---

## Quality thresholds

### Before you start

Confirm that every library meets the sequencing quality reference **Q30 > 85% of raw bases**. This is a manual pre-check performed outside the pipeline (for example with `fastp` or a Phred-based `awk` count); the scripts neither compute nor enforce it.

### Applied to each read

The thresholds that `run_cutadapt.sh` applies before `mageck count`:

| Stage | Threshold | Where |
|---|---|---|
| Adapter matching | Max error rate 10% against either flank (`-e 0.1`) | `scripts/run_cutadapt.sh` |
| Base quality | Phred < 20 trimmed from the 3′ end (`-q 20`) | `scripts/run_cutadapt.sh` |
| Flank requirement | Both flanks required, otherwise the read is discarded (`--discard-untrimmed`) | `scripts/run_cutadapt.sh` |
| Spacer length | Spacers < 10 nt after trimming are removed (`--minimum-length 10`) | `scripts/run_cutadapt.sh` |

The adapter is passed as a linked adapter (`-g`), so both flanking sequences must be present and the spacer between them is retained. This pre-filtering removes non-informative reads before they reach MAGeCK.

### After counting

Library quality *after* counting is reported, not judged, by the pipeline:

- `scripts/plot_library_qc.py` — per-sample read-count KDE, skew ratio and Lorenz AUC;
- MAGeCKFlute — mapping rate, missed sgRNA ratio and Gini index.

Both are descriptive. Apply your own acceptance criteria; typical published cut-offs are a skew ratio below 10 and a Lorenz AUC below 0.7.

---

## Troubleshooting and notes

| Symptom | Cause and fix |
|---|---|
| `SyntaxError` on the first type annotation | `python` on `PATH` is Python 2. Call the script with `python3`, and see the `--python` option |
| Missing-file error at step 2 | A `rawdata/` subdirectory or FASTQ prefix does not match `sample_number` in the metadata |
| `sbatch: command not found` | Slurm is absent. `--submit` detects this and runs `bash run.slurm` itself; you can also run it by hand |
| `sbatch: error: Invalid partition name specified` (or any other `sbatch` rejection) | The cluster refused the submission. `--submit` falls back to `bash run.slurm`; adjust `--partition` if you want Slurm to work |
| cutadapt says it is using fewer threads than requested | The thread budget is the smaller of 16 and half the CPUs, so the requested count was lowered. Nothing to fix |
| MAGeCKFlute fails to install | Install from Bioconductor: `Rscript -e 'BiocManager::install("MAGeCKFlute")'` |
| A comparison is skipped on re-run | `VolcanoView.pdf` already exists and acts as a completion marker. Delete it to force recomputation |
| Adapter not found / very low mapping rate | The library uses a different vector backbone. Edit the adapter in `scripts/run_cutadapt.sh` |

Additional notes:

- Replace `config/TF_library.csv` and `config/TF_library_control_id.txt` with your own library annotation and control list before running your own screen.
- The workflow was developed for mouse screens and uses `org.Mm.eg.db`. For human screens, change `mageck_flute.R` to use `org.Hs.eg.db`.
- Log files record the absolute paths and timestamps of the run that produced them, which is why a re-run on a different machine changes `*_count.log`, `*_test.log` and `run_flute.sh` without changing any result values.

---

## Repository structure

```text
CRISPR-screening-data-analysis/
├── README.md
├── LICENSE
├── .gitignore
├── meta.data.csv                   # metadata read by the pipeline (7 demo samples)
├── meta.data_all.csv               # grouping of the full 22-sample dataset
├── environment.yml
├── requirements.txt
├── scripts/
│   ├── run_cutadapt.sh             # Step 1: sgRNA spacer extraction
│   ├── screening_run_all.py        # Step 2: pairwise comparison generator
│   ├── mageck.py                   # Step 2 worker: MAGeCK count + test
│   ├── postprocess.py              # Step 2 worker: merge counts + QC + MAGeCKFlute
│   ├── mageck_flute.R              # MAGeCKFlute QC and visualization (R)
│   └── plot_library_qc.py          # Library QC: KDE / skew ratio / AUC
├── config/
│   ├── TF_library.csv              # 3,560 sgRNAs: 815 TFs + 300 non-targeting
│   └── TF_library_control_id.txt
├── rawdata/                        # downsampled demo FASTQ (S1 … S7)
│   ├── S1/
│   │   └── S1_1.fq.gz
│   └── ...
├── examples/
│   ├── demo_run.sh                 # One-command demo run
│   ├── demo_project_structure.txt  # Expected project layout
│   └── expected_outputs.txt        # Expected files per comparison
├── docs/                           # Same content as this README, split by topic
│   ├── protocol_analysis.md
│   ├── input_files.md
│   └── output_files.md
├── expected_results/               # Reference output of the demo run
│   ├── TF_<groupA>.vs.<groupB>/
│   └── library_qc_<sample>_<n>.pdf
└── results/                        # Intentionally empty
```

---

## Citation

If you use this workflow, please cite:

- **MAGeCK** — Li W, et al. MAGeCK enables robust identification of essential genes from genome-scale CRISPR/Cas9 knockout screens. *Genome Biology*, 2014.
- **MAGeCKFlute** — Wang B, et al. Integrative analysis of pooled CRISPR genetic screens using MAGeCKFlute. *Nature Protocols*, 2019.

## License

Distributed under the MIT License. See `LICENSE` for details.
