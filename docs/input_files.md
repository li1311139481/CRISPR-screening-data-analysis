# Input files

> This page is a short reference. The complete, up-to-date description of every input file is in the [README](../README.md#input-files).

## Raw FASTQ files

```text
rawdata/
├── S1/
│   └── S1_1.fq.gz
├── S2/
│   └── S2_1.fq.gz
└── ...
```

Three rules, all mandatory:

1. One subdirectory per sample under `rawdata/`.
2. The subdirectory name equals the sample's `sample_number` in the metadata file.
3. The file name is `<sample_number>_1.fq.gz`. Only R1 is read; R2 is not used.

`scripts/run_cutadapt.sh` derives the trimmed file name from the input file name (`cutadapt/<sample_number>_1.trm.fq.gz`), and `scripts/screening_run_all.py` looks those files up through the `sample_number` column of the metadata. If the file name and the metadata disagree, step 2 stops with a missing-file error.

## meta.data.csv

| Column | Description |
|---|---|
| `sample_name` | Biological replicate label used by MAGeCK |
| `sample_number` | Sample identifier matching the `rawdata/` subdirectory |
| `group_name` | Biological group used for pairwise comparisons |

## meta.data_all.csv

Grouping of the complete 22-sample dataset reported in the accompanying paper. It is a reference file: the pipeline reads `meta.data.csv`. See [Analysing the complete dataset](../README.md#analysing-the-complete-dataset-geo-gse346314) for how to download GSE346314 and prepare it.

## sgRNA library file

Three comma-separated columns, no header: sgRNA ID, spacer sequence, target gene symbol.

## Control sgRNA file

A text file with header `Name`. The sgRNA identifiers must match entries in the first column of the sgRNA library file.
