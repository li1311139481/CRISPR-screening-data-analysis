# Input files

## Raw FASTQ files

Raw FASTQ files should be organized under the project `rawdata` directory:

```text
rawdata/S1/S1_1.fq.gz
rawdata/S2/S2_1.fq.gz
```

The subdirectory name and the file prefix must both equal the `sample_number` value of that sample in the metadata file. Only the R1 file of each sample is used. `scripts/run_cutadapt.sh` derives the trimmed file name from the input file name (`cutadapt/<sample_number>_1.trm.fq.gz`), and `scripts/screening_run_all.py` locates those trimmed files through the `sample_number` column, so a mismatch between file name and metadata stops the run.

To analyse the complete dataset, download the FASTQ files from GEO accession [GSE346314](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE346314), rename them to `<sample_number>_1.fq.gz` as described above, and use `meta.data_all.csv` as the metadata file.

## meta.data.csv

Required columns:

| Column | Description |
|---|---|
| `sample_name` | Biological replicate label used by MAGeCK |
| `sample_number` | Sample identifier used to locate FASTQ files |
| `group_name` | Biological group used for pairwise comparisons |

## sgRNA library file

Three comma-separated columns:

1. sgRNA ID
2. sgRNA spacer sequence
3. Target gene symbol

## Control sgRNA file

A text file with header `Name`. The sgRNA identifiers must match entries in the first column of the sgRNA library file.
