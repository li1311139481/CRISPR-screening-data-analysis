# Computational analysis of pooled CRISPR screen sequencing data

> This page is a short overview. The complete instructions — installation, input preparation, every command and every output file — are in the [README](../README.md).

The workflow extracts sgRNA spacer sequences from raw FASTQ files, quantifies sgRNA abundance with MAGeCK, identifies genes enriched or depleted between experimental groups, and generates quality-control and visualization outputs. Sample groups are defined in `meta.data.csv`, and every directional pairwise comparison among those groups is generated automatically.

## Main steps

1. **Prepare the project** — `rawdata/` with one `<sample_number>/<sample_number>_1.fq.gz` per sample, plus a metadata file, an sgRNA library file and a control sgRNA list.
2. **Extract sgRNA spacers** — `scripts/run_cutadapt.sh` trims the adapter flanks and writes `cutadapt/<sample_number>_1.trm.fq.gz`.
3. **Run all pairwise comparisons** — `scripts/screening_run_all.py` generates `n × (n - 1)` comparisons from the metadata groups, then calls `mageck.py`, which runs `mageck count` followed by `mageck test`.
4. **Post-process (optional)** — add `--with-postprocess` to merge the count tables into `all_samples.count.txt`, generate per-sample library QC plots, and produce a MAGeCKFlute report for every comparison, all in one submission.
5. **Inspect the results** — per-comparison count/test tables and MAGeCKFlute reports, `all_samples.count.txt`, and per-sample `library_qc_*.pdf`.

## Notes

- Trimmed FASTQ files are expected to be named `{sample_number}_1.trm.fq.gz`.
- Comparisons are directional: `n` groups produce `n × (n - 1)` comparisons.
- Visualization covers mapping rate, Gini index, missed sgRNA ratio, volcano plots and an integrated MAGeCKFlute report.
- Figures can be regenerated on demand with `plot_library_qc.py --all` (library QC) and `postprocess.py --flute-only` (MAGeCKFlute reports), without rerunning MAGeCK.
