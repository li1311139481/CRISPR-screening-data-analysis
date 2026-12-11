# Output files

> This page is a short reference. The complete, up-to-date description is in the [README](../README.md#output-files).

Each comparison is written to a directory named:

```text
{prefix}_{treatment}.vs.{control}/
```

For `n` sample groups the pipeline generates `n × (n - 1)` directional comparisons.

## Per comparison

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
| `VolcanoView.pdf` | Volcano plot — also the completion marker |
| `*_MAGeCKFlute_report.pdf` | Integrated report |
| `run_flute.sh` | The MAGeCKFlute command for this comparison |

## Project level

| File | Description |
|---|---|
| `all_samples.count.txt` | Merged sgRNA count table across all samples |
| `library_qc_<sample>.pdf` | Per-sample library QC: read-count KDE, skew ratio, Lorenz AUC |
| `commands.sh` | All MAGeCK commands, one per line |
| `run.slurm` | Job script wrapping `commands.sh` and post-processing |

## Reference output

`expected_results/` holds the complete output of the workflow run on the demo data — 6 comparison directories plus 7 per-sample library QC plots. Diff a new run against it to confirm the installation reproduces the published results. These files are tracked on purpose and are exempt from the output-ignoring rules in `.gitignore`.
