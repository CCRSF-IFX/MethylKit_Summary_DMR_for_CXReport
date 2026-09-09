# MethylKit summaries and DMRs from DRAGEN CX reports

This workflow starts from DRAGEN/Bismark-compatible seven-column cytosine reports and produces:

- gene-level promoter 5mC fractions;
- gene-level gene-body 5hmC fractions;
- sample QC tables and fraction matrices;
- distribution, coverage-weighted summary, PCA, and DMR volcano plots;
- an HTML summary report; and
- pairwise gene-region DMR tables when the sample sheet contains more than one condition.

It does not run Biomodal or evoC. It expects the 5mC and 5hmC CX reports that those upstream steps make available.

## Input contract

The minimum sample sheet is tab-separated:

```text
sample_id	condition
sample_1	control
sample_2	treated
```

There are two supported ways to locate reports:

1. Recommended for production: add exact `mc_cx_report` and `hmc_cx_report` columns. Relative paths are resolved from the sample-sheet directory.
2. With the two-column sheet above, pass `--cx-dir`. The directory is searched recursively. Each sample must have exactly one filename containing its complete sample ID, `CX_report`, and either `5mC` or `5hmC` (case-insensitive).

For a one-mark run, use `--marks mc` or `--marks hmc`; an exact `cx_report` column is then also accepted. `--mc-regex` and `--hmc-regex` can alter the marker portion of automatic filename matching.

The CX report must have no header and the DRAGEN/Bismark cytosine-report columns:

```text
chromosome  1-based-position  strand  methylated-count  unmethylated-count  context  trinucleotide
```

The GTF/GFF3 chromosome names must match the CX reports. A `gene_id` attribute is required; `gene_name` is retained when present.

## Region definitions and statistics

- Promoters are one region per gene, from 2,000 bp upstream to 500 bp downstream of the strand-aware gene TSS by default.
- Gene bodies use the full annotated gene span.
- Only CpG records meeting `--mincov` (default 10 reads) are imported.
- Regional fractions are count-weighted: `methylated reads / (methylated + unmethylated reads)`.
- Coverage is median-normalized across samples by default. Disable with `--normalize-coverage false`.
- When all condition labels are identical, DMR analysis is skipped.
- When two or more conditions are present, every condition pair is tested independently for promoter 5mC and gene-body 5hmC. In `B_vs_A`, positive `meth.diff` means B is higher than A.
- Replicated comparisons use methylKit's logistic regression with MN overdispersion and an F test. A comparison lacking replication uses methylKit's exact-test behavior. P-values are adjusted with Benjamini-Hochberg.
- A significant region defaults to adjusted p-value (`qvalue`) <= 0.01 and absolute methylation difference >= 10 percentage points.

Pairwise testing does not make one-sample conditions biologically replicated. Such output can be useful descriptively, but should not be treated as a replicated differential analysis.

## Cluster setup

From the repository root on Biowulf:

```bash
bash bin/create_environment.sh
```

This creates the `methylkit-cx` Conda environment in your normal user environment directory. The pinned environment uses R 4.4 and methylKit 1.32.0 (Bioconductor 3.20).

## Run on the `norm` partition

Submit from the repository root (or export `METHYLKIT_REPO_DIR` with its absolute path).

Exact-path sample-sheet columns are the safest production interface:

```bash
sbatch slurm/run_methylkit.slurm \
  --samplesheet /path/to/samplesheet.tsv \
  --gtf /path/to/genes.gtf.gz \
  --assembly hg38 \
  --outdir /path/to/new_results_directory
```

For automatic report discovery from the two-column sheet:

```bash
sbatch slurm/run_methylkit.slurm \
  --samplesheet /path/to/samplesheet.tsv \
  --cx-dir /path/to/cx_reports \
  --gtf /path/to/genes.gtf.gz \
  --assembly hg38 \
  --outdir /path/to/new_results_directory
```

The output directory must be new or empty. This prevents a rerun from silently mixing current output with MethylKit tabix databases from an earlier run.

## Output layout

```text
output/
├── summary_report.html
├── resolved_samplesheet.tsv
├── run_parameters.tsv
├── session_info.txt
├── tables/
│   ├── promoter_5mC.gene_fractions.tsv
│   ├── promoter_5mC.fraction_matrix.tsv
│   ├── gene_body_5hmC.gene_fractions.tsv
│   ├── gene_body_5hmC.fraction_matrix.tsv
│   └── sample_summary.tsv
├── plots/
├── dmr/
│   ├── dmr_manifest.tsv
│   ├── *.all.tsv
│   └── *.significant.tsv
└── methylkit_db/
```

The long-form gene tables retain read counts, coverage, fractions on 0-1 and 0-100 scales, gene identifiers, coordinates, sample, condition, assay, and feature type.

## Smoke test

After creating the environment:

```bash
bash tests/run_smoke_test.sh
```

The test runs both the multi-condition DMR branch and the same-condition summary-only branch against small synthetic DRAGEN-format CX reports.

## Primary references

- [methylKit package and documentation](https://bioconductor.org/packages/methylKit)
- [DRAGEN cytosine-report format](https://support-docs.illumina.com/SW/DRAGEN_v40/Content/SW/DRAGEN/MPipelineBias_fDG.htm)
