# MethylKit summaries and DMRs from DRAGEN CX reports

This workflow starts from DRAGEN/Bismark-compatible seven-column cytosine reports. It supports both ordinary bisulfite-seq CX reports and separate mark-specific reports, and produces:

- gene-level promoter and gene-body methylation fractions for ordinary bisulfite-seq;
- gene-level promoter 5mC and gene-body 5hmC fractions when separate mark-specific inputs exist;
- sample QC tables and fraction matrices;
- distribution, coverage-weighted summary, PCA, and DMR volcano plots;
- an HTML summary report; and
- pairwise gene-region DMR tables when the sample sheet contains more than one condition.

It does not run Biomodal or evoC. A conventional bisulfite CX report cannot distinguish 5mC from 5hmC, so those outputs are labeled `methylation` rather than being mislabeled as either modification.

## Input contract

The minimum sample sheet is tab-separated:

```text
sample_id	condition
sample_1	control
sample_2	treated
```

There are two supported ways to locate reports:

1. Recommended for production: add an exact `cx_report` column for ordinary bisulfite-seq, or exact `mc_cx_report` and `hmc_cx_report` columns for separate mark-specific inputs. Relative paths are resolved from the sample-sheet directory.
2. With the two-column sheet above, pass `--cx-dir`. The directory is searched recursively. Auto-detection selects generic methylation when every sample has exactly one matching CX report, or mark-specific mode when every sample has one filename matching `5mC` and one matching `5hmC`.

Override auto-detection with `--marks methylation`, `--marks both`, `--marks mc`, or `--marks hmc`. `--mc-regex` and `--hmc-regex` can alter the marker portion of automatic filename matching.

Plain `.txt` and compressed `.txt.gz` reports are accepted directly; decompression is not required. The CX report must have no header and the DRAGEN/Bismark cytosine-report columns:

```text
chromosome  1-based-position  strand  methylated-count  unmethylated-count  context  trinucleotide
```

The GTF/GFF3 chromosome names must match the CX reports. A `gene_id` attribute is required; `gene_name` is retained when present.

## Region definitions and statistics

- Promoters are one region per gene, from 2,000 bp upstream to 500 bp downstream of the strand-aware gene TSS by default.
- Gene bodies use the full annotated gene span.
- Only CpG records meeting `--mincov` (default 10 reads) are imported.
- CX reports are filtered as a stream before R starts the MethylKit analysis. The workflow writes covered CpGs directly to MethylKit-native bgzip/tabix databases, avoiding memory use proportional to the full CX report size.
- Regional fractions are count-weighted: `methylated reads / (methylated + unmethylated reads)`.
- Coverage is median-normalized across samples by default. Disable with `--normalize-coverage false`.
- When all condition labels are identical, DMR analysis is skipped.
- When two or more conditions are present, every condition pair is tested independently. Mark-specific mode tests promoter 5mC and gene-body 5hmC; generic mode tests promoter and gene-body methylation. In `B_vs_A`, positive `meth.diff` means B is higher than A.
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

For the two unmarked DRAGEN Bis-Seq reports inspected in this project, auto-detection selects generic methylation. The equivalent explicit command is:

```bash
sbatch slurm/run_methylkit.slurm \
  --samplesheet /path/to/samplesheet.tsv \
  --cx-dir /scratch/ccrsf_scratch/scratch/Analysis/20260902_LH00584_0489_B22KY3WLT1/cx_report \
  --marks methylation \
  --gtf /path/to/genes.gtf.gz \
  --assembly hg38 \
  --outdir /path/to/new_results_directory
```

The output directory must be new or empty. This prevents a rerun from silently mixing current output with MethylKit tabix databases from an earlier run. Allow working disk space for the filtered CpG databases and their temporary uncompressed bodies during import.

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

In generic mode, the analogous table names are `promoter_methylation.*` and `gene_body_methylation.*`.

## Smoke test

After creating the environment:

```bash
bash tests/run_smoke_test.sh
```

The test runs mark-specific DMR, same-condition summary-only, and generic bisulfite methylation branches against small synthetic DRAGEN-format CX reports.

## Primary references

- [methylKit package and documentation](https://bioconductor.org/packages/methylKit)
- [DRAGEN cytosine-report format](https://support-docs.illumina.com/SW/DRAGEN_v40/Content/SW/DRAGEN/MPipelineBias_fDG.htm)
