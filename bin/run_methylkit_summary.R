#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[[1L]]) else "bin/run_methylkit_summary.R"
repo_dir <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
source(file.path(repo_dir, "R", "workflow_functions.R"))

opts <- parse_cli(commandArgs(trailingOnly = TRUE))
opts$repo_dir <- repo_dir
opts$samplesheet <- normalizePath(opts$samplesheet, winslash = "/", mustWork = TRUE)
opts$gtf <- normalizePath(opts$gtf, winslash = "/", mustWork = TRUE)
if (!is.null(opts$cx_dir)) opts$cx_dir <- normalizePath(opts$cx_dir, winslash = "/", mustWork = TRUE)
opts$outdir <- normalizePath(opts$outdir, winslash = "/", mustWork = FALSE)

prepare_outdir(opts$outdir)
samples <- read_samplesheet(opts$samplesheet)
marks <- select_marks(samples, opts)
input_mode <- if (identical(marks, c("mc", "hmc"))) "separate 5mC and 5hmC" else paste(marks, collapse = ", ")
opts$detected_input_mode <- input_mode
log_message("Detected input mode: %s", input_mode)
report_paths <- resolve_report_paths(samples, opts, marks)
regions <- build_gene_regions(opts$gtf, opts$promoter_upstream, opts$promoter_downstream)

resolved_sheet <- copy(as.data.table(samples))
if ("mc" %in% marks) resolved_sheet[, mc_cx_report := report_paths$mc]
if ("hmc" %in% marks) resolved_sheet[, hmc_cx_report := report_paths$hmc]
if ("methylation" %in% marks) resolved_sheet[, cx_report := report_paths$methylation]
fwrite(resolved_sheet, file.path(opts$outdir, "resolved_samplesheet.tsv"), sep = "\t")

summaries <- list()
dmr_results <- list()
plot_files <- character()

for (mark in marks) {
  raw <- read_mark(report_paths[[mark]], samples, mark, opts)
  analysis_specs <- switch(
    mark,
    mc = list(list(assay = "promoter_5mC", feature_type = "promoter")),
    hmc = list(list(assay = "gene_body_5hmC", feature_type = "gene_body")),
    methylation = list(
      list(assay = "promoter_methylation", feature_type = "promoter"),
      list(assay = "gene_body_methylation", feature_type = "gene_body")
    )
  )

  for (spec in analysis_specs) {
    assay <- spec$assay
    feature_type <- spec$feature_type
    region_set <- regions[[feature_type]]
    aggregate <- summarize_regions(raw, region_set, samples, assay, feature_type, opts)
    summaries[[assay]] <- aggregate$summary

    long_path <- file.path(opts$outdir, "tables", paste0(assay, ".gene_fractions.tsv"))
    matrix_path <- file.path(opts$outdir, "tables", paste0(assay, ".fraction_matrix.tsv"))
    fwrite(aggregate$summary, long_path, sep = "\t", na = "NA")
    write_matrix(aggregate$summary, matrix_path)

    pca_path <- file.path(opts$outdir, "plots", paste0(assay, ".pca.png"))
    if (plot_pca(aggregate$summary, samples, pca_path)) plot_files <- c(plot_files, pca_path)

    if (uniqueN(samples$condition) > 1L) {
      dmr_results[[assay]] <- run_pairwise_dmr(aggregate$regional, region_set, samples, assay, feature_type, opts)
    }
  }
}

summary_all <- rbindlist(summaries, use.names = TRUE)
qc <- sample_qc(summary_all)
fwrite(qc, file.path(opts$outdir, "tables", "sample_summary.tsv"), sep = "\t", na = "NA")

distribution_path <- file.path(opts$outdir, "plots", "gene_fraction_distributions.png")
weighted_path <- file.path(opts$outdir, "plots", "sample_weighted_fractions.png")
plot_distributions(summary_all, distribution_path)
plot_weighted_sample_summary(qc, weighted_path)
plot_files <- c(distribution_path, weighted_path, plot_files)

dmr_manifest <- if (length(dmr_results)) {
  rbindlist(dmr_results, use.names = TRUE, fill = TRUE)
} else {
  data.table(
    assay = character(),
    feature_type = character(),
    comparison = character(),
    reference = character(),
    test = character(),
    regions_tested = integer(),
    significant_regions = integer(),
    result_file = character()
  )
}
fwrite(dmr_manifest, file.path(opts$outdir, "dmr", "dmr_manifest.tsv"), sep = "\t", na = "NA")
plot_files <- c(plot_files, list.files(file.path(opts$outdir, "plots"), pattern = "volcano\\.png$", full.names = TRUE))
plot_files <- unique(plot_files[file.exists(plot_files)])

run_parameters <- data.table(parameter = names(opts), value = vapply(opts, function(x) paste(x, collapse = ","), character(1)))
fwrite(run_parameters, file.path(opts$outdir, "run_parameters.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(opts$outdir, "session_info.txt"))
write_html_report(opts, samples, qc, dmr_manifest, plot_files)

log_message("Complete. Open %s", file.path(opts$outdir, "summary_report.html"))
