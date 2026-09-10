suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(methylKit)
  library(rtracklayer)
})

stopf <- function(fmt, ...) stop(sprintf(fmt, ...), call. = FALSE)

log_message <- function(fmt, ...) {
  message(sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(fmt, ...)))
}

parse_bool <- function(x, option) {
  value <- tolower(x)
  if (value %in% c("true", "t", "1", "yes", "y")) return(TRUE)
  if (value %in% c("false", "f", "0", "no", "n")) return(FALSE)
  stopf("%s must be true or false (received '%s')", option, x)
}

parse_cli <- function(args) {
  defaults <- list(
    samplesheet = NULL,
    cx_dir = NULL,
    gtf = NULL,
    assembly = NULL,
    outdir = NULL,
    marks = "auto",
    mincov = 10L,
    min_per_group = 1L,
    promoter_upstream = 2000L,
    promoter_downstream = 500L,
    dmr_difference = 10,
    dmr_qvalue = 0.01,
    cores = 1L,
    normalize_coverage = TRUE,
    mc_regex = "5mc",
    hmc_regex = "5hmc"
  )

  help_text <- paste(
    "Usage:",
    "  Rscript bin/run_methylkit_summary.R --samplesheet FILE --gtf FILE",
    "    --assembly NAME --outdir DIR [--cx-dir DIR] [options]",
    "",
    "Required:",
    "  --samplesheet FILE          TSV with sample_id and condition columns",
    "  --gtf FILE                  GTF/GFF3 gene annotation",
    "  --assembly NAME             Assembly label, e.g. hg38",
    "  --outdir DIR                New output directory (must be empty)",
    "",
    "Input resolution:",
    "  Optional columns mc_cx_report and hmc_cx_report give exact paths.",
    "  A cx_report column identifies a generic bisulfite methylation report.",
    "  Otherwise --cx-dir is searched recursively and input type is inferred.",
    "",
    "Options:",
    "  --marks auto|both|mc|hmc|methylation",
    "                              Input type [auto]",
    "  --mincov INT                Minimum per-CpG read coverage [10]",
    "  --min-per-group INT         Samples/group required at a DMR region [1]",
    "  --promoter-upstream INT     Bases upstream of TSS [2000]",
    "  --promoter-downstream INT   Bases downstream of TSS [500]",
    "  --dmr-difference NUM        Significant absolute percentage difference [10]",
    "  --dmr-qvalue NUM            Significant adjusted-p cutoff [0.01]",
    "  --cores INT                 MethylKit worker processes [1]",
    "  --normalize-coverage BOOL   Median-normalize coverage before summaries [true]",
    "  --mc-regex REGEX            Extra filename regex for 5mC autodiscovery [5mc]",
    "  --hmc-regex REGEX           Extra filename regex for 5hmC autodiscovery [5hmc]",
    "  --help                      Show this message",
    sep = "\n"
  )

  if (length(args) == 0L || any(args %in% c("--help", "-h"))) {
    cat(help_text, "\n")
    quit(save = "no", status = 0L)
  }
  if (length(args) %% 2L != 0L) stopf("Every option must have a value. Use --help for usage.")

  opts <- defaults
  option_names <- names(defaults)
  for (i in seq(1L, length(args), by = 2L)) {
    key <- sub("^--", "", args[[i]])
    key <- gsub("-", "_", key, fixed = TRUE)
    if (!key %in% option_names) stopf("Unknown option: %s", args[[i]])
    opts[[key]] <- args[[i + 1L]]
  }

  for (key in c("samplesheet", "gtf", "assembly", "outdir")) {
    if (is.null(opts[[key]]) || !nzchar(opts[[key]])) stopf("--%s is required", gsub("_", "-", key))
  }
  for (key in c("mincov", "min_per_group", "promoter_upstream", "promoter_downstream", "cores")) {
    opts[[key]] <- suppressWarnings(as.integer(opts[[key]]))
    if (is.na(opts[[key]]) || opts[[key]] < if (key %in% c("promoter_downstream", "promoter_upstream")) 0L else 1L) {
      stopf("--%s has an invalid integer value", gsub("_", "-", key))
    }
  }
  for (key in c("dmr_difference", "dmr_qvalue")) {
    opts[[key]] <- suppressWarnings(as.numeric(opts[[key]]))
    if (is.na(opts[[key]]) || opts[[key]] < 0) stopf("--%s has an invalid numeric value", gsub("_", "-", key))
  }
  if (opts$dmr_difference > 100) stopf("--dmr-difference must be between 0 and 100")
  if (opts$dmr_qvalue > 1) stopf("--dmr-qvalue must be between 0 and 1")
  opts$normalize_coverage <- parse_bool(opts$normalize_coverage, "--normalize-coverage")
  opts$marks <- tolower(opts$marks)
  if (!opts$marks %in% c("auto", "both", "mc", "hmc", "methylation")) {
    stopf("--marks must be auto, both, mc, hmc, or methylation")
  }
  opts
}

prepare_outdir <- function(path) {
  if (dir.exists(path)) {
    existing <- list.files(path, all.files = TRUE, no.. = TRUE)
    if (length(existing)) stopf("Output directory is not empty: %s", path)
  } else if (!dir.create(path, recursive = TRUE)) {
    stopf("Could not create output directory: %s", path)
  }
  for (subdir in c("tables", "plots", "dmr", "methylkit_db")) {
    dir.create(file.path(path, subdir), recursive = TRUE, showWarnings = FALSE)
  }
}

read_samplesheet <- function(path) {
  if (!file.exists(path)) stopf("Sample sheet does not exist: %s", path)
  samples <- fread(path, sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE)
  required <- c("sample_id", "condition")
  missing <- setdiff(required, names(samples))
  if (length(missing)) stopf("Sample sheet is missing column(s): %s", paste(missing, collapse = ", "))
  samples$sample_id <- trimws(as.character(samples$sample_id))
  samples$condition <- trimws(as.character(samples$condition))
  if (!nrow(samples)) stopf("Sample sheet contains no samples")
  if (any(!nzchar(samples$sample_id)) || any(is.na(samples$sample_id))) stopf("sample_id cannot be empty")
  if (any(!nzchar(samples$condition)) || any(is.na(samples$condition))) stopf("condition cannot be empty")
  if (anyDuplicated(samples$sample_id)) stopf("sample_id values must be unique")
  samples
}

resolve_relative_path <- function(path, base_dir) {
  if (is.na(path) || !nzchar(trimws(path))) return(NA_character_)
  path <- path.expand(trimws(path))
  if (!grepl("^(/|[A-Za-z]:[/\\\\])", path)) path <- file.path(base_dir, path)
  normalizePath(path, winslash = "/", mustWork = FALSE)
}

discover_report <- function(sample_id, mark, candidates, extra_regex = NULL) {
  basenames <- basename(candidates)
  sample_match <- grepl(sample_id, basenames, fixed = TRUE)
  report_match <- grepl("CX_report", basenames, ignore.case = TRUE)
  mark_match <- if (mark == "methylation") {
    rep(TRUE, length(candidates))
  } else {
    grepl(extra_regex, basenames, ignore.case = TRUE, perl = TRUE)
  }
  if (mark == "mc") mark_match <- mark_match & !grepl("5hmc", basenames, ignore.case = TRUE)
  hits <- candidates[sample_match & report_match & mark_match]
  if (length(hits) != 1L) {
    label <- switch(mark, mc = "5mC", hmc = "5hmC", methylation = "methylation")
    if (!length(hits)) stopf("No %s CX report found for sample '%s'", label, sample_id)
    stopf("Multiple %s CX reports found for sample '%s': %s", label, sample_id, paste(hits, collapse = ", "))
  }
  hits[[1L]]
}

select_marks <- function(samples, opts) {
  if (opts$marks != "auto") {
    return(switch(
      opts$marks,
      both = c("mc", "hmc"),
      mc = "mc",
      hmc = "hmc",
      methylation = "methylation"
    ))
  }

  has_complete_column <- function(column) {
    column %in% names(samples) &&
      all(!is.na(samples[[column]]) & nzchar(trimws(as.character(samples[[column]]))))
  }
  if (has_complete_column("mc_cx_report") && has_complete_column("hmc_cx_report")) return(c("mc", "hmc"))
  if (has_complete_column("cx_report")) return("methylation")
  if (is.null(opts$cx_dir) || !dir.exists(opts$cx_dir)) {
    stopf("--marks auto requires complete report-path columns or an existing --cx-dir")
  }

  candidates <- list.files(
    opts$cx_dir,
    recursive = TRUE,
    full.names = TRUE,
    pattern = "CX_report.*\\.txt(\\.gz)?$",
    ignore.case = TRUE
  )
  if (!length(candidates)) stopf("No CX reports found under --cx-dir: %s", opts$cx_dir)
  basenames <- basename(candidates)
  counts <- lapply(samples$sample_id, function(sample_id) {
    sample_hits <- basenames[grepl(sample_id, basenames, fixed = TRUE)]
    c(
      total = length(sample_hits),
      mc = sum(grepl(opts$mc_regex, sample_hits, ignore.case = TRUE, perl = TRUE) &
                 !grepl("5hmc", sample_hits, ignore.case = TRUE)),
      hmc = sum(grepl(opts$hmc_regex, sample_hits, ignore.case = TRUE, perl = TRUE))
    )
  })
  counts <- do.call(rbind, counts)
  if (all(counts[, "mc"] == 1L & counts[, "hmc"] == 1L)) return(c("mc", "hmc"))
  if (all(counts[, "total"] == 1L)) return("methylation")

  stopf(paste0(
    "Could not infer whether CX reports are mark-specific or generic. ",
    "Use exact sample-sheet columns or set --marks both, mc, hmc, or methylation."
  ))
}

resolve_report_paths <- function(samples, opts, marks) {
  sheet_dir <- dirname(normalizePath(opts$samplesheet, winslash = "/", mustWork = TRUE))
  candidates <- character()
  if (!is.null(opts$cx_dir)) {
    if (!dir.exists(opts$cx_dir)) stopf("--cx-dir does not exist: %s", opts$cx_dir)
    candidates <- list.files(opts$cx_dir, recursive = TRUE, full.names = TRUE,
                             pattern = "CX_report.*\\.txt(\\.gz)?$", ignore.case = TRUE)
  }

  column_for <- c(mc = "mc_cx_report", hmc = "hmc_cx_report", methylation = "cx_report")
  regex_for <- c(mc = opts$mc_regex, hmc = opts$hmc_regex, methylation = NA_character_)
  resolved <- list()
  for (mark in marks) {
    column <- column_for[[mark]]
    paths <- rep(NA_character_, nrow(samples))
    if (column %in% names(samples)) {
      paths <- vapply(samples[[column]], resolve_relative_path, character(1), base_dir = sheet_dir)
    } else if (length(marks) == 1L && "cx_report" %in% names(samples)) {
      paths <- vapply(samples$cx_report, resolve_relative_path, character(1), base_dir = sheet_dir)
    }
    for (i in seq_len(nrow(samples))) {
      if (is.na(paths[[i]]) || !nzchar(paths[[i]])) {
        if (!length(candidates)) {
          stopf("No path in '%s' for sample '%s' and no reports available under --cx-dir", column, samples$sample_id[[i]])
        }
        paths[[i]] <- discover_report(samples$sample_id[[i]], mark, candidates, regex_for[[mark]])
      }
      if (!file.exists(paths[[i]])) stopf("CX report does not exist for sample '%s': %s", samples$sample_id[[i]], paths[[i]])
    }
    resolved[[mark]] <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  }
  resolved
}

annotation_value <- function(gr, candidates, required = FALSE) {
  available <- colnames(mcols(gr))
  hit <- candidates[candidates %in% available]
  if (length(hit)) return(as.character(mcols(gr)[[hit[[1L]]]]))
  if (required) stopf("Annotation has none of the required attributes: %s", paste(candidates, collapse = ", "))
  rep(NA_character_, length(gr))
}

coordinate_key <- function(chr, start, end, strand) paste(chr, start, end, strand, sep = ":")

build_gene_regions <- function(gtf_path, promoter_upstream, promoter_downstream) {
  if (!file.exists(gtf_path)) stopf("Annotation does not exist: %s", gtf_path)
  log_message("Reading gene annotation: %s", gtf_path)
  annotation <- rtracklayer::import(gtf_path)
  if (!length(annotation)) stopf("Annotation contains no features")
  gene_id <- annotation_value(annotation, c("gene_id", "gene", "ID"), required = TRUE)
  gene_name <- annotation_value(annotation, c("gene_name", "Name", "gene_symbol"))
  type <- if ("type" %in% colnames(mcols(annotation))) as.character(mcols(annotation)$type) else rep(NA_character_, length(annotation))

  ann <- data.table(
    chr = as.character(seqnames(annotation)),
    start = start(annotation),
    end = end(annotation),
    strand = as.character(strand(annotation)),
    type = type,
    gene_id = gene_id,
    gene_name = gene_name
  )
  ann <- ann[!is.na(gene_id) & nzchar(gene_id) & strand %in% c("+", "-")]
  if (any(ann$type == "gene", na.rm = TRUE)) ann <- ann[type == "gene"]
  if (!nrow(ann)) stopf("No stranded gene annotations with a gene_id were found")

  genes <- ann[, .(
    start = min(start),
    end = max(end),
    gene_name = {
      values <- unique(na.omit(gene_name[nzchar(gene_name)]))
      if (length(values)) values[[1L]] else NA_character_
    }
  ), by = .(chr, strand, gene_id)]
  setorder(genes, chr, start, end, gene_id)

  gene_gr <- GRanges(
    seqnames = genes$chr,
    ranges = IRanges(start = genes$start, end = genes$end),
    strand = genes$strand
  )
  promoter_gr <- GenomicRanges::promoters(gene_gr, upstream = promoter_upstream, downstream = promoter_downstream)
  start(promoter_gr) <- pmax(1L, start(promoter_gr))

  make_region_set <- function(gr, feature_type) {
    lookup <- copy(genes[, .(gene_id, gene_name)])
    lookup[, `:=`(
      chr = as.character(seqnames(gr)),
      start = start(gr),
      end = end(gr),
      strand = as.character(strand(gr)),
      feature_type = feature_type
    )]
    lookup[, region_key := coordinate_key(chr, start, end, strand)]
    unique_rows <- !duplicated(lookup$region_key)
    unique_gr <- gr[unique_rows]
    mcols(unique_gr)$region_key <- lookup$region_key[unique_rows]
    list(regions = unique_gr, lookup = lookup)
  }

  list(
    promoter = make_region_set(promoter_gr, "promoter"),
    gene_body = make_region_set(gene_gr, "gene_body")
  )
}

read_mark <- function(paths, samples, mark, opts) {
  dbdir <- file.path(opts$outdir, "methylkit_db", mark)
  dir.create(dbdir, recursive = TRUE, showWarnings = FALSE)
  treatment <- match(samples$condition, unique(samples$condition)) - 1L
  mark_label <- switch(mark, mc = "5mC", hmc = "5hmC", methylation = "methylation")
  safe_ids <- gsub("[^A-Za-z0-9._-]", "_", samples$sample_id)
  if (anyDuplicated(safe_ids)) stopf("Sample IDs are not unique after filename sanitization")
  prepared_paths <- file.path(dbdir, paste0(safe_ids, ".txt.bgz"))
  prepare_script <- file.path(opts$repo_dir, "bin", "prepare_cx_for_methylkit.sh")
  if (!file.exists(prepare_script)) stopf("CX preparation script does not exist: %s", prepare_script)

  log_message("Streaming %s CX reports into MethylKit databases", mark_label)
  for (i in seq_along(paths)) {
    status <- system2(
      "bash",
      c(
        shQuote(prepare_script),
        shQuote(paths[[i]]),
        shQuote(prepared_paths[[i]]),
        shQuote(samples$sample_id[[i]]),
        shQuote(opts$assembly),
        as.character(opts$mincov)
      )
    )
    if (!identical(status, 0L)) stopf("Failed to prepare CX report for sample '%s'", samples$sample_id[[i]])
  }

  log_message("Opening %s tabix databases with MethylKit", mark_label)
  raw <- methylKit::methRead(
    location = as.list(prepared_paths),
    sample.id = as.list(samples$sample_id),
    assembly = opts$assembly,
    context = "CpG",
    resolution = "base",
    treatment = treatment,
    dbtype = "tabix"
  )
  if (opts$normalize_coverage && length(raw) > 1L) {
    log_message("Median-normalizing %s coverage", mark_label)
    raw <- methylKit::normalizeCoverage(raw, method = "median", save.db = TRUE, dbdir = dbdir)
  }
  raw
}

summarize_regions <- function(raw, region_set, samples, assay, feature_type, opts) {
  log_message("Aggregating %s over %s regions", assay, feature_type)
  suffix <- paste0(assay, "_regions")
  collapse_script <- file.path(opts$repo_dir, "bin", "collapse_methylkit_regions.sh")
  regional_paths <- character(length(raw))
  for (i in seq_along(raw)) {
    source_path <- raw[[i]]@dbpath
    regional_paths[[i]] <- paste0(sub("\\.txt\\.bgz$", "", source_path), "_", suffix, ".txt.bgz")
    count_error <- NULL
    tryCatch(
      methylKit::regionCounts(
        raw[[i]],
        region_set$regions,
        cov.bases = 0,
        strand.aware = FALSE,
        chunk.size = 250000,
        save.db = TRUE,
        suffix = suffix
      ),
      error = function(e) count_error <<- conditionMessage(e)
    )
    if (!is.null(count_error) && !grepl("index build failed", count_error, fixed = TRUE)) {
      stopf("MethylKit region counting failed for sample '%s': %s", samples$sample_id[[i]], count_error)
    }
    status <- system2("bash", c(shQuote(collapse_script), shQuote(regional_paths[[i]])))
    if (!identical(status, 0L)) stopf("Failed to sort regional counts for sample '%s'", samples$sample_id[[i]])
  }
  regional <- methylKit::methRead(
    location = as.list(regional_paths),
    sample.id = as.list(samples$sample_id),
    assembly = opts$assembly,
    context = "CpG",
    resolution = "region",
    treatment = raw@treatment,
    dbtype = "tabix"
  )
  rows <- vector("list", length(regional))
  for (i in seq_along(regional)) {
    counts <- as.data.table(methylKit::getData(regional[[i]]))
    if (nrow(counts)) {
      counts[, region_key := coordinate_key(chr, start, end, strand)]
      counts <- counts[, .(region_key, coverage, methylated_reads = numCs, unmethylated_reads = numTs)]
    } else {
      counts <- data.table(region_key = character(), coverage = numeric(), methylated_reads = numeric(), unmethylated_reads = numeric())
    }
    result <- merge(copy(region_set$lookup), counts, by = "region_key", all.x = TRUE, sort = FALSE)
    result[, `:=`(
      sample_id = samples$sample_id[[i]],
      condition = samples$condition[[i]],
      assay = assay,
      coverage = fifelse(is.na(coverage), 0, coverage),
      methylated_reads = fifelse(is.na(methylated_reads), 0, methylated_reads),
      unmethylated_reads = fifelse(is.na(unmethylated_reads), 0, unmethylated_reads)
    )]
    result[, fraction := fifelse(coverage > 0, methylated_reads / coverage, NA_real_)]
    result[, fraction_percent := 100 * fraction]
    setcolorder(result, c("gene_id", "gene_name", "chr", "start", "end", "strand", "feature_type",
                         "sample_id", "condition", "assay", "coverage", "methylated_reads",
                         "unmethylated_reads", "fraction", "fraction_percent", "region_key"))
    rows[[i]] <- result
  }
  list(regional = regional, summary = rbindlist(rows, use.names = TRUE))
}

write_matrix <- function(summary, path) {
  matrix_data <- dcast(summary, gene_id + gene_name + chr + start + end + strand ~ sample_id,
                       value.var = "fraction", fill = NA_real_)
  fwrite(matrix_data, path, sep = "\t", na = "NA")
}

sample_qc <- function(summary) {
  summary[, .(
    genes_total = .N,
    genes_with_coverage = sum(coverage > 0),
    median_fraction = median(fraction, na.rm = TRUE),
    weighted_fraction = if (sum(coverage) > 0) sum(methylated_reads) / sum(coverage) else NA_real_,
    total_coverage = sum(coverage),
    total_methylated_reads = sum(methylated_reads),
    total_unmethylated_reads = sum(unmethylated_reads)
  ), by = .(sample_id, condition, assay, feature_type)]
}

plot_distributions <- function(summary, path) {
  plot_data <- summary[coverage > 0]
  p <- ggplot(plot_data, aes(x = sample_id, y = fraction_percent, fill = condition)) +
    geom_violin(scale = "width", trim = TRUE, linewidth = 0.25) +
    geom_boxplot(width = 0.13, outlier.shape = NA, linewidth = 0.3, fill = "white") +
    facet_wrap(~ assay, scales = "free_y") +
    labs(x = NULL, y = "Gene-level modification fraction (%)", title = "Gene-level fraction distributions") +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
  ggsave(path, p, width = max(7, 0.55 * uniqueN(plot_data$sample_id) + 3), height = 5.5, dpi = 160)
}

plot_weighted_sample_summary <- function(qc, path) {
  p <- ggplot(qc, aes(x = sample_id, y = 100 * weighted_fraction, fill = condition)) +
    geom_col() +
    facet_wrap(~ assay, scales = "free_y") +
    labs(x = NULL, y = "Coverage-weighted fraction (%)", title = "Coverage-weighted sample summaries") +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
  ggsave(path, p, width = max(7, 0.55 * uniqueN(qc$sample_id) + 3), height = 5, dpi = 160)
}

plot_pca <- function(summary, samples, path) {
  wide <- dcast(summary[coverage > 0], gene_id ~ sample_id, value.var = "fraction", fun.aggregate = mean, fill = NA_real_)
  sample_cols <- intersect(samples$sample_id, names(wide))
  if (length(sample_cols) < 2L) return(FALSE)
  matrix_data <- as.matrix(wide[, ..sample_cols])
  keep <- rowSums(is.finite(matrix_data)) == ncol(matrix_data)
  matrix_data <- matrix_data[keep, , drop = FALSE]
  if (nrow(matrix_data) < 2L || all(apply(matrix_data, 1, sd) == 0)) return(FALSE)
  matrix_data <- matrix_data[apply(matrix_data, 1, sd) > 0, , drop = FALSE]
  pc <- prcomp(t(matrix_data), center = TRUE, scale. = FALSE)
  variance <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  coordinates <- data.table(sample_id = rownames(pc$x), PC1 = pc$x[, 1])
  coordinates[, PC2 := if (ncol(pc$x) >= 2L) pc$x[, 2] else 0]
  coordinates <- merge(coordinates, as.data.table(samples)[, .(sample_id, condition)], by = "sample_id", sort = FALSE)
  p <- ggplot(coordinates, aes(PC1, PC2, color = condition, label = sample_id)) +
    geom_point(size = 3) +
    geom_text(vjust = -0.7, check_overlap = TRUE, size = 3) +
    labs(x = sprintf("PC1 (%.1f%%)", variance[[1L]]),
         y = sprintf("PC2 (%.1f%%)", if (length(variance) >= 2L) variance[[2L]] else 0),
         title = sprintf("PCA: %s", unique(summary$assay))) +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  ggsave(path, p, width = 7, height = 5.5, dpi = 160)
  TRUE
}

run_pairwise_dmr <- function(regional, region_set, samples, assay, feature_type, opts) {
  conditions <- unique(samples$condition)
  if (length(conditions) < 2L) return(data.table())
  pairs <- combn(conditions, 2L, simplify = FALSE)
  manifest <- vector("list", length(pairs))

  for (j in seq_along(pairs)) {
    reference <- pairs[[j]][[1L]]
    test_group <- pairs[[j]][[2L]]
    selected <- samples$condition %in% c(reference, test_group)
    pair_samples <- samples[selected, , drop = FALSE]
    treatment <- as.integer(pair_samples$condition == test_group)
    comparison <- sprintf("%s_vs_%s", test_group, reference)
    safe_comparison <- gsub("[^A-Za-z0-9_.-]+", "_", comparison)
    prefix <- sprintf("%s_%s_%s", assay, feature_type, safe_comparison)
    log_message("DMR: %s (%s; positive difference means %s > %s)", comparison, assay, test_group, reference)

    pair_raw <- methylKit::reorganize(regional, sample.ids = pair_samples$sample_id, treatment = treatment)
    united <- methylKit::unite(pair_raw, destrand = FALSE, min.per.group = opts$min_per_group,
                               mc.cores = opts$cores, save.db = FALSE)
    n_tested <- nrow(methylKit::getData(united))
    if (!n_tested) {
      warning(sprintf("No regions had sufficient coverage for comparison %s (%s)", comparison, assay))
      manifest[[j]] <- data.table(assay, feature_type, comparison, reference, test = test_group,
                                  regions_tested = 0L, significant_regions = 0L, result_file = NA_character_)
      next
    }

    replicated <- all(table(pair_samples$condition) >= 2L)
    diff <- methylKit::calculateDiffMeth(
      united,
      overdispersion = if (replicated) "MN" else "none",
      test = if (replicated) "F" else "Chisq",
      adjust = "BH",
      slim = FALSE,
      mc.cores = opts$cores,
      save.db = FALSE
    )
    result <- as.data.table(methylKit::getData(diff))
    result[, region_key := coordinate_key(chr, start, end, strand)]
    result <- merge(result, copy(region_set$lookup), by = "region_key", all.x = TRUE, allow.cartesian = TRUE, sort = FALSE)
    result[, `:=`(
      assay = assay,
      feature_type = feature_type,
      comparison = comparison,
      reference_condition = reference,
      test_condition = test_group,
      significant = !is.na(qvalue) & qvalue <= opts$dmr_qvalue & abs(meth.diff) >= opts$dmr_difference
    )]
    result[, abs_meth_diff := abs(meth.diff)]
    setorder(result, qvalue, -abs_meth_diff, na.last = TRUE)
    all_path <- file.path(opts$outdir, "dmr", paste0(prefix, ".all.tsv"))
    sig_path <- file.path(opts$outdir, "dmr", paste0(prefix, ".significant.tsv"))
    fwrite(result, all_path, sep = "\t", na = "NA")
    fwrite(result[significant == TRUE], sig_path, sep = "\t", na = "NA")

    plot_data <- result[is.finite(meth.diff) & is.finite(qvalue)]
    if (nrow(plot_data)) {
      plot_data[, neg_log10_q := -log10(pmax(qvalue, .Machine$double.xmin))]
      p <- ggplot(plot_data, aes(meth.diff, neg_log10_q, color = significant)) +
        geom_point(alpha = 0.65, size = 1.2) +
        scale_color_manual(values = c(`FALSE` = "grey65", `TRUE` = "#c43c39")) +
        geom_vline(xintercept = c(-opts$dmr_difference, opts$dmr_difference), linetype = 2, linewidth = 0.3) +
        geom_hline(yintercept = -log10(opts$dmr_qvalue), linetype = 2, linewidth = 0.3) +
        labs(x = sprintf("Methylation difference: %s - %s (percentage points)", test_group, reference),
             y = "-log10(adjusted p-value)", title = sprintf("%s: %s", assay, comparison), color = "Significant") +
        theme_bw(base_size = 10) + theme(legend.position = "bottom")
      ggsave(file.path(opts$outdir, "plots", paste0(prefix, ".volcano.png")), p, width = 7, height = 5.5, dpi = 160)
    }

    manifest[[j]] <- data.table(
      assay, feature_type, comparison, reference, test = test_group,
      regions_tested = nrow(result), significant_regions = sum(result$significant, na.rm = TRUE),
      result_file = file.path("dmr", basename(all_path))
    )
  }
  rbindlist(manifest, use.names = TRUE, fill = TRUE)
}

html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

html_table <- function(data) {
  if (!nrow(data)) return("<p>None.</p>")
  values <- copy(as.data.table(data))
  for (name in names(values)) {
    if (is.numeric(values[[name]])) values[[name]] <- format(values[[name]], digits = 4, trim = TRUE)
    values[[name]][is.na(values[[name]])] <- "NA"
  }
  header <- paste(sprintf("<th>%s</th>", html_escape(names(values))), collapse = "")
  body <- apply(values, 1, function(row) paste0("<tr>", paste(sprintf("<td>%s</td>", html_escape(row)), collapse = ""), "</tr>"))
  paste0("<table><thead><tr>", header, "</tr></thead><tbody>", paste(body, collapse = "\n"), "</tbody></table>")
}

write_html_report <- function(opts, samples, qc, dmr_manifest, plot_files) {
  dmr_note <- if (uniqueN(samples$condition) > 1L) {
    sprintf("Pairwise DMR analysis ran for %d condition(s). Positive methylation differences are test minus reference.", uniqueN(samples$condition))
  } else {
    "All samples have the same condition; DMR analysis was skipped."
  }
  images <- paste(sprintf('<figure><img src="plots/%s" alt="%s"><figcaption>%s</figcaption></figure>',
                          basename(plot_files), html_escape(basename(plot_files)), html_escape(basename(plot_files))), collapse = "\n")
  html <- paste0(
    "<!doctype html><html><head><meta charset=\"utf-8\"><title>MethylKit CX report summary</title>",
    "<style>body{font-family:Arial,sans-serif;max-width:1200px;margin:2rem auto;padding:0 1rem;color:#222}",
    "table{border-collapse:collapse;width:100%;font-size:.9rem}th,td{border:1px solid #ddd;padding:.4rem;text-align:left}",
    "th{background:#f2f5f7}figure{margin:2rem 0}img{max-width:100%;height:auto}code{background:#f4f4f4;padding:.1rem .25rem}</style></head><body>",
    "<h1>MethylKit CX report summary</h1>",
    sprintf("<p><b>Assembly:</b> %s<br><b>Input mode:</b> %s<br><b>Samples:</b> %d<br><b>Conditions:</b> %s<br><b>Minimum CpG coverage:</b> %d</p>",
            html_escape(opts$assembly), html_escape(opts$detected_input_mode), nrow(samples),
            html_escape(paste(unique(samples$condition), collapse = ", ")), opts$mincov),
    sprintf("<p>%s</p>", html_escape(dmr_note)),
    "<h2>Sample metrics</h2>", html_table(qc),
    "<h2>Plots</h2>", images,
    "<h2>DMR comparisons</h2>", html_table(dmr_manifest),
    "<h2>Output guide</h2><p>Long-form gene summaries and sample matrices are in <code>tables/</code>. ",
    "All tested and thresholded DMR tables are in <code>dmr/</code>. MethylKit's tabix-backed intermediates are in <code>methylkit_db/</code>.</p>",
    "</body></html>"
  )
  writeLines(html, file.path(opts$outdir, "summary_report.html"), useBytes = TRUE)
}
