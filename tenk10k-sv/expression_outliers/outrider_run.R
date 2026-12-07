#!/usr/bin/env Rscript
# Step 3 of the expression outlier analysis: OUTRIDER on one cell type's summed counts.
#
# Launched by outrider_runner.py, which embeds this file in the job. Tested on synthetic counts with
# OUTRIDER 1.18.1 (the CPG image's version) and 1.28.1, both implementations. Not yet run on real data.
#
# Input:  the 22 per-chromosome sum_counts files of one cell type (gene_expression_stats.py), each one row
#         per donor: individual, n_cells, total_counts, then the summed raw count of every gene.
# Model:  OUTRIDER (Brechtmann et al. 2018): negative binomial per gene, with confounders learned from the
#         data by an autoencoder. OUTRIDER takes no known covariates, so sex, age, genotype PCs and RNA PCs
#         are NOT in this model; the autoencoder is expected to capture what they capture.
# Output: {out}.results.tsv.gz   one row per donor x gene: p-value, adjusted p-value, Z-score, log2 fold
#                                change, raw and normalised counts (OUTRIDER's results(all = TRUE))
#         {out}.summary.tsv      what was run: versions, donors, genes, outlier counts
#         {out}.ods.rds          the fitted OutriderDataSet
#
# Rscript outrider_run.R <file list> <out prefix> <min cells> <min median count> <implementation> <q> <cores>

suppressPackageStartupMessages({
  library(OUTRIDER)
  library(data.table)
  library(BiocParallel)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 7)
files <- readLines(args[1])
missing_files <- files[!file.exists(files)]
if (length(missing_files)) stop("input files not found: ", paste(head(missing_files, 3), collapse = ", "))
out <- args[2]
min_cells <- as.integer(args[3])
min_median_count <- as.numeric(args[4])
implementation <- args[5]
q <- args[6] # "auto" or an integer
cores <- as.integer(args[7])

meta_cols <- c("individual", "n_cells", "total_counts")

# ---- read and join the chromosomes --------------------------------------------------------------------
meta <- NULL
parts <- list()
for (f in files) {
  # gzip -dc rather than fread(f): reading .gz directly needs the R.utils package
  d <- fread(cmd = paste("gzip -dc", shQuote(f)), check.names = FALSE)
  stopifnot(all(meta_cols %in% names(d)))
  if (is.null(meta)) {
    meta <- d[, ..meta_cols]
  } else if (!identical(d$individual, meta$individual)) {
    stop("donors differ between chromosome files: ", f)
  }
  m <- as.matrix(d[, setdiff(names(d), meta_cols), with = FALSE])
  parts[[length(parts) + 1]] <- m
  cat(sprintf("%s: %d donors x %d genes\n", basename(f), nrow(m), ncol(m)))
}
counts <- do.call(cbind, parts) # donors x genes
rownames(counts) <- meta$individual
if (anyDuplicated(colnames(counts))) {
  dup <- unique(colnames(counts)[duplicated(colnames(counts))])
  stop("gene names are not unique (within a file or across chromosomes): ", paste(head(dup, 5), collapse = ", "))
}
if (anyNA(counts) || any(counts < 0)) stop("summed counts contain missing or negative values")
n_donors_all <- nrow(counts)
n_genes_all <- ncol(counts)

# ---- donor floor, then gene filter on the donors that are kept ----------------------------------------
keep_donor <- meta$n_cells >= min_cells
counts <- counts[keep_donor, , drop = FALSE]
meta <- meta[keep_donor]
cat(sprintf("donors with >= %d cells: %d of %d\n", min_cells, nrow(counts), n_donors_all))
if (nrow(counts) < 50) stop("fewer than 50 donors pass the cell floor")

median_count <- apply(counts, 2, median)
keep_gene <- median_count >= min_median_count
counts <- counts[, keep_gene, drop = FALSE]
cat(sprintf("genes with median donor count >= %g: %d of %d\n", min_median_count, ncol(counts), n_genes_all))
if (ncol(counts) < 100) stop("fewer than 100 genes pass the expression filter")

storage.mode(counts) <- "integer"
ods <- OutriderDataSet(countData = t(counts)) # genes x donors

# ---- encoding dimension -------------------------------------------------------------------------------
# The number of hidden factors, chosen by optimal hard thresholding of the singular values (Gavish and
# Donoho 2014). OUTRIDER does this itself from v1.26.2; older versions, including the 1.18.1 in the CPG
# image, fall back to a rule of thumb (3.7 + 0.16 x samples, about 156 for 950 donors) that is slow to fit
# and removes far more than the data support. Computing it here, the same way as OUTRIDER's estimateBestQ,
# makes the result independent of the package version.
oht_encoding_dim <- function(ods) {
  ods <- estimateSizeFactors(ods)
  norm <- t(t(counts(ods, normalized = FALSE)) / sizeFactors(ods))
  l <- log2((norm + 1) / (rowMeans(norm) + 1))
  s <- apply(l, 1, sd)
  z <- ((l - rowMeans(l)) / s)[s > 0, , drop = FALSE] # a gene with no variation would give NaN and break svd
  if (ncol(z) > nrow(z)) z <- t(z)
  sv <- svd(z)$d
  beta <- ncol(z) / nrow(z)
  # median of the Marchenko-Pastur distribution with aspect ratio beta
  lo <- (1 - sqrt(beta))^2
  hi <- (1 + sqrt(beta))^2
  mp_density <- function(x) sqrt(pmax((hi - x) * (x - lo), 0)) / (2 * pi * beta * x)
  mp_cdf <- function(t) integrate(mp_density, lo, t, rel.tol = 1e-8)$value
  mp_median <- uniroot(function(t) mp_cdf(t) - 0.5, c(lo, hi), tol = 1e-8)$root
  omega <- sqrt(2 * (beta + 1) + 8 * beta / (beta + 1 + sqrt(beta^2 + 14 * beta + 1))) / sqrt(mp_median)
  above <- which(sv > omega * median(sv))
  if (length(above)) max(above) else 2L
}
if (q == "auto") {
  q <- as.character(oht_encoding_dim(ods))
  cat("encoding dimension by optimal hard thresholding:", q, "\n")
}
q <- max(2L, as.integer(q))

# ---- OUTRIDER -----------------------------------------------------------------------------------------
# The wrapper runs: size factors, confounder control, negative binomial fit, p-values, Z-scores.
bp <- if (cores > 1) MulticoreParam(cores) else SerialParam()
cat(sprintf("OUTRIDER %s, implementation = %s, q = %d, cores = %d\n",
            as.character(packageVersion("OUTRIDER")), implementation, q, cores))
started <- Sys.time()
ods <- OUTRIDER(ods, q = q, implementation = implementation, BPPARAM = bp)
minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
cat(sprintf("fitted in %.1f minutes\n", minutes))

# ---- outputs ------------------------------------------------------------------------------------------
# round = 4: the default of 2 decimals is too coarse for Z-scores that will be thresholded and ranked
res <- as.data.table(results(ods, all = TRUE, round = 4))
# OUTRIDER's zScore is computed on log2 normalised counts and is not calibrated for sparse genes; the
# p-value comes from the negative binomial model and is. zFromP puts the p-value on a signed normal scale
# (|zFromP| > 3 is p < 0.0027), which is what should be thresholded and combined across cell types.
res[, zFromP := sign(l2fc) * qnorm(pmax(pValue, 1e-300) / 2, lower.tail = FALSE)]
cat("result columns:", paste(names(res), collapse = ", "), "\n")
fwrite(res, paste0(out, ".results.tsv.gz"), sep = "\t", compress = "gzip")
saveRDS(ods, paste0(out, ".ods.rds"))

count_if <- function(col, f) if (col %in% names(res)) sum(f(res[[col]]), na.rm = TRUE) else NA
summary <- data.table(
  outrider_version = as.character(packageVersion("OUTRIDER")),
  implementation = implementation,
  q_requested = args[6],
  q_used = q,
  min_cells = min_cells,
  min_median_count = min_median_count,
  n_donors_all = n_donors_all,
  n_donors = nrow(counts),
  n_genes_all = n_genes_all,
  n_genes = ncol(counts),
  n_tests = nrow(res),
  n_padj_lt_0.05 = count_if("padjust", function(x) x < 0.05),
  n_p_lt_0.0027 = count_if("pValue", function(x) x < 0.0027), # the two-sided |Z| > 3 tail of a normal
  n_p_lt_0.0027_up = sum(res$pValue < 0.0027 & res$l2fc > 0, na.rm = TRUE),
  n_p_lt_0.0027_down = sum(res$pValue < 0.0027 & res$l2fc < 0, na.rm = TRUE),
  fit_minutes = round(minutes, 1)
)
fwrite(summary, paste0(out, ".summary.tsv"), sep = "\t")
print(t(summary))
