# ============================================================================
# R1 degree-preserving null (formal TaxID network only).
# Identical null definition to frozen 03B: same-edge swap preserving host and
# virus node degrees; seed = SEED + 100000 + iteration; target swaps =
# min(FIG3_SWAP_MULTIPLIER * n_edges, FIG3_MAX_SWAPS). RdRP65 branch REMOVED.
# Usage: Rscript R1_03B_degree_preserving_null.R <OUTDIR> <ITER_OVERRIDE|0>
# ============================================================================
suppressPackageStartupMessages({library(data.table); library(Matrix); library(parallel)})
args <- commandArgs(trailingOnly = TRUE)
OUTDIR <- args[1]; ITER_OVERRIDE <- if (length(args) >= 2) as.integer(args[2]) else 0L
if (is.na(OUTDIR)) stop("usage: R1_03B_degree_preserving_null.R <OUTDIR> [ITER]")

SCRIPTS <- Sys.getenv("R1_SCRIPTS",
  unset = "HPC_ROOT/project/biye/0_newstart/0_rawseq/final_three_source/three_source_revision_R1/5_analysis/03_host_constraint_taxid/scripts")
source(file.path(SCRIPTS, "R1_config.R"))
source(file.path(SCRIPTS, "00_helpers.R"))
dir.create(file.path(OUTDIR, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTDIR, "qc"), recursive = TRUE, showWarnings = FALSE)

o <- readRDS(file.path(OUTDIR, "work", "03_main_objects.rds"))
ITER <- if (ITER_OVERRIDE > 0L) ITER_OVERRIDE else FIG3_NULL_ITER

randomize_edges <- function(edge_dt, n_swaps, seed) {
  set.seed(seed); h <- edge_dt$host_index; v <- edge_dt$virus_index; ne <- length(h)
  env <- new.env(hash = TRUE, parent = emptyenv()); key <- function(a, b) paste0(a, "/", b)
  for (k in seq_len(ne)) env[[key(h[k], v[k])]] <- TRUE
  done <- 0L; att <- 0L; maxatt <- max(1000L, n_swaps * 30L)
  while (done < n_swaps && att < maxatt) {
    att <- att + 1L; z <- sample.int(ne, 2L); e1 <- z[1]; e2 <- z[2]
    h1 <- h[e1]; h2 <- h[e2]; v1 <- v[e1]; v2 <- v[e2]
    if (h1 == h2 || v1 == v2) next
    k1 <- key(h1, v2); k2 <- key(h2, v1)
    if (exists(k1, env, inherits = FALSE) || exists(k2, env, inherits = FALSE)) next
    rm(list = c(key(h1, v1), key(h2, v2)), envir = env)
    env[[k1]] <- TRUE; env[[k2]] <- TRUE; v[e1] <- v2; v[e2] <- v1; done <- done + 1L
  }
  list(h = h, v = v, swaps_done = done, attempts = att)
}

run_null <- function(edges, nvirus, pair_mask, iter, label, seed0) {
  pi_ <- o$pair_i[pair_mask]; pj_ <- o$pair_j[pair_mask]; dd <- o$dist[pair_mask]
  nh <- nrow(o$host); nswap <- min(FIG3_SWAP_MULTIPLIER * nrow(edges), FIG3_MAX_SWAPS)
  worker <- function(it) {
    rr <- randomize_edges(edges, nswap, seed0 + it)
    X <- sparseMatrix(i = rr$h, j = rr$v, x = 1, dims = c(nh, nvirus))
    S <- tcrossprod(X); sh <- as.integer(as.numeric(S[cbind(pi_, pj_)]) > 0)
    sm <- data.table(taxonomy_distance = dd, share = sh)[
      , .(total_pairs = .N, positive_pairs = sum(share), sharing_probability = mean(share)),
      by = taxonomy_distance][order(taxonomy_distance)]
    fit <- fit_binomial_aggregated(sm, paste0(label, "_null_", it))
    fit[, `:=`(iteration = it, swaps_requested = nswap,
               swaps_done = rr$swaps_done, attempts = rr$attempts)]
    sm[, `:=`(iteration = it, swaps_requested = nswap, swaps_done = rr$swaps_done)]
    list(fit = fit, dist = sm)
  }
  z <- mclapply(seq_len(iter), worker, mc.cores = min(NCORES, iter),
                mc.preschedule = TRUE, mc.cleanup = TRUE)
  if (any(vapply(z, function(x) inherits(x, "try-error"), logical(1))))
    stop("mclapply worker error")
  list(fit = rbindlist(lapply(z, `[[`, "fit"), fill = TRUE),
       dist = rbindlist(lapply(z, `[[`, "dist"), fill = TRUE),
       swaps_requested = nswap)
}

summarize_null <- function(z, observed_beta, prefix) {
  f <- z$fit; d <- z$dist
  p <- (sum(f$beta <= observed_beta, na.rm = TRUE) + 1) / (sum(is.finite(f$beta)) + 1)
  bsum <- data.table(
    observed_beta = observed_beta,
    null_iter = sum(is.finite(f$beta)),
    null_beta_median = median(f$beta, na.rm = TRUE),
    null_beta_q025 = quantile(f$beta, .025, na.rm = TRUE),
    null_beta_q975 = quantile(f$beta, .975, na.rm = TRUE),
    empirical_p_more_negative = p,
    swaps_requested = z$swaps_requested,
    median_swap_completion = median(f$swaps_done / pmax(f$swaps_requested, 1), na.rm = TRUE))
  dsum <- d[, .(null_iteration_n = uniqueN(iteration),
                null_probability_mean = mean(sharing_probability),
                null_probability_median = median(sharing_probability),
                null_probability_q025 = quantile(sharing_probability, .025),
                null_probability_q975 = quantile(sharing_probability, .975)),
            by = taxonomy_distance][order(taxonomy_distance)]
  fwrite(f, file.path(OUTDIR, "tables", paste0(prefix, "_null_beta_iterations.tsv")), sep = "\t", na = "", quote = FALSE)
  fwrite(d, file.path(OUTDIR, "tables", paste0(prefix, "_null_distance_iterations.tsv")), sep = "\t", na = "", quote = FALSE)
  fwrite(bsum, file.path(OUTDIR, "tables", paste0(prefix, "_null_beta_summary.tsv")), sep = "\t", na = "", quote = FALSE)
  fwrite(dsum, file.path(OUTDIR, "tables", paste0(prefix, "_null_distance_summary.tsv")), sep = "\t", na = "", quote = FALSE)
  bsum
}

formal_mask <- rep(TRUE, length(o$pair_i))
formal <- run_null(o$formal_edges, o$formal_nvirus, formal_mask, ITER, "formal", SEED + 100000L)
fs <- summarize_null(formal, o$formal_observed$beta[1], "06_formal_taxid_degree_preserving")
qc <- data.table(network = "formal_taxid", dataset = o$dataset,
                 iterations = ITER, swaps_requested = fs$swaps_requested,
                 median_swap_completion = fs$median_swap_completion)
fwrite(qc, file.path(OUTDIR, "qc", "02_Fig3_null_QC.tsv"), sep = "\t", na = "", quote = FALSE)
cat(sprintf("R1-03B %s PASS | iter=%d swaps_req=%d median_completion=%.4f beta_null_median=%.4f p=%.4g\n",
            o$dataset, ITER, fs$swaps_requested, fs$median_swap_completion,
            fs$null_beta_median, fs$empirical_p_more_negative))
print(qc)
flush.console(); invisible(gc())
if (!interactive()) quit(save = "no", status = 0, runLast = FALSE)
