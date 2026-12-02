#!/usr/bin/env Rscript
# 06_chronos_kc_gmyc.R
# Standardized R module for ultrametric calibration, normalized Kendall-Colijn
# branch/topology diagnostics, and single-threshold GMYC cross-checked against mPTP:
#   1) Roots ML tree on outgroup and prunes outgroup before chronos/GMYC
#   2) Collapses residual near-zero haplotypes (patristic d < 1e-5; protects own samples)
#   3) Fits chronos() under strict, correlated, and relaxed clock models
#   4) Normalizes mean root-to-tip height of ML_ingroup to 1.0 before Kendall-Colijn (lambda=0, 1)
#   5) Runs single-threshold GMYC (with tryCatch protection for null models)
#   6) Integrates mandatory mPTP --ml --multi counts and updates global summary CSV
#
# Usage:
#   Rscript scripts/06_chronos_kc_gmyc.R <treefile> <outgroup_tip> <out_dir> <prefix> [focal_sample] [focal_acc]

suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
  library(splits)
})

# Support either legacy treescape or modern CRAN successor treespace
if (requireNamespace("treescape", quietly = TRUE)) {
  suppressPackageStartupMessages(library(treescape))
  kc_dist <- function(t1, t2, lambda) treescape::treeDist(t1, t2, lambda = lambda)
} else if (requireNamespace("treespace", quietly = TRUE)) {
  suppressPackageStartupMessages(library(treespace))
  kc_dist <- function(t1, t2, lambda) treespace::treeDist(t1, t2, lambda = lambda)
} else {
  stop("Neither 'treescape' nor 'treespace' is installed. Run: Rscript env/install_r_deps.R")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript scripts/06_chronos_kc_gmyc.R <treefile> <outgroup_tip> <out_dir> <prefix> [focal_sample] [focal_acc]")
}

treefile     <- args[1]
outgroup_tip <- args[2]
dir_out      <- args[3]
prefix       <- args[4]
focal_sample <- if (length(args) >= 5) args[5] else ""
focal_acc    <- if (length(args) >= 6) args[6] else ""

# 1. Root ML tree on outgroup and prune outgroup
tr_raw <- read.tree(treefile)
if (!(outgroup_tip %in% tr_raw$tip.label)) {
  stop("Outgroup tip not found in tree: ", outgroup_tip)
}
tr_rooted <- root(tr_raw, outgroup = outgroup_tip, resolve.root = TRUE)
write.tree(tr_rooted, file = file.path(dir_out, paste0(prefix, "_ml_enraizado_con_og.tre")))

tr_in <- drop.tip(tr_rooted, outgroup_tip)
cat("[06] ML ingroup tips (after pruning outgroup):", Ntip(tr_in), "\n")

# Optional focal clade diagnostic
if (nzchar(focal_sample) && nzchar(focal_acc)) {
  tip_m <- tr_in$tip.label[grepl(focal_sample, tr_in$tip.label, fixed = TRUE)]
  tip_a <- tr_in$tip.label[grepl(focal_acc, tr_in$tip.label, fixed = TRUE)]
  if (length(tip_m) >= 1 && length(tip_a) >= 1) {
    mrca_id <- getMRCA(tr_in, c(tip_m[1], tip_a[1]))
    d_ml <- cophenetic(tr_in)
    sup <- if (!is.null(tr_in$node.label)) tr_in$node.label[mrca_id - Ntip(tr_in)] else NA
    cat(sprintf("[06] Focal clade: %s + %s -> patristic=%.4f | support=%s | n_tips=%d\n",
                tip_m[1], tip_a[1], d_ml[tip_m[1], tip_a[1]], sup, length(extract.clade(tr_in, mrca_id)$tip.label)))
  }
}

# 2. Collapse near-zero haplotypes (d < 1e-5), always protecting own samples (^[0-9])
d_mat <- cophenetic(tr_in)
tip_ord <- rownames(d_mat)
is_prot <- grepl("^[0-9]", tip_ord) |
           (nzchar(focal_sample) & grepl(focal_sample, tip_ord, fixed = TRUE)) |
           (nzchar(focal_acc) & grepl(focal_acc, tip_ord, fixed = TRUE))
tip_ord <- c(tip_ord[is_prot], tip_ord[!is_prot])
d_mat <- d_mat[tip_ord, tip_ord]

drop_tips <- character(0)
n <- nrow(d_mat)
if (n >= 2) {
  for (i in 1:(n - 1)) {
    if (!(rownames(d_mat)[i] %in% drop_tips)) {
      dups <- rownames(d_mat)[(i + 1):n][d_mat[i, (i + 1):n] < 1e-5]
      dups <- dups[!(grepl("^[0-9]", dups) |
                     (nzchar(focal_sample) & grepl(focal_sample, dups, fixed = TRUE)) |
                     (nzchar(focal_acc) & grepl(focal_acc, dups, fixed = TRUE)))]
      drop_tips <- c(drop_tips, dups)
    }
  }
}

tr_hap <- if (length(drop_tips) > 0) drop.tip(tr_in, drop_tips) else tr_in
if (!is.binary(tr_hap)) tr_hap <- multi2di(tr_hap)
tr_hap$edge.length[tr_hap$edge.length <= 0] <- 1e-6
write.tree(tr_hap, file = file.path(dir_out, paste0(prefix, "_ml_ingroup_hap.tre")))
cat("[06] Unique haplotypes retained for chronos/GMYC:", Ntip(tr_hap), "(collapsed d<1e-5:", length(drop_tips), ")\n")

# Normalize mean root-to-tip height of ML_ingroup to 1.0 for fair KC lambda=1 comparison
mean_h <- mean(node.depth.edgelength(tr_hap)[seq_len(Ntip(tr_hap))])
tr_hap_norm <- tr_hap
if (mean_h > 0) tr_hap_norm$edge.length <- tr_hap$edge.length / mean_h
cat(sprintf("[06] Mean ML_ingroup root-to-tip height: %.4f -> normalized to %.4f\n",
            mean_h, mean(node.depth.edgelength(tr_hap_norm)[seq_len(Ntip(tr_hap_norm))])))

# 3. Fit chronos (strict, correlated, relaxed) + GMYC single-threshold
models <- list(
  strict     = list(model = "discrete",   lambda = 1, control = chronos.control(nb.rate.cat = 1)),
  correlated = list(model = "correlated", lambda = 1, control = chronos.control()),
  relaxed    = list(model = "relaxed",    lambda = 1, control = chronos.control())
)

ultra_trees <- list()
gmyc_rows <- list()

extract_sp <- function(nm) {
  vapply(nm, function(x) {
    m <- regexpr("^[A-Z][a-z]+_[a-z]+", x, perl = TRUE)
    if (m > 0) regmatches(x, m) else x
  }, character(1), USE.NAMES = FALSE)
}

for (mn in names(models)) {
  cfg <- models[[mn]]
  cat("\n--- chronos model:", mn, "---\n")
  warned <- FALSE
  u <- tryCatch(
    withCallingHandlers({
      tr <- chronos(tr_hap, lambda = cfg$lambda, model = cfg$model, control = cfg$control, quiet = TRUE)
      class(tr) <- "phylo"
      tr
    }, warning = function(w) {
      warned <<- TRUE
      invokeRestart("muffleWarning")
    }),
    error = function(e) {
      cat("  [chronos error]:", conditionMessage(e), "\n")
      NULL
    }
  )
  if (is.null(u)) next
  if (min(u$edge.length) <= 0) u$edge.length[u$edge.length <= 0] <- 1e-6
  write.tree(u, file = file.path(dir_out, paste0(prefix, "_ultra_", mn, ".tre")))
  ultra_trees[[mn]] <- u

  g_res <- tryCatch(gmyc(u, method = "single", quiet = TRUE), error = function(e) {
    cat("  [GMYC error]:", conditionMessage(e), "\n")
    NULL
  })
  if (is.null(g_res)) next

  sl <- tryCatch(spec.list(g_res), error = function(e) {
    cat("  [spec.list warning]:", conditionMessage(e), "(possible null model)\n")
    NULL
  })
  lr     <- 2 * (max(g_res$likelihood) - g_res$likelihood[1])
  pval   <- signif(1 - pchisq(lr, df = 2), 3)
  thresh <- round(g_res$threshold.time[which.max(g_res$likelihood)], 4)

  if (is.null(sl)) {
    gmyc_rows[[mn]] <- data.frame(
      modelo = mn, convergio = !warned, clusters = NA_integer_, entidades = NA_integer_,
      singletons = NA_integer_, umbral = thresh, p_valor = pval, stringsAsFactors = FALSE
    )
    next
  }

  sl$especie <- extract_sp(as.character(sl$sample_name))
  write.csv(sl, file.path(dir_out, paste0(prefix, "_gmyc_", mn, ".csv")), row.names = FALSE)

  tryCatch({
    pdf(file.path(dir_out, paste0(prefix, "_gmyc_", mn, ".pdf")), width = 10, height = 12)
    plot(g_res)
    dev.off()
  }, error = function(e) try(dev.off(), silent = TRUE))

  tab <- table(sl$GMYC_spec)
  gmyc_rows[[mn]] <- data.frame(
    modelo = mn, convergio = !warned, clusters = sum(tab > 1),
    entidades = length(tab), singletons = sum(tab == 1),
    umbral = thresh, p_valor = pval, stringsAsFactors = FALSE
  )
}

# 4. Parse mandatory mPTP --ml --multi output
mptp_file <- file.path(dir_out, paste0(prefix, "_mptp_multi.txt"))
mptp_ent <- NA_integer_; mptp_sing <- NA_integer_
if (file.exists(mptp_file)) {
  ln <- readLines(mptp_file, warn = FALSE)
  sp_idx <- grep("^Species [0-9]+:", ln)
  mptp_ent <- length(sp_idx)
  if (mptp_ent > 0) {
    sizes <- vapply(seq_len(mptp_ent), function(k) {
      i1 <- sp_idx[k] + 1L
      i2 <- if (k < mptp_ent) sp_idx[k + 1L] - 1L else length(ln)
      sum(nzchar(trimws(ln[i1:i2])))
    }, integer(1))
    mptp_sing <- sum(sizes == 1L)
  }
}

# 5. Normalized Kendall-Colijn metric (lambda = 0 and lambda = 1)
kc_rows <- list()
add_kc <- function(lbl, t1, t2) {
  if (is.null(t1) || is.null(t2)) return()
  kc_rows[[length(kc_rows) + 1]] <<- data.frame(
    comparacion = lbl,
    kc_lambda_0 = round(kc_dist(t1, t2, lambda = 0), 4),
    kc_lambda_1 = round(kc_dist(t1, t2, lambda = 1), 4),
    stringsAsFactors = FALSE
  )
}
for (mn in names(ultra_trees)) add_kc(paste0("ML_norm vs ", mn), tr_hap_norm, ultra_trees[[mn]])
add_kc("strict vs correlated",  ultra_trees[["strict"]],     ultra_trees[["correlated"]])
add_kc("strict vs relaxed",     ultra_trees[["strict"]],     ultra_trees[["relaxed"]])
add_kc("correlated vs relaxed", ultra_trees[["correlated"]], ultra_trees[["relaxed"]])

kc_df   <- do.call(rbind, kc_rows)
gmyc_df <- do.call(rbind, gmyc_rows)
gmyc_df$mptp_multi_ent  <- mptp_ent
gmyc_df$mptp_multi_sing <- mptp_sing

write.csv(kc_df,   file.path(dir_out, paste0(prefix, "_kendall_colijn.csv")), row.names = FALSE)
write.csv(gmyc_df, file.path(dir_out, paste0(prefix, "_resumen_chronos_gmyc.csv")), row.names = FALSE)

# 6. Update global summary CSV in parent directory
global_csv <- file.path(dirname(dir_out), "resumen_global_actualizado.csv")
get_val <- function(df, mod, col) { h <- df[df$modelo == mod, col]; if (length(h) == 0) NA else h[1] }
get_kc1 <- function(comp) { h <- kc_df$kc_lambda_1[kc_df$comparacion == comp]; if (length(h) == 0) NA_real_ else h[1] }

row_glob <- data.frame(
  genero = prefix, hap_gmyc = Ntip(tr_hap), outgroup = outgroup_tip,
  gmyc_strict_ent = get_val(gmyc_df, "strict", "entidades"),
  gmyc_strict_sing = get_val(gmyc_df, "strict", "singletons"),
  gmyc_corr_ent = get_val(gmyc_df, "correlated", "entidades"),
  gmyc_corr_sing = get_val(gmyc_df, "correlated", "singletons"),
  gmyc_corr_p = get_val(gmyc_df, "correlated", "p_valor"),
  gmyc_relax_ent = get_val(gmyc_df, "relaxed", "entidades"),
  mptp_multi_ent = mptp_ent, mptp_multi_sing = mptp_sing,
  kc1_mlnorm_corr = get_kc1("ML_norm vs correlated"),
  kc1_strict_corr = get_kc1("strict vs correlated"),
  stringsAsFactors = FALSE
)
if (file.exists(global_csv)) {
  prev <- read.csv(global_csv, stringsAsFactors = FALSE)
  glob_out <- rbind(prev[prev$genero != prefix, , drop = FALSE], row_glob)
} else {
  glob_out <- row_glob
}
write.csv(glob_out, global_csv, row.names = FALSE)

cat("\n=== KENDALL-COLIJN METRIC (ML_ingroup normalized to height 1.0) ===\n")
print(kc_df, row.names = FALSE)
cat("\n=== CHRONOS + GMYC + mPTP SUMMARY ===\n")
print(gmyc_df, row.names = FALSE)
