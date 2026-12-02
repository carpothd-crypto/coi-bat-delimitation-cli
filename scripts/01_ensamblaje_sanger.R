#!/usr/bin/env Rscript
# 01_ensamblaje_sanger.R
# Assembles paired Forward/Reverse Sanger chromatograms (.ab1) into consensus
# sequences using sangeranalyseR with Mott M1 quality trimming (default 0.001 ~ Q30).
# Logs every sample (including failed assemblies with failure reason) to CSV.
#
# Usage:
#   Rscript scripts/01_ensamblaje_sanger.R [max_samples] [mott_cutoff] [ab1_dir] [out_dir] [make_html] [fwd_suffix] [rev_suffix]
#
# Example:
#   Rscript scripts/01_ensamblaje_sanger.R 0 0.001 raw_ab1 work/consensos 0 _M13F.ab1 _M13R-pUC.ab1

suppressPackageStartupMessages({
  library(sangeranalyseR)
  library(Biostrings)
})

args <- commandArgs(trailingOnly = TRUE)
max_samples <- if (length(args) >= 1 && nzchar(args[1])) as.integer(args[1]) else 0L
mott_cutoff <- if (length(args) >= 2 && nzchar(args[2])) as.numeric(args[2]) else 0.001
dir_ab1     <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "raw_ab1"
dir_out     <- if (length(args) >= 4 && nzchar(args[4])) args[4] else "work/consensos"
make_html   <- if (length(args) >= 5 && nzchar(args[5])) as.integer(args[5]) else 0L
suf_F       <- if (length(args) >= 6 && nzchar(args[6])) args[6] else "_M13F.ab1"
suf_R       <- if (length(args) >= 7 && nzchar(args[7])) args[7] else "_M13R-pUC.ab1"
min_read_len <- 20L

if (!dir.exists(dir_ab1)) stop("Input ABIF directory not found: ", dir_ab1)
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

cat("\n=== [01] Checking F/R chromatogram pairs in", dir_ab1, "===\n")
files <- sort(list.files(dir_ab1, pattern = "\\.ab1$", full.names = FALSE))
arch_F <- files[endsWith(files, suf_F)]
arch_R <- files[endsWith(files, suf_R)]
other  <- setdiff(files, c(arch_F, arch_R))

samples_F <- substr(arch_F, 1, nchar(arch_F) - nchar(suf_F))
samples_R <- substr(arch_R, 1, nchar(arch_R) - nchar(suf_R))
complete  <- sort(intersect(samples_F, samples_R))
only_F    <- sort(setdiff(samples_F, samples_R))
only_R    <- sort(setdiff(samples_R, samples_F))

cat("Total .ab1 files :", length(files), "\n")
cat("Complete F/R     :", length(complete), "\n")
cat("Forward only     :", length(only_F), "\n")
cat("Reverse only     :", length(only_R), "\n")

incomp_df <- data.frame(
  sample = c(only_F, only_R, other),
  status = c(
    rep("missing_R", length(only_F)),
    rep("missing_F", length(only_R)),
    rep("unrecognized_suffix", length(other))
  ),
  stringsAsFactors = FALSE
)
write.csv(incomp_df, file.path(dir_out, "incomplete_pairs.csv"), row.names = FALSE)
if (length(complete) == 0) stop("No complete F/R pairs found.")

sel <- if (max_samples > 0L) head(complete, max_samples) else complete

dir_tmp <- tempfile("sanger_batch_")
dir.create(dir_tmp, recursive = TRUE)
on.exit(unlink(dir_tmp, recursive = TRUE), add = TRUE)

dir_ab1_abs <- normalizePath(dir_ab1, mustWork = TRUE)
for (m in sel) {
  file.symlink(file.path(dir_ab1_abs, paste0(m, suf_F)), file.path(dir_tmp, paste0(m, suf_F)))
  file.symlink(file.path(dir_ab1_abs, paste0(m, suf_R)), file.path(dir_tmp, paste0(m, suf_R)))
}

escape_regex <- function(x) gsub("([.[\\^$*+?(){}|])", "\\\\\\1", x)
cat("\n=== [01] Running sangeranalyseR (Mott M1, cutoff =", mott_cutoff, ") ===\n")
sa <- SangerAlignment(
  inputSource         = "ABIF",
  processMethod       = "REGEX",
  ABIF_Directory      = dir_tmp,
  REGEX_SuffixForward = paste0(escape_regex(suf_F), "$"),
  REGEX_SuffixReverse = paste0(escape_regex(suf_R), "$"),
  TrimmingMethod      = "M1",
  M1TrimmingCutoff    = mott_cutoff,
  minReadsNum         = 2,
  minReadLength       = min_read_len,
  processorsNum       = 1
)

get_qr_len <- function(rd, field = "trimmedSeqLength") {
  if (is.null(rd)) return(NA_integer_)
  qr <- rd@QualityReport
  if (field %in% slotNames(qr)) as.integer(slot(qr, field)) else NA_integer_
}

inspect_read <- function(path_ab1, feat) {
  tryCatch(
    SangerRead(
      inputSource      = "ABIF",
      readFeature      = feat,
      readFileName     = path_ab1,
      TrimmingMethod   = "M1",
      M1TrimmingCutoff = mott_cutoff
    ),
    error = function(e) NULL
  )
}

contigs_map <- list()
for (cg in sa@contigList) contigs_map[[cg@contigName]] <- cg

n_sel <- length(sel)
tab <- data.frame(
  sample           = character(n_sel),
  len_F_trim       = integer(n_sel),
  len_R_trim       = integer(n_sel),
  consensus_bp     = integer(n_sel),
  n_N              = integer(n_sel),
  n_iupac          = integer(n_sel),
  status           = character(n_sel),
  len_F_raw        = integer(n_sel),
  len_R_raw        = integer(n_sel),
  stringsAsFactors = FALSE
)

fasta_lines <- character(0)
for (i in seq_along(sel)) {
  m <- sel[i]
  cg <- contigs_map[[m]]
  if (!is.null(cg)) {
    seq_clean <- gsub("-", "", toupper(as.character(cg@contigSeq)), fixed = TRUE)
    rd_F <- if (length(cg@forwardReadList) > 0) cg@forwardReadList[[1]] else NULL
    rd_R <- if (length(cg@reverseReadList) > 0) cg@reverseReadList[[1]] else NULL
    chars <- strsplit(seq_clean, "", fixed = TRUE)[[1]]
    tab[i, ] <- list(
      m, get_qr_len(rd_F), get_qr_len(rd_R), nchar(seq_clean),
      sum(chars == "N"), sum(!(chars %in% c("A", "C", "G", "T", "N"))),
      "OK", get_qr_len(rd_F, "rawSeqLength"), get_qr_len(rd_R, "rawSeqLength")
    )
    fasta_lines <- c(fasta_lines, paste0(">", m), seq_clean)
  } else {
    rd_F <- inspect_read(file.path(dir_ab1_abs, paste0(m, suf_F)), "Forward Read")
    rd_R <- inspect_read(file.path(dir_ab1_abs, paste0(m, suf_R)), "Reverse Read")
    lf <- get_qr_len(rd_F); lr <- get_qr_len(rd_R)
    fc <- is.na(lf) || lf < min_read_len
    rc <- is.na(lr) || lr < min_read_len
    reason <- if (fc && rc) paste0("F and R < ", min_read_len, " bp after Mott")
              else if (fc) paste0("F < ", min_read_len, " bp after Mott")
              else if (rc) paste0("R < ", min_read_len, " bp after Mott")
              else "F-R overlap/assembly failure"
    tab[i, ] <- list(
      m, lf, lr, 0L, NA_integer_, NA_integer_, reason,
      get_qr_len(rd_F, "rawSeqLength"), get_qr_len(rd_R, "rawSeqLength")
    )
  }
}

fas_out <- file.path(dir_out, "consensos.fas")
csv_out <- file.path(dir_out, "resumen_consensos.csv")
writeLines(fasta_lines, fas_out)
write.csv(tab, csv_out, row.names = FALSE)

if (make_html == 1L && length(sa@contigList) > 0) {
  html_dir <- file.path(dir_out, "reporte_html")
  dir.create(html_dir, recursive = TRUE, showWarnings = FALSE)
  generateReport(sa, outputDir = normalizePath(html_dir, mustWork = TRUE),
                 includeSangerContig = TRUE, includeSangerRead = TRUE)
}

cat("Assembled:", sum(tab$status == "OK"), "/", nrow(tab), "| Output:", fas_out, "\n")
