#!/usr/bin/env Rscript
# Installs R dependencies required by coi-bat-delimitation-cli that are either
# on Bioconductor or archived/hosted outside standard conda-forge channels.
#
# Validated environment (Ubuntu WSL, R 4.5.2):
#   CRAN:         ape 5.8.1, phangorn 2.12.1, ggplot2 4.0.2, svglite 2.2.2,
#                 patchwork 1.3.2, ggrepel 0.9.7, scales 1.4.0, cowplot 1.2.0,
#                 ragg 1.5.2, Cairo 1.7.0
#   Bioconductor: sangeranalyseR 1.20.0, Biostrings 2.78.0
#   R-Forge/GH:   splits 1.0.20, treescape 1.10.19 (or treespace fallback)

options(repos = c(CRAN = "https://cloud.r-project.org"))

install_if_missing <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    message("Installing CRAN packages: ", paste(missing, collapse = ", "))
    install.packages(missing)
  }
}

cran_pkgs <- c(
  "ape", "phangorn", "ggplot2", "svglite", "patchwork",
  "ggrepel", "scales", "cowplot", "ragg", "Cairo",
  "remotes", "BiocManager"
)
install_if_missing(cran_pkgs)

# Bioconductor packages (for step 01_ensamblaje_sanger.R)
bioc_pkgs <- c("Biostrings", "sangeranalyseR")
missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc) > 0) {
  message("Installing Bioconductor packages: ", paste(missing_bioc, collapse = ", "))
  BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)
}

# splits (GMYC) from R-Forge / GitHub mirror
if (!requireNamespace("splits", quietly = TRUE)) {
  message("Installing splits (GMYC)...")
  tryCatch(
    install.packages("splits", repos = "http://R-Forge.R-project.org"),
    error = function(e) remotes::install_github("cran/splits")
  )
}

# treescape (Kendall-Colijn metric) or modern CRAN successor treespace
if (!requireNamespace("treescape", quietly = TRUE) && !requireNamespace("treespace", quietly = TRUE)) {
  message("Installing treespace (CRAN successor of treescape)...")
  install.packages("treespace")
}

cat("\n=== Installed R Package Versions ===\n")
all_pkgs <- c(cran_pkgs, bioc_pkgs, "splits", "treescape", "treespace")
for (p in all_pkgs) {
  v <- tryCatch(as.character(packageVersion(p)), error = function(e) "not installed")
  cat(sprintf("  %-18s : %s\n", p, v))
}
