#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(svglite)
})
dir.create("results/figuras", recursive = TRUE, showWarnings = FALSE)

make_round_box <- function(xmin, xmax, ymin, ymax, r = 0.18, n = 16) {
  rx <- min(r, (xmax - xmin) / 4)
  ry <- min(r, (ymax - ymin) / 4)
  ang <- seq(0, pi / 2, length.out = n)
  x <- c(
    xmax - rx + rx * cos(ang),
    xmin + rx - rx * sin(ang),
    xmin + rx - rx * cos(ang),
    xmax - rx + rx * sin(ang)
  )
  y <- c(
    ymax - ry + ry * sin(ang),
    ymax - ry + ry * cos(ang),
    ymin + ry - ry * sin(ang),
    ymin + ry - ry * cos(ang)
  )
  data.frame(x = x, y = y)
}

boxes <- data.frame(
  id = c("B1", "B2", "B3", "B4", "B5A", "B5B", "B6"),
  xmin = c(0.3,  4.3,  8.3, 12.1,  6.1, 10.6,  0.3),
  xmax = c(3.7,  7.7, 11.5, 15.7, 10.0, 15.7,  5.4),
  ymin = c(5.3,  5.3,  5.3,  5.3,  2.1,  2.1,  2.1),
  ymax = c(8.3,  8.3,  8.3,  8.3,  4.4,  4.4,  4.4),
  fill = c("#EBF5FB", "#E8F8F5", "#F4ECF7", "#FEF9E7", "#EAFAF1", "#FDEDEC", "#F2F4F4"),
  col  = c("#1B4F72", "#117864", "#5B2C6F", "#B9770E", "#1E8449", "#A93226", "#2C3E50"),
  step = c(
    "1. Sanger Curation (.ab1)",
    "2. GenBank + BOLD References",
    "3. MAFFT + COI Block + NN Filter",
    "4. ML Phylogeny (IQ-TREE2)",
    "5A. Clock-Free Delimitation (mPTP)",
    "5B. Ultrametric + KC + GMYC",
    "6. Synthesis & Master Tables"
  ),
  body = c(
    "sangeranalyseR (Mott 0.001 ≈ Q30)\n70 .ab1 → 35 F/R pairs\nMitochondrial Table 2 translation\n→ 29 curated consensuses (0 N, 0 *)\n6 excluded · +2 new genera (BLAST)",
    "descargar_coi_genbank.py (550–750 bp)\nNo UNVERIFIED or mitogenomes\n≤5 IUPAC · 0 stops · auto-strand\nSynonym filter (405 excl., Dermanura)\n+ 1 clean outgroup · +1 BOLD v5",
    "mafft --auto + recortar_bloque_coi.py\nFrame +1 coding block (606–657 bp)\n0 internal indels · 0 stop codons\nNN filter >15% (6 outliers excl.)\n9,011 seqs → 3,887 ML haplotypes",
    "iqtree2 -m MFP -B 1000 --alrt 1000\nRun on unique haplotypes + outgroup\nModelFinder (BIC) per genus\nOutgroup-rooted ML trees\n15/15 high-resolution ML trees",
    "mptp --minbr_auto --ml --multi\n--outgroup_crop (outgroup removed)\nClock-independent validator\nRobust on massive trees (>500 tips)\n15/15 genera (LRT verified)",
    "Outgroup pruning + d < 1e-5 collapse (3,167 hap.)\nchronos: strict, correlated, relaxed\nKendall-Colijn (ML_norm = 1.0; λ=0, λ=1)\nSingle-threshold GMYC (splits)\nNon-convergence flags at >350 tips",
    "2015 (307 bp) vs. 2026 (~650 bp) audit\n15 genera · 29 curated vouchers\nmPTP vs. GMYC consensus + ML support\nMaster tables (.csv/.md)\nReproducible vector figures"
  ),
  stringsAsFactors = FALSE
)

qc <- data.frame(
  id   = c("QC1", "QC2", "QC3", "QC4"),
  xmin = c(0.3,  4.25,  8.2, 12.15),
  xmax = c(3.85, 7.80, 11.75, 15.7),
  ymin = c(0.24, 0.24, 0.24, 0.24),
  ymax = c(1.48, 1.48, 1.48, 1.48),
  col  = c("#1B4F72", "#117864", "#5B2C6F", "#1E8449"),
  lbl  = c(
    "QC 1 · Sanger Integrity\nTable 2 · 0 NUMTs · 0 stop codons\nRescued: 6TI, 26RM, 14pa, 01co",
    "QC 2 · Clean Taxonomy\n-405 junior synonyms excluded\n(Vampyriscus, Dermanura, Artibeus sp.)",
    "QC 3 · NN Outlier Filter >15%\n-6 GenBank contaminants excluded\n(own vouchers always protected)",
    "QC 4 · Cross-Validation\nKC λ=0 (topology) · KC λ=1 (branches)\nClock-free mPTP as validator"
  ),
  stringsAsFactors = FALSE
)

poly_boxes <- do.call(rbind, lapply(seq_len(nrow(boxes)), function(i) {
  df <- make_round_box(boxes$xmin[i], boxes$xmax[i], boxes$ymin[i], boxes$ymax[i], r = 0.22)
  df$id <- boxes$id[i]; df$fill <- boxes$fill[i]; df$col <- boxes$col[i]
  df
}))
poly_hdr <- do.call(rbind, lapply(seq_len(nrow(boxes)), function(i) {
  df <- make_round_box(boxes$xmin[i], boxes$xmax[i], boxes$ymax[i] - 0.62, boxes$ymax[i], r = 0.18)
  df$id <- paste0(boxes$id[i], "_h"); df$fill <- boxes$col[i]; df$col <- boxes$col[i]
  df
}))
poly_qc <- do.call(rbind, lapply(seq_len(nrow(qc)), function(i) {
  df <- make_round_box(qc$xmin[i], qc$xmax[i], qc$ymin[i], qc$ymax[i], r = 0.16)
  df$id <- qc$id[i]; df$col <- qc$col[i]
  df
}))

arr_style <- arrow(length = unit(0.22, "cm"), type = "closed")

p <- ggplot() +
  annotate("rect", xmin = 0.15, xmax = 15.85, ymin = 0.18, ymax = 1.82,
           fill = "#F8F9F9", colour = "#D5DBDB", linewidth = 0.5, linetype = "dashed") +
  annotate("text", x = 0.35, y = 1.66, label = "INTEGRATED QUALITY CONTROL CHECKPOINTS (QC GATES)",
           hjust = 0, vjust = 0.5, size = 3.1, fontface = "bold", colour = "#566573") +
  geom_polygon(data = poly_boxes, aes(x = x, y = y, group = id, fill = fill, colour = col),
               linewidth = 0.85) +
  geom_polygon(data = poly_hdr, aes(x = x, y = y, group = id, fill = fill, colour = col),
               linewidth = 0.6) +
  scale_fill_identity() +
  scale_colour_identity() +
  geom_text(data = boxes, aes(x = (xmin + xmax) / 2, y = ymax - 0.31, label = step),
            colour = "white", fontface = "bold", size = 3.15, hjust = 0.5, vjust = 0.5) +
  geom_text(data = boxes, aes(x = (xmin + xmax) / 2, y = (ymin + ymax - 0.62) / 2, label = body),
            colour = "#1C2833", size = 2.75, lineheight = 1.24, hjust = 0.5, vjust = 0.5) +
  geom_segment(aes(x = 3.74, y = 6.8, xend = 4.24, yend = 6.8),
               colour = "#2C3E50", linewidth = 0.9, arrow = arr_style) +
  geom_segment(aes(x = 7.74, y = 6.8, xend = 8.24, yend = 6.8),
               colour = "#2C3E50", linewidth = 0.9, arrow = arr_style) +
  geom_segment(aes(x = 11.54, y = 6.8, xend = 12.04, yend = 6.8),
               colour = "#2C3E50", linewidth = 0.9, arrow = arr_style) +
  geom_segment(aes(x = 13.9, y = 5.28, xend = 13.9, yend = 4.86), colour = "#2C3E50", linewidth = 0.9) +
  geom_segment(aes(x = 8.05, y = 4.86, xend = 13.9, yend = 4.86), colour = "#2C3E50", linewidth = 0.9) +
  geom_segment(aes(x = 13.9, y = 4.86, xend = 13.9, yend = 4.46),
               colour = "#A93226", linewidth = 0.9, arrow = arr_style) +
  geom_segment(aes(x = 8.05, y = 4.86, xend = 8.05, yend = 4.46),
               colour = "#1E8449", linewidth = 0.9, arrow = arr_style) +
  annotate("label", x = 10.95, y = 4.86, label = "Independent dual validation",
           size = 2.65, fontface = "bold", fill = "white", colour = "#2C3E50",
           label.size = 0.3, label.padding = unit(0.15, "lines")) +
  geom_segment(aes(x = 10.58, y = 3.25, xend = 10.04, yend = 3.25),
               colour = "#566573", linewidth = 0.8, linetype = "dotted", arrow = arr_style) +
  geom_segment(aes(x = 6.08, y = 3.25, xend = 5.45, yend = 3.25),
               colour = "#2C3E50", linewidth = 0.9, arrow = arr_style) +
  geom_polygon(data = poly_qc, aes(x = x, y = y, group = id, colour = col),
               fill = "white", linewidth = 0.8) +
  geom_text(data = qc, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = lbl, colour = col),
            size = 2.45, fontface = "bold", lineheight = 1.15, hjust = 0.5, vjust = 0.5) +
  annotate("text", x = 0.3, y = 9.0,
           label = "Figure 1. Reproducible CLI pipeline for COI barcode curation, ML phylogeny, and dual delimitation (GMYC + mPTP)",
           hjust = 0, vjust = 0.5, size = 4.35, fontface = "bold", colour = "#17202A") +
  annotate("text", x = 0.3, y = 8.62,
           label = "Bash / Python / R orchestration across 15 Neotropical bat genera (9,011 COI sequences · 606–657 bp · 29 curated vouchers)",
           hjust = 0, vjust = 0.5, size = 3.15, colour = "#566573") +
  coord_fixed(ratio = 0.88, xlim = c(0, 16), ylim = c(0.05, 9.25), expand = FALSE) +
  theme_void(base_family = "sans") +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(8, 8, 8, 8)
  )

out_base <- "results/figuras/Fig1_pipeline_flujo_EN"
svglite(paste0(out_base, ".svg"), width = 13.5, height = 7.4)
print(p)
dev.off()
cairo_pdf(paste0(out_base, ".pdf"), width = 13.5, height = 7.4)
print(p)
dev.off()
ggsave(paste0(out_base, ".png"), p, width = 13.5, height = 7.4, dpi = 300, bg = "white")
cat("Generated Fig1_pipeline_flujo_EN (.svg, .pdf, .png 300 dpi)\n")
