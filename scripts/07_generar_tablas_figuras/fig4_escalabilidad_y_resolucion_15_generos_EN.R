#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(scales)
  library(svglite)
})
dir.create("results/figuras", recursive = TRUE, showWarnings = FALSE)

tbl_dir <- if (file.exists("results/tabla_maestra_15_generos.csv")) "results" else "resultados_manuscrito"
t15 <- read.csv(file.path(tbl_dir, "tabla_maestra_15_generos.csv"), stringsAsFactors = FALSE)
t29 <- read.csv(file.path(tbl_dir, "tabla_29_muestras_curadas.csv"), stringsAsFactors = FALSE)

theme_pub <- theme_minimal(base_size = 10.5, base_family = "sans") +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major   = element_line(colour = "#EAEDED", linewidth = 0.45),
    axis.line          = element_line(colour = "#2C3E50", linewidth = 0.55),
    axis.text          = element_text(colour = "#1C2833", size = 9.2),
    axis.title         = element_text(colour = "#1C2833", face = "bold", size = 10.2),
    plot.title         = element_text(colour = "#17202A", face = "bold", size = 11.2, margin = margin(b = 3)),
    plot.subtitle      = element_text(colour = "#566573", size = 9.0, margin = margin(b = 9)),
    legend.position    = "bottom",
    legend.title       = element_blank(),
    legend.text        = element_text(size = 9.2, face = "bold")
  )

clave_ids <- c("50RM", "26RM", "36co", "41RM", "35co", "38RM")
dfA <- subset(t29, muestra %in% clave_ids)
dfA$p2015 <- as.numeric(dfA$pdist_previa_307pb_pct)
dfA$p2026 <- as.numeric(dfA$pdist_2026_pct)
dfA$delta <- dfA$p2026 - dfA$p2015
dfA <- dfA[order(dfA$delta), ]
dfA$etiqueta_y <- sprintf("%s (%s)", dfA$muestra, dfA$genero)
dfA$etiqueta_y <- factor(dfA$etiqueta_y, levels = rev(dfA$etiqueta_y))

dfA_pts <- rbind(
  data.frame(etiqueta_y = dfA$etiqueta_y, pdist = dfA$p2015, era = "2015 · 307 bp (Legacy dataset)"),
  data.frame(etiqueta_y = dfA$etiqueta_y, pdist = dfA$p2026, era = "2026 · ~650 bp (Curated GenBank)")
)
dfA_pts$era <- factor(dfA_pts$era, levels = c("2015 · 307 bp (Legacy dataset)", "2026 · ~650 bp (Curated GenBank)"))

pA <- ggplot() +
  geom_blank(data = dfA, aes(x = p2015, y = etiqueta_y)) +
  geom_vline(xintercept = 2.5, linetype = "dashed", colour = "#1E8449", linewidth = 0.65) +
  annotate("text", x = 2.65, y = 6.52, label = "2.5% intraspecific threshold",
           hjust = 0, vjust = 0.5, size = 2.8, colour = "#1E8449", fontface = "bold") +
  geom_segment(data = dfA,
               aes(x = p2015 - 0.14, xend = p2026 + 0.16, y = etiqueta_y, yend = etiqueta_y),
               colour = "#566573", linewidth = 1.0,
               arrow = arrow(length = unit(0.20, "cm"), type = "closed")) +
  geom_point(data = dfA_pts, aes(x = pdist, y = etiqueta_y, colour = era, shape = era), size = 4.0) +
  geom_text(data = dfA, aes(x = p2015 + 0.22, y = etiqueta_y, label = sprintf("%.2f%%", p2015)),
            hjust = 0, vjust = 0.5, size = 2.95, colour = "#C0392B", fontface = "bold") +
  geom_text(data = dfA, aes(x = p2026 - 0.22, y = etiqueta_y, label = sprintf("%.2f%%", p2026)),
            hjust = 1, vjust = 0.5, size = 2.95, colour = "#1F618D", fontface = "bold") +
  geom_label(data = dfA,
             aes(x = (p2015 + p2026) / 2, y = as.numeric(etiqueta_y) + 0.30,
                 label = sprintf("%+.2f%%", delta)),
             size = 2.65, fill = "#EAFAF1", colour = "#1E8449", fontface = "bold",
             label.padding = unit(0.12, "lines")) +
  scale_colour_manual(values = c(
    "2015 · 307 bp (Legacy dataset)"  = "#C0392B",
    "2026 · ~650 bp (Curated GenBank)" = "#1F618D"
  )) +
  scale_shape_manual(values = c(
    "2015 · 307 bp (Legacy dataset)"  = 16,
    "2026 · ~650 bp (Curated GenBank)" = 17
  )) +
  scale_x_continuous(limits = c(-0.7, 9.5), breaks = seq(0, 9, 1.5),
                     labels = function(x) paste0(x, "%")) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.85))) +
  labs(
    title = "A. Artificial divergence reduction (307 bp → ~650 bp)",
    subtitle = "All key vouchers drop below 2.5% after expanding COI and references",
    x = "Nearest-neighbor uncorrected p-distance (%)",
    y = NULL
  ) +
  theme_pub +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_text(face = "bold", size = 9.3))

parse_first_int <- function(x) {
  suppressWarnings(as.numeric(sub("^([0-9]+).*$", "\\1", x)))
}

dfB <- data.frame(
  genero    = gsub(" \\(nuevo\\)", "*", t15$genero),
  hap_gmyc  = as.numeric(t15$hap_gmyc_2026),
  gmyc_corr = parse_first_int(t15$gmyc_corr_2026),
  mptp_ent  = parse_first_int(t15$mptp_multi_2026),
  stringsAsFactors = FALSE
)

dfB_long <- rbind(
  data.frame(genero = dfB$genero, hap = dfB$hap_gmyc, ent = dfB$mptp_ent, metodo = "mPTP (--ml --multi, clock-free)"),
  data.frame(genero = dfB$genero[!is.na(dfB$gmyc_corr)],
             hap = dfB$hap_gmyc[!is.na(dfB$gmyc_corr)],
             ent = dfB$gmyc_corr[!is.na(dfB$gmyc_corr)],
             metodo = "GMYC (chronos correlated)")
)
dfB_long$metodo <- factor(dfB_long$metodo, levels = c("mPTP (--ml --multi, clock-free)", "GMYC (chronos correlated)"))

dfB_conn <- subset(dfB, !is.na(gmyc_corr))
lbl_mptp <- dfB
lbl_gmyc_hi <- subset(dfB, genero %in% c("Carollia", "Micronycteris", "Desmodus"))

pB <- ggplot() +
  annotate("rect", xmin = 9, xmax = 950, ymin = 0.85, ymax = 25,
           fill = "#E8F8F5", alpha = 0.65) +
  annotate("text", x = 10.5, y = 29, label = "Stable mPTP band (1–21 entities across 15 genera)",
           hjust = 0, vjust = 0, size = 2.85, colour = "#117864", fontface = "bold") +
  geom_vline(xintercept = 300, linetype = "dotted", colour = "#7F8C8D", linewidth = 0.65) +
  annotate("text", x = 315, y = 1.15, label = ">300 tips:\nchronos fails to converge",
           hjust = 0, vjust = 0, size = 2.65, colour = "#566573", fontface = "italic", lineheight = 1.0) +
  geom_segment(data = dfB_conn,
               aes(x = hap_gmyc, xend = hap_gmyc, y = mptp_ent, yend = gmyc_corr),
               colour = "#95A5A6", linewidth = 0.6, linetype = "dashed") +
  geom_point(data = dfB_long, aes(x = hap, y = ent, colour = metodo, shape = metodo), size = 3.5, alpha = 0.92) +
  geom_text_repel(
    data = lbl_mptp,
    aes(x = hap_gmyc, y = mptp_ent, label = genero),
    size = 2.75, fontface = "italic", colour = "#1C2833",
    box.padding = 0.28, point.padding = 0.25, segment.colour = "#BDC3C7",
    segment.size = 0.35, max.overlaps = 20, seed = 123
  ) +
  annotate("label", x = 115, y = 470,
           label = "Carollia (645 tips)\nGMYC corr = 560 (553 sing.)\nvs. mPTP = 9 (1 sing.)",
           size = 2.8, fill = "#FDEDEC", colour = "#C0392B", fontface = "bold", lineheight = 1.12) +
  annotate("segment", x = 275, xend = 605, y = 515, yend = 556,
           colour = "#C0392B", linewidth = 0.75,
           arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_text(
    data = subset(lbl_gmyc_hi, genero == "Micronycteris"),
    aes(x = hap_gmyc * 1.12, y = gmyc_corr * 1.05, label = "Micronycteris\nGMYC = 44"),
    hjust = 0, size = 2.65, colour = "#C0392B", fontface = "bold", lineheight = 0.95
  ) +
  annotate("text", x = 159, y = 1.0, label = "Phyllostomus:\nGMYC corr = NA",
           hjust = 0.5, vjust = 0, size = 2.5, colour = "#7F8C8D", fontface = "italic", lineheight = 0.95) +
  scale_colour_manual(values = c(
    "mPTP (--ml --multi, clock-free)" = "#117864",
    "GMYC (chronos correlated)"       = "#C0392B"
  )) +
  scale_shape_manual(values = c(
    "mPTP (--ml --multi, clock-free)" = 16,
    "GMYC (chronos correlated)"       = 17
  )) +
  scale_x_log10(limits = c(9, 950), breaks = c(10, 25, 50, 100, 250, 500, 800)) +
  scale_y_log10(limits = c(0.8, 850), breaks = c(1, 3, 5, 10, 25, 50, 100, 250, 560)) +
  labs(
    title = "B. Scalability across 15 genera: haplotypes vs. entities",
    subtitle = "Log-log scale (* newly added genera) · mPTP remains stable while GMYC collapses in Carollia",
    x = "Number of unique haplotypes (GMYC tree, log₁₀ scale)",
    y = "Delimited species entities (log₁₀ scale)"
  ) +
  theme_pub

fig4 <- (pA | pB) +
  plot_layout(widths = c(1.0, 1.28)) +
  plot_annotation(
    title = "Figure 4. Taxonomic resolution gain (~650 bp) and delimitation scalability across 15 genera",
    subtitle = "Global benchmark of 29 curated vouchers and 9,011 COI sequences (12 to 777 haplotypes per genus)",
    theme = theme(
      plot.title    = element_text(size = 13, face = "bold", colour = "#17202A", margin = margin(b = 3)),
      plot.subtitle = element_text(size = 9.8, colour = "#566573", margin = margin(b = 8))
    )
  )

out_base <- "results/figuras/Fig4_escalabilidad_y_resolucion_15_generos_EN"
svglite(paste0(out_base, ".svg"), width = 13.8, height = 6.2)
print(fig4)
dev.off()
cairo_pdf(paste0(out_base, ".pdf"), width = 13.8, height = 6.2)
print(fig4)
dev.off()
ggsave(paste0(out_base, ".png"), fig4, width = 13.8, height = 6.2, dpi = 300, bg = "white")
cat("Generated Fig4_escalabilidad_y_resolucion_15_generos_EN (.svg, .pdf, .png 300 dpi)\n")
