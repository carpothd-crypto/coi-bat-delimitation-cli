#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(svglite)
})
dir.create("results/figuras", recursive = TRUE, showWarnings = FALSE)

g_dir <- if (file.exists("work/glossophaga/glossophaga_kendall_colijn.csv")) "work/glossophaga" else
         if (file.exists("datasets_actualizados/glossophaga/glossophaga_kendall_colijn.csv")) "datasets_actualizados/glossophaga" else ""

if (nzchar(g_dir)) {
  kc_sin <- read.csv(file.path(g_dir, "glossophaga_kendall_colijn.csv"), stringsAsFactors = FALSE)
  gm_sin <- read.csv(file.path(g_dir, "glossophaga_resumen_chronos_gmyc.csv"), stringsAsFactors = FALSE)
  kc_str_sin  <- kc_sin$kc_lambda_1[kc_sin$comparacion == "ML_norm vs strict"]
  kc_corr_sin <- kc_sin$kc_lambda_1[kc_sin$comparacion == "ML_norm vs correlated"]
  g_str_sin   <- gm_sin$entidades[gm_sin$modelo == "strict"]
  g_corr_sin  <- gm_sin$entidades[gm_sin$modelo == "correlated"]
  g_rel_sin   <- gm_sin$entidades[gm_sin$modelo == "relaxed"]
  mptp_sin    <- gm_sin$mptp_multi_ent[1]
} else {
  t15 <- read.csv("results/tabla_maestra_15_generos.csv", stringsAsFactors = FALSE)
  gr  <- t15[grepl("^Glossophaga", t15$genero), ][1, ]
  kc_str_sin  <- as.numeric(gr$kc_l1_ml_str_2026)
  kc_corr_sin <- as.numeric(gr$kc_l1_ml_corr_2026)
  g_str_sin   <- as.numeric(sub("^([0-9]+).*$", "\\1", gr$gmyc_strict_2026))
  g_corr_sin  <- as.numeric(sub("^([0-9]+).*$", "\\1", gr$gmyc_corr_2026))
  g_rel_sin   <- as.numeric(sub("^([0-9]+).*$", "\\1", gr$gmyc_relax_2026))
  mptp_sin    <- as.numeric(sub("^([0-9]+).*$", "\\1", gr$mptp_multi_2026))
}

df_kc <- data.frame(
  comparacion = factor(
    c("ML_norm vs.\nchronos (strict)", "ML_norm vs.\nchronos (strict)",
      "ML_norm vs.\nchronos (correlated)", "ML_norm vs.\nchronos (correlated)"),
    levels = c("ML_norm vs.\nchronos (strict)", "ML_norm vs.\nchronos (correlated)")
  ),
  condicion = factor(
    c("With contaminant JF459166 (17.28%)", "Without JF459166 (NN filter >15%)",
      "With contaminant JF459166 (17.28%)", "Without JF459166 (NN filter >15%)"),
    levels = c("With contaminant JF459166 (17.28%)", "Without JF459166 (NN filter >15%)")
  ),
  kc1 = c(60.08, kc_str_sin, 74.25, kc_corr_sin),
  nota = c("60.08\n(GMYC: NA failure)", sprintf("%.2f\n(ultrametric OK)", kc_str_sin),
           "74.25", sprintf("%.2f", kc_corr_sin))
)

pct_str  <- round(100 * (kc_str_sin - 60.08) / 60.08, 1)
pct_corr <- round(100 * (kc_corr_sin - 74.25) / 74.25, 1)

pal <- c(
  "With contaminant JF459166 (17.28%)" = "#C0392B",
  "Without JF459166 (NN filter >15%)"   = "#1F618D"
)

theme_pub <- theme_minimal(base_size = 11, base_family = "sans") +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_line(colour = "#EAEDED", linewidth = 0.45),
    axis.line.x        = element_line(colour = "#2C3E50", linewidth = 0.55),
    axis.line.y        = element_line(colour = "#2C3E50", linewidth = 0.55),
    axis.text          = element_text(colour = "#1C2833", size = 9.5),
    axis.title         = element_text(colour = "#1C2833", face = "bold", size = 10.5),
    plot.title         = element_text(colour = "#17202A", face = "bold", size = 11.5, margin = margin(b = 4)),
    plot.subtitle      = element_text(colour = "#566573", size = 9.2, margin = margin(b = 10)),
    legend.position    = "bottom",
    legend.title       = element_blank(),
    legend.text        = element_text(size = 9.5, face = "bold")
  )

pA <- ggplot(df_kc, aes(x = comparacion, y = kc1, fill = condicion)) +
  geom_col(position = position_dodge(width = 0.68), width = 0.56, colour = "#1C2833", linewidth = 0.35) +
  geom_text(aes(label = nota),
            position = position_dodge(width = 0.68), vjust = -0.35,
            size = 3.1, fontface = "bold", colour = "#1C2833", lineheight = 1.05) +
  annotate("segment", x = 0.83, xend = 1.17, y = 76, yend = 76,
           colour = "#1E8449", linewidth = 0.9,
           arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  annotate("label", x = 1.0, y = 82.5,
           label = sprintf("%+.1f%% (≈ -41%%)", pct_str),
           fill = "#EAFAF1", colour = "#1E8449", fontface = "bold", size = 3.3, label.size = 0.4) +
  annotate("segment", x = 1.83, xend = 2.17, y = 85, yend = 85,
           colour = "#1E8449", linewidth = 0.9,
           arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  annotate("label", x = 2.0, y = 91.5,
           label = sprintf("%+.1f%% (≈ -27%%)", pct_corr),
           fill = "#EAFAF1", colour = "#1E8449", fontface = "bold", size = 3.3, label.size = 0.4) +
  scale_fill_manual(values = pal) +
  scale_y_continuous(limits = c(0, 102), breaks = seq(0, 100, 20), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "A. Branch-length stabilization (Kendall-Colijn λ = 1)",
    subtitle = "Mean ML_ingroup height normalized to 1.0 (KC λ = 0 in all cases)",
    x = NULL,
    y = "Kendall-Colijn distance (λ = 1)"
  ) +
  theme_pub

df_ent <- data.frame(
  metodo = factor(
    rep(c("GMYC\n(strict)", "GMYC\n(correlated)", "GMYC\n(relaxed)", "mPTP\n(--ml --multi)"), each = 2),
    levels = c("GMYC\n(strict)", "GMYC\n(correlated)", "GMYC\n(relaxed)", "mPTP\n(--ml --multi)")
  ),
  condicion = factor(
    rep(c("With contaminant JF459166 (17.28%)", "Without JF459166 (NN filter >15%)"), 4),
    levels = c("With contaminant JF459166 (17.28%)", "Without JF459166 (NN filter >15%)")
  ),
  entidades = c(0, g_str_sin, 162, g_corr_sin, 167, g_rel_sin, 6, mptp_sin),
  etiqueta  = c(
    "", sprintf("%d\n(3 sing.)", g_str_sin),
    "162\n(156 sing.)", sprintf("%d\n(5 sing.)", g_corr_sin),
    "167\n(156 sing.)", sprintf("%d\n(128 sing.)", g_rel_sin),
    "6\n(1 sing.)", sprintf("%d\n(3 sing.)", mptp_sin)
  ),
  es_na = c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE)
)

pB <- ggplot(df_ent, aes(x = metodo, y = entidades, fill = condicion)) +
  geom_hline(yintercept = 10, linetype = "dashed", colour = "#1E8449", linewidth = 0.8) +
  geom_col(position = position_dodge(width = 0.78), width = 0.64, colour = "#1C2833", linewidth = 0.35) +
  annotate("rect", xmin = 0.63, xmax = 0.96, ymin = 0, ymax = 3.2,
           fill = "#FADBD8", colour = "#C0392B", linetype = "dashed", linewidth = 0.65) +
  annotate("text", x = 0.795, y = 7.5, label = "NA\n(failed)",
           colour = "#C0392B", fontface = "bold", size = 2.9, lineheight = 0.95) +
  geom_text(aes(label = etiqueta),
            position = position_dodge(width = 0.78), vjust = -0.25,
            size = 2.85, fontface = "bold", colour = "#1C2833", lineheight = 1.0) +
  annotate("label", x = 0.56, y = 115, hjust = 0,
           label = "Triple consensus (without JF459166):\nGMYC strict = corr = mPTP = 10\n(42co + 61co united in E1 / Sp1)",
           fill = "#EAFAF1", colour = "#1E8449", fontface = "bold", size = 2.65,
           lineheight = 1.15) +
  annotate("segment", x = 1.19, xend = 1.19, y = 84, yend = 20,
           colour = "#1E8449", linewidth = 0.65, linetype = "dotted") +
  annotate("segment", x = 1.52, xend = 2.18, y = 84, yend = 20,
           colour = "#1E8449", linewidth = 0.65, linetype = "dotted") +
  scale_fill_manual(values = pal) +
  scale_y_sqrt(limits = c(0, 220), breaks = c(0, 10, 25, 50, 100, 150, 200),
               expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "B. Impact on species delimitation (GMYC vs. mPTP)",
    subtitle = "Square-root scale · -93.8% drop in GMYC correlated over-splitting",
    x = NULL,
    y = "Delimited species entities (√ scale)"
  ) +
  theme_pub

fig2 <- (pA | pB) +
  plot_layout(widths = c(1.0, 1.35), guides = "collect") +
  plot_annotation(
    title = "Figure 2. Effect of a single GenBank contaminant (JF459166, 17.28%) on Glossophaga (477 seqs · 654 bp)",
    subtitle = "Automated nearest-neighbor filtering (>15%) eliminates ultrametric distortion and restores 10 = 10 = 10 triple consensus",
    theme = theme(
      plot.title    = element_text(size = 13, face = "bold", colour = "#17202A", margin = margin(b = 3)),
      plot.subtitle = element_text(size = 10, colour = "#566573", margin = margin(b = 10)),
      legend.position = "bottom"
    )
  ) &
  theme(legend.position = "bottom")

out_base <- "results/figuras/Fig2_efecto_outlier_glossophaga_EN"
svglite(paste0(out_base, ".svg"), width = 12.2, height = 5.8)
print(fig2)
dev.off()
cairo_pdf(paste0(out_base, ".pdf"), width = 12.2, height = 5.8)
print(fig2)
dev.off()
ggsave(paste0(out_base, ".png"), fig2, width = 12.2, height = 5.8, dpi = 300, bg = "white")
cat("Generated Fig2_efecto_outlier_glossophaga_EN (.svg, .pdf, .png 300 dpi)\n")
