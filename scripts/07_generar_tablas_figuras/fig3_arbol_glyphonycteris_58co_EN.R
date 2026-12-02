#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(patchwork)
  library(svglite)
})
dir.create("results/figuras", recursive = TRUE, showWarnings = FALSE)

g_dir <- if (file.exists("demo_output/glyphonycteris/glyphonycteris_ml.treefile")) "demo_output/glyphonycteris" else
         if (file.exists("work/glyphonycteris/glyphonycteris_ml.treefile")) "work/glyphonycteris" else
         "datasets_actualizados/glyphonycteris"

tr_raw <- read.tree(file.path(g_dir, "glyphonycteris_ml.treefile"))
og_tip <- grep("^OUTGROUP_", tr_raw$tip.label, value = TRUE)
tr <- ladderize(root(tr_raw, outgroup = og_tip, resolve.root = TRUE), right = FALSE)
meta <- read.csv(file.path(g_dir, "glyphonycteris_metadatos.csv"), stringsAsFactors = FALSE)
aln <- read.dna(file.path(g_dir, "glyphonycteris_bloque_coi.fas"), format = "fasta")

dm <- as.matrix(dist.dna(aln, model = "raw", pairwise.deletion = TRUE)) * 100
d58 <- dm["58co_Glyphonycteris", setdiff(rownames(dm), "58co_Glyphonycteris")]

df_dist <- data.frame(
  etiqueta = names(d58),
  pdist = as.numeric(d58),
  stringsAsFactors = FALSE
)
df_dist <- merge(df_dist, meta[, c("etiqueta", "especie", "pais_localidad", "tipo")], by = "etiqueta", all.x = TRUE)
df_dist$grupo <- ifelse(
  grepl("^OUTGROUP_", df_dist$etiqueta), "Outgroup:\nTrinycteris nicefori",
  ifelse(grepl("sylvestris", df_dist$especie), "Glyphonycteris\nsylvestris\n(GenBank + BOLD v5)",
         "Glyphonycteris\ndaviesi\n(GenBank)")
)
df_dist$grupo <- factor(df_dist$grupo, levels = c(
  "Outgroup:\nTrinycteris nicefori",
  "Glyphonycteris\ndaviesi\n(GenBank)",
  "Glyphonycteris\nsylvestris\n(GenBank + BOLD v5)"
))
df_dist$fuente <- ifelse(df_dist$tipo == "ref_ingroup_BOLD", "BOLD v5 (ABGYH020-12)",
                  ifelse(grepl("KX910802", df_dist$etiqueta), "ML sister (KX910802, Ecuador)",
                  ifelse(grepl("^OUTGROUP_", df_dist$etiqueta), "Outgroup (EU097060)", "GenBank")))

ntip <- Ntip(tr)
nnode <- tr$Nnode
x_coords <- node.depth.edgelength(tr)
y_coords <- rep(NA_real_, ntip + nnode)
y_coords[1:ntip] <- seq_len(ntip)

for (iter in 1:nnode) {
  for (nd in (ntip + 1):(ntip + nnode)) {
    ch <- tr$edge[tr$edge[, 1] == nd, 2]
    if (!any(is.na(y_coords[ch]))) {
      y_coords[nd] <- mean(y_coords[ch])
    }
  }
}

edges_h <- data.frame(
  x = x_coords[tr$edge[, 1]],
  xend = x_coords[tr$edge[, 2]],
  y = y_coords[tr$edge[, 2]],
  yend = y_coords[tr$edge[, 2]],
  child = tr$edge[, 2]
)
edges_v <- do.call(rbind, lapply((ntip + 1):(ntip + nnode), function(nd) {
  ch <- tr$edge[tr$edge[, 1] == nd, 2]
  data.frame(x = x_coords[nd], xend = x_coords[nd], y = min(y_coords[ch]), yend = max(y_coords[ch]))
}))

tips_df <- data.frame(
  tip_id = 1:ntip,
  etiqueta = tr$tip.label,
  x = x_coords[1:ntip],
  y = y_coords[1:ntip],
  stringsAsFactors = FALSE
)
tips_df <- merge(tips_df, meta[, c("etiqueta", "pais_localidad", "tipo")], by = "etiqueta", all.x = TRUE, sort = FALSE)
tips_df <- tips_df[order(tips_df$tip_id), ]

translate_country <- function(s) {
  s <- gsub("Brasil", "Brazil", s)
  s <- gsub("Perú", "Peru", s)
  s <- gsub("Guayana Francesa", "French Guiana", s)
  s <- gsub("Panamá", "Panama", s)
  s <- gsub("México", "Mexico", s)
  s <- gsub("Belice", "Belize", s)
  s <- gsub("Trinidad y Tobago", "Trinidad and Tobago", s)
  s <- gsub("Desconocido|Sin localidad", "Unknown", s)
  s
}

tips_df$pais <- translate_country(sub(":.*$", "", tips_df$pais_localidad))
tips_df$reg <- ifelse(grepl("Morona", tips_df$pais_localidad), "Ecuador (Morona Santiago)", tips_df$pais)

format_tip_lbl <- function(et, reg, tipo) {
  if (et == "58co_Glyphonycteris") return("58co · Curated voucher (638 bp · 0 N · 0 *)")
  if (grepl("^OUTGROUP_", et)) return("Trinycteris nicefori EU097060 (Suriname · Outgroup)")
  acc <- sub("^.*_", "", et)
  sp <- gsub("_", " ", sub("_[^_]+$", "", et))
  sp <- sub("^Glyphonycteris ", "G. ", sp)
  if (tipo == "ref_ingroup_BOLD") {
    return(sprintf("%s %s (%s · BOLD v5)", sp, acc, reg))
  }
  sprintf("%s %s (%s)", sp, acc, reg)
}

tips_df$label <- mapply(format_tip_lbl, tips_df$etiqueta, tips_df$reg, tips_df$tipo)
tips_df$clase <- ifelse(tips_df$etiqueta == "58co_Glyphonycteris", "Voucher (58co)",
                 ifelse(tips_df$tipo == "ref_ingroup_BOLD", "BOLD v5",
                 ifelse(grepl("^OUTGROUP_", tips_df$etiqueta), "Outgroup",
                 ifelse(grepl("sylvestris", tips_df$etiqueta), "G. sylvestris", "G. daviesi"))))

nodes_df <- data.frame(
  node_id = (ntip + 1):(ntip + nnode),
  x = x_coords[(ntip + 1):(ntip + nnode)],
  y = y_coords[(ntip + 1):(ntip + nnode)],
  sup = tr$node.label,
  stringsAsFactors = FALSE
)
nodes_df <- subset(nodes_df, !is.na(sup) & sup != "" & sup != "Root")
nodes_df$es_clave <- nodes_df$sup == "97.7/88"
nodes_df$uf <- suppressWarnings(as.numeric(sub("^.*/", "", nodes_df$sup)))
nodes_df <- subset(nodes_df, (!is.na(uf) & uf >= 55) | es_clave)

y_dav <- range(tips_df$y[tips_df$clase == "G. daviesi"])
y_syl <- range(tips_df$y[tips_df$clase %in% c("G. sylvestris", "BOLD v5", "Voucher (58co)")])
xmax_tree <- max(x_coords)

tip_cols <- c(
  "Voucher (58co)" = "#C0392B",
  "BOLD v5"        = "#117864",
  "G. sylvestris"  = "#1F618D",
  "G. daviesi"     = "#5B2C6F",
  "Outgroup"       = "#566573"
)

pA <- ggplot() +
  annotate("rect", xmin = -0.005, xmax = xmax_tree * 1.98, ymin = y_syl[1] - 0.42, ymax = y_syl[2] + 0.42,
           fill = "#EBF5FB", alpha = 0.55) +
  annotate("rect", xmin = -0.005, xmax = xmax_tree * 1.98, ymin = y_dav[1] - 0.42, ymax = y_dav[2] + 0.42,
           fill = "#F4ECF7", alpha = 0.50) +
  annotate("rect", xmin = -0.005, xmax = xmax_tree * 1.98,
           ymin = tips_df$y[tips_df$etiqueta == "58co_Glyphonycteris"] - 0.38,
           ymax = tips_df$y[tips_df$etiqueta == "58co_Glyphonycteris"] + 0.38,
           fill = "#FADBD8", alpha = 0.65) +
  geom_segment(data = edges_h, aes(x = x, xend = xend, y = y, yend = yend),
               colour = "#2C3E50", linewidth = 0.75) +
  geom_segment(data = edges_v, aes(x = x, xend = xend, y = y, yend = yend),
               colour = "#2C3E50", linewidth = 0.75) +
  geom_point(data = subset(tips_df, clase == "Voucher (58co)"),
             aes(x = x, y = y), shape = 18, size = 4.2, colour = "#C0392B") +
  geom_point(data = subset(tips_df, clase == "BOLD v5"),
             aes(x = x, y = y), shape = 16, size = 3.0, colour = "#117864") +
  geom_text(data = tips_df,
            aes(x = x + 0.007, y = y, label = label, colour = clase,
                fontface = ifelse(clase %in% c("Voucher (58co)", "BOLD v5"), "bold", "plain")),
            hjust = 0, vjust = 0.5, size = 3.05) +
  geom_text(data = subset(nodes_df, !es_clave),
            aes(x = x - 0.004, y = y + 0.27, label = sup),
            hjust = 1, vjust = 0, size = 2.6, colour = "#34495E", fontface = "bold") +
  geom_label(data = subset(nodes_df, es_clave),
             aes(x = x - 0.008, y = y, label = sup),
             hjust = 1, vjust = 0.5, size = 2.85, fill = "#FDEDEC", colour = "#C0392B",
             fontface = "bold", label.padding = unit(0.14, "lines")) +
  annotate("segment", x = 0.01, xend = 0.06, y = 0.35, yend = 0.35, colour = "#1C2833", linewidth = 0.9) +
  annotate("text", x = 0.035, y = 0.08, label = "0.05 subst./site", size = 2.85, colour = "#1C2833", fontface = "bold") +
  scale_colour_manual(values = tip_cols, guide = "none") +
  coord_cartesian(xlim = c(-0.01, xmax_tree * 2.02), ylim = c(-0.1, ntip + 0.7), clip = "off") +
  labs(
    title = "A. ML phylogeny of Glyphonycteris (IQ-TREE2 · HKY+F+G4 · 654 bp)",
    subtitle = "Node support: SH-aLRT / UFBoot (1,000 replicates) · 13 ingroup haplotypes + outgroup"
  ) +
  theme_void(base_family = "sans") +
  theme(
    plot.title    = element_text(size = 11.2, face = "bold", colour = "#17202A", margin = margin(b = 3)),
    plot.subtitle = element_text(size = 9.0, colour = "#566573", margin = margin(b = 8)),
    plot.margin   = margin(4, 10, 4, 4)
  )

med_syl <- median(df_dist$pdist[grepl("sylvestris", df_dist$especie)])
rng_syl <- range(df_dist$pdist[grepl("sylvestris", df_dist$especie)])
rng_dav <- range(df_dist$pdist[grepl("daviesi", df_dist$especie)])
d_out   <- df_dist$pdist[grepl("^OUTGROUP_", df_dist$etiqueta)][1]

src_cols <- c(
  "ML sister (KX910802, Ecuador)" = "#C0392B",
  "BOLD v5 (ABGYH020-12)"         = "#117864",
  "GenBank"                       = "#1F618D",
  "Outgroup (EU097060)"           = "#566573"
)

set.seed(42)
pB <- ggplot(df_dist, aes(x = pdist, y = grupo)) +
  geom_blank() +
  annotate("rect", xmin = 0, xmax = 2, ymin = -Inf, ymax = Inf, fill = "#EAFAF1", alpha = 0.7) +
  geom_vline(xintercept = 2, linetype = "dashed", colour = "#1E8449", linewidth = 0.65) +
  geom_vline(xintercept = 5, linetype = "dotted", colour = "#B9770E", linewidth = 0.65) +
  annotate("text", x = 1.0, y = 3.53, label = "<2%\nintra", size = 2.6, colour = "#1E8449", fontface = "bold", lineheight = 0.95) +
  annotate("text", x = 5.2, y = 3.53, label = "5% barcoding\ngap", hjust = 0, size = 2.6, colour = "#B9770E", fontface = "bold", lineheight = 0.95) +
  stat_summary(fun.min = min, fun.max = max, geom = "linerange", linewidth = 2.4, colour = "#D5DBDB") +
  geom_jitter(aes(colour = fuente, shape = fuente), height = 0.14, width = 0, size = 3.3, alpha = 0.92) +
  annotate("text", x = mean(rng_syl), y = 3.34,
           label = sprintf("%.2f%%–%.2f%% (med. %.2f%%)", rng_syl[1], rng_syl[2], med_syl),
           size = 3.0, fontface = "bold", colour = "#1F618D") +
  annotate("text", x = mean(rng_dav), y = 2.34,
           label = sprintf("%.2f%%–%.2f%%", rng_dav[1], rng_dav[2]),
           size = 3.0, fontface = "bold", colour = "#5B2C6F") +
  annotate("text", x = d_out, y = 1.25, hjust = 0.5,
           label = sprintf("%.2f%%", d_out),
           size = 3.0, fontface = "bold", colour = "#566573") +
  annotate("label", x = 10.6, y = 0.85,
           label = "0 public sequences of G. behnii\nin GenBank and BOLD v5 (2026)\n→ 58co: candidate for G. behnii\n   or cryptic sister lineage to G. sylvestris",
           hjust = 0.5, vjust = 0.5, size = 2.8, fill = "#FEF9E7", colour = "#7D6608",
           fontface = "bold", lineheight = 1.15) +
  scale_colour_manual(values = src_cols) +
  scale_shape_manual(values = c(
    "ML sister (KX910802, Ecuador)" = 18,
    "BOLD v5 (ABGYH020-12)"         = 17,
    "GenBank"                       = 16,
    "Outgroup (EU097060)"           = 15
  )) +
  scale_x_continuous(limits = c(0, 21.2), breaks = seq(0, 20, 4), labels = function(x) paste0(x, "%")) +
  labs(
    title = "B. Pairwise p-distances from 58co",
    subtitle = "Across the full aligned COI block (654 bp)",
    x = "Uncorrected p-distance from 58co (%)",
    y = NULL
  ) +
  theme_minimal(base_size = 10.5, base_family = "sans") +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(colour = "#EAEDED", linewidth = 0.45),
    axis.line.x        = element_line(colour = "#2C3E50", linewidth = 0.55),
    axis.text.y        = element_text(colour = "#1C2833", face = "bold", size = 9.0),
    axis.text.x        = element_text(colour = "#1C2833", size = 9.0),
    axis.title.x       = element_text(colour = "#1C2833", face = "bold", size = 10.0, margin = margin(t = 6)),
    plot.title         = element_text(colour = "#17202A", face = "bold", size = 11.2, margin = margin(b = 3)),
    plot.subtitle      = element_text(colour = "#566573", size = 9.0, margin = margin(b = 8)),
    legend.position    = "bottom",
    legend.title       = element_blank(),
    legend.text        = element_text(size = 8.4)
  ) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

fig3 <- (pA | pB) +
  plot_layout(widths = c(1.38, 1.0)) +
  plot_annotation(
    title = "Figure 3. Phylogenetic placement and deep mitochondrial divergence of voucher 58co within Glyphonycteris",
    subtitle = "Integration of GenBank (15 seqs) + BOLD v5 (ABGYH020-12) · >10.9% divergence even from its closest sister (KX910802)",
    theme = theme(
      plot.title    = element_text(size = 13, face = "bold", colour = "#17202A", margin = margin(b = 3)),
      plot.subtitle = element_text(size = 9.8, colour = "#566573", margin = margin(b = 8))
    )
  )

out_base <- "results/figuras/Fig3_arbol_glyphonycteris_58co_EN"
svglite(paste0(out_base, ".svg"), width = 13.6, height = 6.5)
print(fig3)
dev.off()
cairo_pdf(paste0(out_base, ".pdf"), width = 13.6, height = 6.5)
print(fig3)
dev.off()
ggsave(paste0(out_base, ".png"), fig3, width = 13.6, height = 6.5, dpi = 300, bg = "white")
cat("Generated Fig3_arbol_glyphonycteris_58co_EN (.svg, .pdf, .png 300 dpi)\n")
