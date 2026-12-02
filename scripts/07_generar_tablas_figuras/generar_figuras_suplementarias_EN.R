#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(svglite)
})

base_data <- path.expand("~/bioinformatica/analisis_quiropteros")
out_repo  <- "results/figuras/suplementarias"
out_ms    <- file.path(base_data, "resultados_manuscrito/figuras/suplementarias")
dir.create(out_repo, recursive = TRUE, showWarnings = FALSE)
dir.create(out_ms, recursive = TRUE, showWarnings = FALSE)

all_15 <- c(
  "saccopteryx", "glyphonycteris", "peropteryx", "vampyressa", "micronycteris",
  "desmodus", "noctilio", "lophostoma", "phyllostomus", "glossophaga",
  "molossus", "sturnira", "pteronotus", "carollia", "artibeus"
)
genera_supp <- setdiff(all_15, "glyphonycteris")

translate_country <- function(s) {
  s <- ifelse(is.na(s) | s == "" | s == "Muestra propia", "Colombia (Sucre)", s)
  s <- gsub("Brasil", "Brazil", s)
  s <- gsub("Perú", "Peru", s)
  s <- gsub("Guayana Francesa", "French Guiana", s)
  s <- gsub("Panamá", "Panama", s)
  s <- gsub("México", "Mexico", s)
  s <- gsub("Belice", "Belize", s)
  s <- gsub("Trinidad y Tobago", "Trinidad and Tobago", s)
  gsub("Desconocido|Sin localidad", "Unknown", s)
}

build_genus_figure <- function(g, fig_idx) {
  g_cap <- paste0(toupper(substr(g, 1, 1)), substr(g, 2, nchar(g)))
  g_dir <- file.path(base_data, "datasets_actualizados", g)
  if (!dir.exists(g_dir)) g_dir <- file.path(base_data, "work", g)

  tr_raw <- read.tree(file.path(g_dir, paste0(g, "_ml.treefile")))
  og_tip <- grep("^OUTGROUP_", tr_raw$tip.label, value = TRUE)
  tr <- if (length(og_tip) > 0) ladderize(root(tr_raw, outgroup = og_tip, resolve.root = TRUE), right = FALSE) else ladderize(tr_raw, right = FALSE)

  meta <- read.csv(file.path(g_dir, paste0(g, "_metadatos.csv")), stringsAsFactors = FALSE)
  aln  <- read.dna(file.path(g_dir, paste0(g, "_bloque_coi.fas")), format = "fasta")
  bp_len <- ncol(aln)

  own_meta <- meta$etiqueta[meta$tipo == "muestra_propia"]
  if (length(own_meta) == 0) own_meta <- grep("^[0-9]", tr$tip.label, value = TRUE)

  dm <- as.matrix(dist.dna(aln, model = "raw", pairwise.deletion = TRUE)) * 100
  dm[is.nan(dm)] <- NA_real_

  own_aln <- intersect(own_meta, rownames(dm))
  ref_aln <- setdiff(rownames(dm), own_aln)
  own_codes <- paste(sub("_.*$", "", own_aln), collapse = ", ")

  # Identificar el vecino más cercano en GenBank/BOLD para cada muestra propia
  ing_ref <- ref_aln[!grepl("^OUTGROUP_", ref_aln)]
  nearest_refs <- unique(unlist(lapply(own_aln, function(v) {
    d_vec <- dm[v, ing_ref]
    if (all(is.na(d_vec))) return(NULL)
    ing_ref[which.min(d_vec)]
  })))

  min_d <- if (length(own_aln) == 1) dm[own_aln, ref_aln] else apply(dm[own_aln, ref_aln, drop = FALSE], 2, function(col) if (all(is.na(col))) NA_real_ else min(col, na.rm = TRUE))

  df_ref <- subset(data.frame(etiqueta = ref_aln, pdist = as.numeric(min_d), stringsAsFactors = FALSE), !is.na(pdist))
  df_ref <- merge(df_ref, meta[, c("etiqueta", "especie", "pais_localidad", "tipo")], by = "etiqueta", all.x = TRUE)

  df_ref$sp_clean <- ifelse(
    grepl("^OUTGROUP_", df_ref$etiqueta),
    paste0("Outgroup:\n", gsub("_", " ", sub("^OUTGROUP_([^_]+_[^_]+)_.*$", "\\1", df_ref$etiqueta))),
    gsub("_", " ", df_ref$especie)
  )

  sp_counts <- table(df_ref$sp_clean)
  if (length(sp_counts) > 12) {
    rare_sp <- names(sp_counts)[sp_counts < 2 & !grepl("^Outgroup:", names(sp_counts))]
    df_ref$sp_clean[is.element(df_ref$sp_clean, rare_sp)] <- paste0("Other ", g_cap, " spp.")
  }

  df_ref$fuente <- ifelse(grepl("^OUTGROUP_", df_ref$etiqueta), "Outgroup",
                   ifelse(is.element(df_ref$etiqueta, nearest_refs), "Closest GenBank/BOLD match",
                   ifelse(!is.na(df_ref$tipo) & df_ref$tipo == "ref_ingroup_BOLD", "BOLD v5", "GenBank")))

  # Construir puntos de las muestras propias del trabajo para mostrarlas en Panel B
  own_row_lbl <- paste0("Curated vouchers (Sucre)\n[", own_codes, "]")
  if (length(own_aln) == 1) {
    own_pvals <- 0
    own_lbl_txt <- sprintf("%s (0.00%%)", own_codes)
  } else {
    sub_dm <- dm[own_aln, own_aln, drop = FALSE]
    own_pvals <- as.numeric(sub_dm[upper.tri(sub_dm)])
    own_pvals <- own_pvals[!is.na(own_pvals)]
    if (length(own_pvals) == 0) own_pvals <- 0
    if (min(own_pvals) == max(own_pvals)) {
      own_lbl_txt <- sprintf("%.2f%% (within-voucher)", min(own_pvals))
    } else {
      own_lbl_txt <- sprintf("%.2f%%–%.2f%% (within-voucher)", min(own_pvals), max(own_pvals))
    }
  }

  df_own_pts <- data.frame(
    etiqueta       = paste0("OWN_", seq_along(own_pvals)),
    pdist          = own_pvals,
    especie        = own_row_lbl,
    pais_localidad = "Colombia: Sucre",
    tipo           = "muestra_propia",
    sp_clean       = own_row_lbl,
    fuente         = "Curated voucher (Sucre)",
    stringsAsFactors = FALSE
  )

  df_dist <- rbind(df_own_pts, df_ref[, names(df_own_pts)])

  med_by_sp <- tapply(df_ref$pdist, df_ref$sp_clean, median, na.rm = TRUE)
  og_names  <- grep("^Outgroup:", names(med_by_sp), value = TRUE)
  ing_names <- setdiff(names(med_by_sp), og_names)
  sp_levels <- c(og_names, ing_names[order(med_by_sp[ing_names], decreasing = TRUE)], own_row_lbl)
  df_dist$grupo <- factor(df_dist$sp_clean, levels = sp_levels)
  ntip  <- Ntip(tr)
  nnode <- tr$Nnode
  x_coords <- node.depth.edgelength(tr)
  y_coords <- rep(NA_real_, ntip + nnode)
  y_coords[1:ntip] <- seq_len(ntip)

  for (iter in seq_len(nnode)) {
    for (nd in (ntip + 1):(ntip + nnode)) {
      ch <- tr$edge[tr$edge[, 1] == nd, 2]
      if (!any(is.na(y_coords[ch]))) y_coords[nd] <- mean(y_coords[ch])
    }
  }

  edges_h <- data.frame(x = x_coords[tr$edge[, 1]], xend = x_coords[tr$edge[, 2]], y = y_coords[tr$edge[, 2]], yend = y_coords[tr$edge[, 2]])
  edges_v <- do.call(rbind, lapply((ntip + 1):(ntip + nnode), function(nd) {
    ch <- tr$edge[tr$edge[, 1] == nd, 2]
    data.frame(x = x_coords[nd], xend = x_coords[nd], y = min(y_coords[ch]), yend = max(y_coords[ch]))
  }))

  tips_df <- data.frame(tip_id = 1:ntip, etiqueta = tr$tip.label, x = x_coords[1:ntip], y = y_coords[1:ntip], stringsAsFactors = FALSE)
  tips_df <- merge(tips_df, meta[, c("etiqueta", "especie", "pais_localidad", "tipo")], by = "etiqueta", all.x = TRUE, sort = FALSE)
  tips_df <- tips_df[order(tips_df$tip_id), ]

  tips_df$clase <- ifelse(is.element(tips_df$etiqueta, own_meta) | grepl("^[0-9]", tips_df$etiqueta), "Curated voucher",
                   ifelse(!is.na(tips_df$tipo) & tips_df$tipo == "ref_ingroup_BOLD", "BOLD v5",
                   ifelse(grepl("^OUTGROUP_", tips_df$etiqueta), "Outgroup", "GenBank")))

  raw_sp <- gsub("_", " ", ifelse(is.na(tips_df$especie) | tips_df$especie == "", paste0(g_cap, " sp."), tips_df$especie))
  raw_sp <- sub("\\s*\\([^)]+\\)$", "", raw_sp)
  tips_df$band_sp <- ifelse(tips_df$clase == "Curated voucher", "Curated voucher (Sucre)",
                     ifelse(tips_df$clase == "Outgroup", "Outgroup", raw_sp))

  ing_tab <- sort(table(tips_df$band_sp[!is.element(tips_df$band_sp, c("Curated voucher (Sucre)", "Outgroup"))]), decreasing = TRUE)
  if (length(ing_tab) > 6) {
    keep_sp <- names(ing_tab)[1:6]
    is_other <- !is.element(tips_df$band_sp, c("Curated voucher (Sucre)", "Outgroup", keep_sp))
    tips_df$band_sp[is_other] <- paste0("Other ", g_cap, " spp.")
  }

  runs <- rle(tips_df$band_sp)
  r_ends <- cumsum(runs$lengths)
  r_starts <- r_ends - runs$lengths + 1
  xmax_tree <- max(x_coords, na.rm = TRUE)
  band_xmax <- ifelse(ntip <= 55, xmax_tree * 1.98, xmax_tree * 1.04)

  bands_df <- data.frame(
    xmin = -xmax_tree * 0.02, xmax = band_xmax,
    ymin = r_starts - 0.48, ymax = r_ends + 0.48,
    band_sp = runs$values, stringsAsFactors = FALSE
  )

  ing_ordered <- names(sort(table(tips_df$band_sp[!is.element(tips_df$band_sp, c("Curated voucher (Sucre)", "Outgroup", paste0("Other ", g_cap, " spp.")))]), decreasing = TRUE))
  other_lbl   <- intersect(paste0("Other ", g_cap, " spp."), unique(tips_df$band_sp))
  band_levels <- intersect(c("Curated voucher (Sucre)", ing_ordered, other_lbl, "Outgroup"), unique(tips_df$band_sp))
  bands_df$band_sp <- factor(bands_df$band_sp, levels = band_levels)

  pastel_pool <- c("#AED6F1", "#A3E4D7", "#D7BDE2", "#F9E79F", "#F5CBA7", "#A9DFBF", "#BFC9CA")
  band_cols <- c("Curated voucher (Sucre)" = "#F1948A", "Outgroup" = "#D5DBDB")
  if (length(ing_ordered) > 0) {
    for (k in seq_along(ing_ordered)) band_cols[ing_ordered[k]] <- pastel_pool[((k - 1) %% length(pastel_pool)) + 1]
  }
  if (length(other_lbl) > 0) band_cols[other_lbl] <- "#E5E8E8"

  format_tip <- function(et, sp, pais, clase) {
    if (clase == "Curated voucher") {
      code <- sub("_.*$", "", et)
      sp_lbl <- sub("\\s*\\([^)]+\\)$", "", ifelse(is.na(sp) | sp == "", g_cap, gsub("_", " ", sp)))
      return(sprintf("%s · %s (Sucre, Colombia)", code, sp_lbl))
    }
    if (clase == "Outgroup") return(sprintf("%s (Outgroup)", gsub("_", " ", sub("^OUTGROUP_", "", et))))
    acc <- sub("^.*_", "", et)
    sp_short <- sub(paste0("^", g_cap, " "), paste0(substr(g_cap, 1, 1), ". "), gsub("_", " ", sub("_[^_]+$", "", et)))
    reg <- translate_country(sub(":.*$", "", pais))
    if (clase == "BOLD v5") return(sprintf("%s %s (%s · BOLD v5)", sp_short, acc, reg))
    sprintf("%s %s (%s)", sp_short, acc, reg)
  }

  tips_df$label <- mapply(format_tip, tips_df$etiqueta, tips_df$especie, tips_df$pais_localidad, tips_df$clase)

  nodes_df <- data.frame(node_id = (ntip + 1):(ntip + nnode), x = x_coords[(ntip + 1):(ntip + nnode)], y = y_coords[(ntip + 1):(ntip + nnode)], sup = tr$node.label, stringsAsFactors = FALSE)
  nodes_df <- subset(nodes_df, !is.na(sup) & sup != "" & sup != "Root")
  nodes_df$uf <- suppressWarnings(as.numeric(sub("^.*/", "", nodes_df$sup)))

  own_tip_ids <- tips_df$tip_id[tips_df$clase == "Curated voucher"]
  own_parents <- unique(tr$edge[is.element(tr$edge[, 2], own_tip_ids), 1])
  nodes_df$is_own_node <- is.element(nodes_df$node_id, own_parents)

  lw_tree <- ifelse(ntip > 250, 0.25, ifelse(ntip > 60, 0.42, 0.72))
  uf_min  <- ifelse(ntip <= 18, 70, 88)

  pA <- ggplot() +
    geom_rect(data = bands_df, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = band_sp), alpha = 0.42) +
    scale_fill_manual(values = band_cols, name = NULL) +
    geom_segment(data = edges_h, aes(x = x, xend = xend, y = y, yend = yend), colour = "#1C2833", linewidth = lw_tree) +
    geom_segment(data = edges_v, aes(x = x, xend = xend, y = y, yend = yend), colour = "#1C2833", linewidth = lw_tree)

  if (ntip <= 55) {
    tip_cols <- c("Curated voucher" = "#C0392B", "BOLD v5" = "#117864", "GenBank" = "#1F618D", "Outgroup" = "#566573")
    lbl_sz   <- ifelse(ntip <= 22, 2.95, ifelse(ntip <= 38, 2.35, 1.95))

    pA <- pA +
      geom_point(data = subset(tips_df, clase == "Curated voucher"), aes(x = x, y = y), shape = 18, size = 3.8, colour = "#C0392B") +
      geom_point(data = subset(tips_df, clase == "BOLD v5"), aes(x = x, y = y), shape = 17, size = 2.8, colour = "#117864") +
      geom_text(data = tips_df, aes(x = x + xmax_tree * 0.02, y = y, label = label, colour = clase,
                fontface = ifelse(is.element(clase, c("Curated voucher", "BOLD v5")), "bold", "plain")), hjust = 0, vjust = 0.5, size = lbl_sz) +
      geom_text(data = subset(nodes_df, !is_own_node & !is.na(uf) & uf >= uf_min), aes(x = x - xmax_tree * 0.01, y = y + 0.25, label = sup), hjust = 1, vjust = 0, size = 2.15, colour = "#34495E") +
      geom_label(data = subset(nodes_df, is_own_node), aes(x = x - xmax_tree * 0.015, y = y, label = sup), hjust = 1, vjust = 0.5, size = 2.4, fill = "#FDEDEC", colour = "#C0392B", fontface = "bold", label.padding = unit(0.12, "lines")) +
      scale_colour_manual(values = tip_cols, guide = "none") +
      coord_cartesian(xlim = c(-xmax_tree * 0.02, xmax_tree * 2.02), ylim = c(-0.4, ntip + 0.8), clip = "off")
  } else {
    focal_tips <- subset(tips_df, is.element(clase, c("Curated voucher", "Outgroup")))
    own_only   <- subset(tips_df, clase == "Curated voucher")
    pA <- pA +
      geom_segment(data = own_only, aes(x = x, xend = xmax_tree * 1.05, y = y, yend = y), colour = "#C0392B", linewidth = 0.45, linetype = "dashed") +
      geom_point(data = subset(tips_df, clase == "Outgroup"), aes(x = x, y = y), shape = 15, size = 2.8, colour = "#566573") +
      geom_point(data = own_only, aes(x = x, y = y), shape = 18, size = 3.8, colour = "#C0392B") +
      geom_label_repel(data = focal_tips, aes(x = xmax_tree * 1.05, y = y, label = label, colour = clase),
                       fill = "white", size = 2.5, fontface = "bold", nudge_x = xmax_tree * 0.07, hjust = 0, direction = "y",
                       segment.size = 0.35, max.overlaps = 30, label.padding = unit(0.14, "lines"), seed = 42) +
      scale_colour_manual(values = c("Curated voucher" = "#C0392B", "Outgroup" = "#2C3E50"), guide = "none") +
      coord_cartesian(xlim = c(-xmax_tree * 0.02, xmax_tree * 1.72), ylim = c(-ntip * 0.03, ntip * 1.03), clip = "off")
  }

  sb_len <- signif(xmax_tree * 0.18, 1)
  if (sb_len <= 0) sb_len <- 0.05
  y_sb <- ifelse(ntip <= 55, 0.25, -ntip * 0.015)

  pA <- pA +
    annotate("segment", x = xmax_tree * 0.03, xend = xmax_tree * 0.03 + sb_len, y = y_sb, yend = y_sb, colour = "#1C2833", linewidth = 0.85) +
    annotate("text", x = xmax_tree * 0.03 + sb_len / 2, y = y_sb, label = sprintf("%g subst./site", sb_len), vjust = 1.4, size = 2.65, colour = "#1C2833", fontface = "bold") +
    labs(title = sprintf("A. ML phylogeny of %s (IQ-TREE2 · %d bp)", g_cap, bp_len),
         subtitle = sprintf("%d unique ML haplotypes (including outgroup) · %d curated Colombian voucher(s)", ntip, length(own_tip_ids))) +
    guides(fill = guide_legend(ncol = 3, override.aes = list(alpha = 0.65))) +
    theme_void(base_family = "sans") +
    theme(plot.title = element_text(size = 11.2, face = "bold", colour = "#17202A", margin = margin(b = 3)),
          plot.subtitle = element_text(size = 8.9, colour = "#566573", margin = margin(b = 8)),
          legend.position = "bottom",
          legend.text = element_text(size = 7.8, face = "italic", colour = "#1C2833"),
          legend.key.size = unit(0.32, "cm"),
          legend.margin = margin(t = 6),
          plot.margin = margin(4, 10, 4, 4))

  max_x <- max(c(df_dist$pdist, 6), na.rm = TRUE) * 1.15
  y_txt_sz <- ifelse(length(sp_levels) > 10, 7.6, 8.6)
  top_y_idx <- length(sp_levels)

  src_cols <- c("Curated voucher (Sucre)" = "#C0392B", "Closest GenBank/BOLD match" = "#D35400", "GenBank" = "#1F618D", "BOLD v5" = "#117864", "Outgroup" = "#566573")
  src_shps <- c("Curated voucher (Sucre)" = 18, "Closest GenBank/BOLD match" = 18, "GenBank" = 16, "BOLD v5" = 17, "Outgroup" = 15)
  present_src <- intersect(names(src_cols), unique(df_dist$fuente))
  df_dist$fuente <- factor(df_dist$fuente, levels = present_src)

  best_pts <- subset(df_dist, fuente == "Closest GenBank/BOLD match")
  best_pts$hit_lbl <- sprintf("min: %.2f%%", best_pts$pdist)

  set.seed(42)
  pB <- ggplot(df_dist, aes(x = pdist, y = grupo)) +
    annotate("rect", xmin = -max_x * 0.02, xmax = max_x, ymin = top_y_idx - 0.45, ymax = top_y_idx + 0.45, fill = "#FADBD8", alpha = 0.55) +
    annotate("rect", xmin = 0, xmax = 2, ymin = -Inf, ymax = Inf, fill = "#EAFAF1", alpha = 0.65) +
    geom_vline(xintercept = 2, linetype = "dashed", colour = "#1E8449", linewidth = 0.65) +
    geom_vline(xintercept = 5, linetype = "dotted", colour = "#B9770E", linewidth = 0.65) +
    annotate("text", x = 1.0, y = Inf, vjust = 1.3, label = "<2%\nintra", size = 2.5, colour = "#1E8449", fontface = "bold", lineheight = 0.95) +
    annotate("text", x = 5 + max_x * 0.015, y = Inf, vjust = 1.3, hjust = 0, label = "5% barcoding\ngap", size = 2.5, colour = "#B9770E", fontface = "bold", lineheight = 0.95) +
    stat_summary(fun.min = min, fun.max = max, geom = "linerange", linewidth = 2.2, colour = "#D5DBDB") +
    geom_jitter(data = subset(df_dist, !is.element(fuente, c("Curated voucher (Sucre)", "Closest GenBank/BOLD match"))),
                aes(colour = fuente, shape = fuente), height = 0.14, width = 0, size = 2.8, alpha = 0.85) +
    geom_point(data = best_pts, aes(colour = fuente, shape = fuente), size = 4.2) +
    geom_text(data = best_pts, aes(label = hit_lbl), vjust = -0.95, size = 2.55, fontface = "bold", colour = "#D35400") +
    geom_jitter(data = subset(df_dist, fuente == "Curated voucher (Sucre)"),
                aes(colour = fuente, shape = fuente), height = 0.10, width = 0, size = 4.3) +
    annotate("text", x = max(own_pvals) + max_x * 0.03, y = top_y_idx, label = own_lbl_txt,
             hjust = 0, vjust = 0.5, size = 2.65, fontface = "bold", colour = "#C0392B") +
    scale_colour_manual(values = src_cols[present_src]) +
    scale_shape_manual(values = src_shps[present_src]) +
    scale_x_continuous(limits = c(-max_x * 0.03, max_x), labels = function(x) paste0(round(x, 1), "%")) +
    labs(title = sprintf("B. Pairwise p-distances from %s", own_codes),
         subtitle = sprintf("Curated Colombian vouchers vs. %d reference sequences (%d bp)", nrow(df_ref), bp_len),
         x = "Uncorrected p-distance to closest Colombian voucher (%)", y = NULL) +
    guides(colour = guide_legend(ncol = 2), shape = guide_legend(ncol = 2)) +
    theme_minimal(base_size = 10.2, base_family = "sans") +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "#EAEDED", linewidth = 0.45),
          axis.line.x = element_line(colour = "#2C3E50", linewidth = 0.55),
          axis.text.y = element_text(colour = "#1C2833", face = "bold.italic", size = y_txt_sz),
          axis.text.x = element_text(colour = "#1C2833", size = 8.8),
          axis.title.x = element_text(colour = "#1C2833", face = "bold", size = 9.6, margin = margin(t = 6)),
          plot.title = element_text(colour = "#17202A", face = "bold", size = 11.2, margin = margin(b = 3)),
          plot.subtitle = element_text(colour = "#566573", size = 8.8, margin = margin(b = 8)),
          legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 8.0))

  (pA | pB) + plot_layout(widths = c(1.35, 1.0)) +
    plot_annotation(
      title = sprintf("Supplementary Figure S%d. ML phylogeny and COI p-distance distribution for %s", fig_idx, g_cap),
      subtitle = sprintf("Curated Colombian voucher(s): %s · Reproducible CLI pipeline (coi-bat-delimitation-cli)", own_codes),
      theme = theme(plot.title = element_text(size = 12.6, face = "bold", colour = "#17202A", margin = margin(b = 3)),
                    plot.subtitle = element_text(size = 9.5, colour = "#566573", margin = margin(b = 8)))
    )
}

pdf_ms   <- file.path(base_data, "resultados_manuscrito/Appendix_S2_Phylogenies_and_Distances_EN.pdf")
pdf_repo <- "results/Appendix_S2_Phylogenies_and_Distances_EN.pdf"

cairo_pdf(pdf_ms, width = 13.6, height = 7.0, onefile = TRUE)
for (i in seq_along(genera_supp)) {
  g <- genera_supp[i]
  fig <- build_genus_figure(g, i)
  print(fig)
  png_name <- sprintf("FigS%02d_%s_EN.png", i, g)
  ggsave(file.path(out_repo, png_name), fig, width = 13.6, height = 7.0, dpi = 300, bg = "white")
  ggsave(file.path(out_ms, png_name), fig, width = 13.6, height = 7.0, dpi = 300, bg = "white")
  cat(sprintf("Generated FigS%02d (%s)\n", i, g))
}
dev.off()
file.copy(pdf_ms, pdf_repo, overwrite = TRUE)
cat("Compiled updated 14-page atlas: Appendix_S2_Phylogenies_and_Distances_EN.pdf\n")
