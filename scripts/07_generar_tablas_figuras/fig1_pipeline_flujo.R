#!/usr/bin/env Rscript
# Fig1_pipeline_flujo: Diagrama de flujo técnico del pipeline reproducible CLI
# Genera SVG, PDF y PNG (300 dpi) en resultados_manuscrito/figuras/

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(svglite)
})

dir.create("results/figuras", recursive = TRUE, showWarnings = FALSE)

# Helper para cajas con esquinas redondeadas usando ggplot2 + geom_polygon / annotate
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

# Definición de nodos principales (coordenadas en lienzo 0..16 x 0..9.2)
boxes <- data.frame(
  id = c("B1", "B2", "B3", "B4", "B5A", "B5B", "B6"),
  xmin = c(0.3,  4.3,  8.3, 12.1,  6.1, 10.6,  0.3),
  xmax = c(3.7,  7.7, 11.5, 15.7, 10.0, 15.7,  5.4),
  ymin = c(5.3,  5.3,  5.3,  5.3,  2.1,  2.1,  2.1),
  ymax = c(8.3,  8.3,  8.3,  8.3,  4.4,  4.4,  4.4),
  fill = c("#EBF5FB", "#E8F8F5", "#F4ECF7", "#FEF9E7", "#EAFAF1", "#FDEDEC", "#F2F4F4"),
  col  = c("#1B4F72", "#117864", "#5B2C6F", "#B9770E", "#1E8449", "#A93226", "#2C3E50"),
  step = c(
    "1. Curaduría Sanger (.ab1)",
    "2. Referencias GenBank + BOLD",
    "3. MAFFT + Bloque COI + Filtro NN",
    "4. Filogenia ML (IQ-TREE2)",
    "5A. Delimitación sin reloj (mPTP)",
    "5B. Ultrametrización + KC + GMYC",
    "6. Síntesis y Tablas Maestras"
  ),
  body = c(
    "sangeranalyseR (Mott 0.001 ≈ Q30)\n70 .ab1 → 35 pares F/R\nTraducción mitocondrial Tabla 2\n→ 29 consensos curados (0 N, 0 *)\n6 excluidos · +2 géneros nuevos (BLAST)",
    "descargar_coi_genbank.py (550–750 pb)\nSin UNVERIFIED ni mitogenomas\n≤5 IUPAC · 0 paradas · auto-hebra\nFiltro sinonimias (405 excl., Dermanura)\n+ 1 outgroup limpio · +1 BOLD v5",
    "mafft --auto + recortar_bloque_coi.py\nBloque codificante marco +1 (606–657 pb)\n0 indels internos · 0 paradas\nFiltro NN >15% (6 contaminantes excl.)\n9,011 seqs → 3,887 haplotipos ML",
    "iqtree2 -m MFP -B 1000 --alrt 1000\nSobre haplotipos únicos + outgroup\nModelFinder (BIC) por género\nEnraizamiento con grupo externo\n15/15 árboles ML de alta resolución",
    "mptp --minbr_auto --ml --multi\n--outgroup_crop (sin outgroup)\nValidador independiente de reloj\nRobusto en árboles masivos (>500 tips)\n15/15 géneros (LRT verificado)",
    "Poda outgroup + colapso d < 1e-5 (3,167 hap.)\nchronos: strict, correlated, relaxed\nKendall-Colijn (ML_norm = 1.0; λ=0, λ=1)\nGMYC single-threshold (splits)\nDetección de no-convergencia en >350 tips",
    "Cruce 2015 (307 pb) vs. 2026 (~650 pb)\n15 géneros · 29 muestras propias\nConsenso mPTP vs. GMYC + soportes ML\nTablas maestras (.csv/.md)\nFiguras vectoriales reproducibles"
  ),
  stringsAsFactors = FALSE
)

# Banda inferior de 4 Puntos de Control de Calidad (QC Gates)
qc <- data.frame(
  id   = c("QC1", "QC2", "QC3", "QC4"),
  xmin = c(0.3,  4.25,  8.2, 12.15),
  xmax = c(3.85, 7.80, 11.75, 15.7),
  ymin = c(0.24, 0.24, 0.24, 0.24),
  ymax = c(1.48, 1.48, 1.48, 1.48),
  col  = c("#1B4F72", "#117864", "#5B2C6F", "#1E8449"),
  lbl  = c(
    "QC 1 · Integridad Sanger\nTabla 2 · 0 NUMTs · 0 paradas\nRescates: 6TI, 26RM, 14pa, 01co",
    "QC 2 · Taxonomía Limpia\n-405 sinonimias excluidas\n(Vampyriscus, Dermanura, Artibeus sp.)",
    "QC 3 · Filtro Outliers NN >15%\n-6 contaminantes GenBank excluidos\n(muestras propias siempre protegidas)",
    "QC 4 · Validación Cruzada\nKC λ=0 (topología) · KC λ=1 (ramas)\nmPTP sin reloj como validador"
  ),
  stringsAsFactors = FALSE
)

# Construir polígonos redondeados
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

# Flechas de flujo
arr_style <- arrow(length = unit(0.22, "cm"), type = "closed")
arrows_df <- data.frame(
  x    = c(3.75, 7.75, 11.55, 13.9, 13.9,  8.05, 10.55,  6.05),
  y    = c(6.80, 6.80,  6.80, 5.25, 4.80,  4.80,  3.25,  3.25),
  xend = c(4.25, 8.25, 12.05, 13.9, 13.9,  8.05, 10.05,  5.45),
  yend = c(6.80, 6.80,  6.80, 4.80, 4.45,  4.45,  3.25,  3.25),
  has_arr = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE)
)

p <- ggplot() +
  # Fondo sutil para banda de QC
  annotate("rect", xmin = 0.15, xmax = 15.85, ymin = 0.18, ymax = 1.82,
           fill = "#F8F9F9", colour = "#D5DBDB", linewidth = 0.5, linetype = "dashed") +
  annotate("text", x = 0.35, y = 1.66, label = "PUNTOS DE CONTROL DE CALIDAD INTEGRADOS (QC GATES)",
           hjust = 0, vjust = 0.5, size = 3.1, fontface = "bold", colour = "#566573") +

  # Cajas principales
  geom_polygon(data = poly_boxes, aes(x = x, y = y, group = id, fill = fill, colour = col),
               linewidth = 0.85) +
  geom_polygon(data = poly_hdr, aes(x = x, y = y, group = id, fill = fill, colour = col),
               linewidth = 0.6) +
  scale_fill_identity() +
  scale_colour_identity() +

  # Títulos de cajas
  geom_text(data = boxes, aes(x = (xmin + xmax) / 2, y = ymax - 0.31, label = step),
            colour = "white", fontface = "bold", size = 3.15, hjust = 0.5, vjust = 0.5) +
  # Texto interior de cajas
  geom_text(data = boxes, aes(x = (xmin + xmax) / 2, y = (ymin + ymax - 0.62) / 2, label = body),
            colour = "#1C2833", size = 2.75, lineheight = 1.24, hjust = 0.5, vjust = 0.5) +

  # Flechas principales (fila superior)
  geom_segment(aes(x = 3.74, y = 6.8, xend = 4.24, yend = 6.8),
               colour = "#2C3E50", linewidth = 0.9, arrow = arr_style) +
  geom_segment(aes(x = 7.74, y = 6.8, xend = 8.24, yend = 6.8),
               colour = "#2C3E50", linewidth = 0.9, arrow = arr_style) +
  geom_segment(aes(x = 11.54, y = 6.8, xend = 12.04, yend = 6.8),
               colour = "#2C3E50", linewidth = 0.9, arrow = arr_style) +

  # Bifurcación desde IQ-TREE2 (B4) hacia 5A (mPTP) y 5B (chronos+GMYC)
  geom_segment(aes(x = 13.9, y = 5.28, xend = 13.9, yend = 4.86), colour = "#2C3E50", linewidth = 0.9) +
  geom_segment(aes(x = 8.05, y = 4.86, xend = 13.9, yend = 4.86), colour = "#2C3E50", linewidth = 0.9) +
  geom_segment(aes(x = 13.9, y = 4.86, xend = 13.9, yend = 4.46),
               colour = "#A93226", linewidth = 0.9, arrow = arr_style) +
  geom_segment(aes(x = 8.05, y = 4.86, xend = 8.05, yend = 4.46),
               colour = "#1E8449", linewidth = 0.9, arrow = arr_style) +
  annotate("label", x = 10.95, y = 4.86, label = "Validación dual independiente",
           size = 2.65, fontface = "bold", fill = "white", colour = "#2C3E50",
           label.size = 0.3, label.padding = unit(0.15, "lines")) +

  # Conexión 5B -> 5A (cruce) y hacia 6 (Síntesis)
  geom_segment(aes(x = 10.58, y = 3.25, xend = 10.04, yend = 3.25),
               colour = "#566573", linewidth = 0.8, linetype = "dotted", arrow = arr_style) +
  geom_segment(aes(x = 6.08, y = 3.25, xend = 5.45, yend = 3.25),
               colour = "#2C3E50", linewidth = 0.9, arrow = arr_style) +

  # Cajas QC inferiores
  geom_polygon(data = poly_qc, aes(x = x, y = y, group = id, colour = col),
               fill = "white", linewidth = 0.8) +
  geom_text(data = qc, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = lbl, colour = col),
            size = 2.45, fontface = "bold", lineheight = 1.15, hjust = 0.5, vjust = 0.5) +

  # Encabezado general
  annotate("text", x = 0.3, y = 9.0,
           label = "Figura 1. Pipeline CLI reproducible de curaduría COI, filogenia ML y delimitación dual (GMYC + mPTP)",
           hjust = 0, vjust = 0.5, size = 4.4, fontface = "bold", colour = "#17202A") +
  annotate("text", x = 0.3, y = 8.62,
           label = "Orquestación en Bash / Python / R sobre 15 géneros de murciélagos neotropicales (9,011 secuencias COI · 606–657 pb · 29 muestras propias)",
           hjust = 0, vjust = 0.5, size = 3.15, colour = "#566573") +

  coord_fixed(ratio = 0.88, xlim = c(0, 16), ylim = c(0.05, 9.25), expand = FALSE) +
  theme_void(base_family = "sans") +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(8, 8, 8, 8)
  )

out_base <- "results/figuras/Fig1_pipeline_flujo"
svglite(paste0(out_base, ".svg"), width = 13.5, height = 7.4)
print(p)
dev.off()

cairo_pdf(paste0(out_base, ".pdf"), width = 13.5, height = 7.4)
print(p)
dev.off()

ggsave(paste0(out_base, ".png"), p, width = 13.5, height = 7.4, dpi = 300, bg = "white")
cat("Generada Fig1_pipeline_flujo (.svg, .pdf, .png 300 dpi)\n")
