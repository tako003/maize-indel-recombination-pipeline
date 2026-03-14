#!/usr/bin/env Rscript
# =============================================================================
# Optimized: Tile-based density heatmaps + spatial LOESS profiles (B73 v5)
#   - Computes densities for Small/Medium/Large indels + CO windows
#   - Figure 1: 2x2 karyoploteR heatmaps (PNG + PDF)
#   - Figure 2: 2x2 spatial LOESS panels with centromere shading (PNG + PDF)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(GenomicRanges)
  library(IRanges)
  library(karyoploteR)
  library(ggplot2)
  library(cowplot)
  library(patchwork)
})

# -------------------------------
# User-config (files + outputs)
# -------------------------------
genome_file      <- "B73_chr1-10_size_v5.bed"      # columns: chr(1-10), start0, end
centromeres_file <- "centromeres_v5.bed"           # columns: chr(1-10), start0, end
bed_small  <- "indels_1-50bp_all_v5_3col.bed"
bed_medium <- "medium_indels_cleaned_v5.bed"
bed_large  <- "large_indels_cleaned_v5.bed"
bed_co     <- "co_2kb_up_down_merged_nam_v5.bed"   # CO windows

tile_width <- 2.5e5  # 250 kb bins; tune as needed

# Output stems (two composite figures)
out_heatmap_stem <- "Figure_TileDensity_Heatmaps_ABCD"
out_spatial_stem <- "Figure_SpatialDensity_Loess_ABCD"

# Readability defaults
dpi_png      <- 400
heatmap_w_in <- 14
heatmap_h_in <- 10
spatial_w_in <- 14
spatial_h_in <- 10

# -------------------------------
# Helpers
# -------------------------------
norm_chr <- function(x) {
  x <- as.character(x)
  x <- gsub("^chr", "", x, ignore.case = TRUE)
  paste0("chr", x)
}

read_bed3_as_gr <- function(path, chr_levels = NULL) {
  dt <- fread(path, header = FALSE, sep = "\t", showProgress = FALSE)
  dt <- dt[!grepl("^(#|track|browser)", dt[[1]]), ]
  dt <- dt[, 1:3]
  setnames(dt, c("chr", "start0", "end"))
  dt[, chr := norm_chr(chr)]
  if (!is.null(chr_levels)) dt <- dt[chr %in% chr_levels]
  GRanges(seqnames = dt$chr,
          ranges   = IRanges(start = as.integer(dt$start0) + 1L,
                             end   = as.integer(dt$end)))
}

read_genome_df <- function(path) {
  g <- fread(path, header = FALSE, sep = "\t", showProgress = FALSE)
  setnames(g, c("chr", "start0", "end"))
  g[, chr := norm_chr(chr)]
  g <- g[chr %in% paste0("chr", 1:10)]
  g
}

save_dual_plot <- function(p, stem, w, h, dpi = 300) {
  ggsave(paste0(stem, ".png"), p, width = w, height = h, units = "in", dpi = dpi, bg = "white")
  ggsave(paste0(stem, ".pdf"), p, width = w, height = h, units = "in", device = "pdf", bg = "white")
}

# Transform + clamp values for heatmap color scaling
prep_for_heatmap <- function(x, transform = c("log1p", "none"), clamp_q = c(0.01, 0.99)) {
  transform <- match.arg(transform)
  x0 <- x
  if (transform == "log1p") x <- log1p(x)
  lo <- as.numeric(quantile(x, clamp_q[1], na.rm = TRUE))
  hi <- as.numeric(quantile(x, clamp_q[2], na.rm = TRUE))
  x  <- pmin(pmax(x, lo), hi)
  list(raw = x0, x = x, lo = lo, hi = hi, transform = transform)
}

# Build per-chromosome midpoints and summary values (for labeling)
chr_summary_labels <- function(tiles_gr, raw_vals, fun = median) {
  df <- as.data.frame(tiles_gr)[, c("seqnames", "start", "end")]
  df$val <- raw_vals
  df %>%
    group_by(seqnames) %>%
    summarise(val = fun(val, na.rm = TRUE),
              mid = floor((min(start) + max(end))/2),
              .groups = "drop") %>%
    as.data.frame()
}

# Base-graphics colorbar (works reliably with karyoploteR)
draw_colorbar <- function(cols, lo, hi, xleft=0.93, xright=0.955, ybot=0.28, ytop=0.78, cex=0.75) {
  n <- length(cols)
  ys <- seq(ybot, ytop, length.out = n + 1)
  for (i in seq_len(n)) rect(xleft, ys[i], xright, ys[i+1], col = cols[i], border = NA, xpd = NA)
  text(xright + 0.01, ybot, paste0("low (", signif(lo, 3), ")"), adj = c(0, 0.5), cex = cex, xpd = NA)
  text(xright + 0.01, ytop, paste0("high (", signif(hi, 3), ")"), adj = c(0, 0.5), cex = cex, xpd = NA)
}

# Draw one karyoploteR heatmap to PNG+PDF
plot_karyo_heatmap_dual <- function(tiles_gr, cent_gr, custom_genome_df,
                                    value_vec, file_stem, title,
                                    transform = "log1p", clamp_q = c(0.01, 0.99),
                                    w_in = 11, h_in = 7.5, dpi = 300) {
  
  prep <- prep_for_heatmap(value_vec, transform = transform, clamp_q = clamp_q)
  cols <- colorRampPalette(c("blue", "yellow", "red"))(100)
  
  # more headroom so panel labels (added later) won’t fight the title
  pp <- getDefaultPlotParams(plot.type = 2)
  pp$title1.cex <- 1.7
  pp$topmargin  <- 35
  
  # chromosome labels (raw median)
  lab <- chr_summary_labels(tiles_gr, prep$raw, fun = median)
  lab_gr <- GRanges(seqnames = lab$seqnames,
                    ranges   = IRanges(start = lab$mid, end = lab$mid))
  lab_txt <- paste0("median dens=", formatC(lab$val, format = "f", digits = 3))
  
  draw_one <- function(device = c("png", "pdf")) {
    device <- match.arg(device)
    if (device == "png") {
      png(paste0(file_stem, ".png"), width = w_in, height = h_in, units = "in", res = dpi, bg = "white")
    } else {
      pdf(paste0(file_stem, ".pdf"), width = w_in, height = h_in, bg = "white", useDingbats = FALSE)
    }
    
    kp <- plotKaryotype(genome = custom_genome_df,
                        chromosomes = "all",
                        plot.type = 2,
                        main = title,
                        plot.params = pp)
    
    kpHeatmap(kp, data = tiles_gr, y = prep$x, col = cols, r0 = 0.22, r1 = 0.78)
    kpAxis(kp, r0 = 0.22, r1 = 0.78, side = 2, cex = 0.9, label.margin = 0.02)
    
    kpPlotRegions(kp, data = cent_gr, col = "grey50", border = NA, r0 = 0.05, r1 = 0.15)
    
    kpText(kp, data = lab_gr, labels = lab_txt,
           y = rep(0, length(lab_txt)), r0 = 0.83, r1 = 0.98, cex = 0.75, pos = 3)
    
    draw_colorbar(cols, prep$lo, prep$hi, cex = 0.75)
    
    dev.off()
  }
  
  draw_one("png")
  draw_one("pdf")
}

# -------------------------------
# 1) Read genome + centromeres
# -------------------------------
cat("Reading genome and centromeres...\n")
genome_df <- read_genome_df(genome_file)

custom.genome <- data.frame(chr   = genome_df$chr,
                            start = 0,
                            end   = genome_df$end,
                            stringsAsFactors = FALSE)

chr_levels <- custom.genome$chr
seqlens    <- setNames(custom.genome$end, custom.genome$chr)

cent_gr <- {
  cdt <- fread(centromeres_file, header = FALSE, sep = "\t", showProgress = FALSE)
  setnames(cdt, c("chr", "start0", "end"))
  cdt[, chr := norm_chr(chr)]
  cdt <- cdt[chr %in% chr_levels]
  GRanges(seqnames = cdt$chr,
          ranges   = IRanges(start = as.integer(cdt$start0) + 1L,
                             end   = as.integer(cdt$end)))
}

cent_df_mb <- as.data.frame(cent_gr)
names(cent_df_mb)[1] <- "chr"
cent_df_mb$start_mb <- cent_df_mb$start / 1e6
cent_df_mb$end_mb   <- cent_df_mb$end   / 1e6

# -------------------------------
# 2) Read tracks (indels + CO)
# -------------------------------
cat("Reading BED tracks...\n")
gr_small  <- read_bed3_as_gr(bed_small,  chr_levels)
gr_medium <- read_bed3_as_gr(bed_medium, chr_levels)
gr_large  <- read_bed3_as_gr(bed_large,  chr_levels)
gr_co     <- read_bed3_as_gr(bed_co,     chr_levels)

# -------------------------------
# 3) Tile genome once + compute densities
# -------------------------------
cat("Tiling genome and computing densities...\n")
tiles <- tileGenome(seqlengths = seqlens,
                    tilewidth = tile_width,
                    cut.last.tile.in.chrom = TRUE)

tiles$n_small  <- countOverlaps(tiles, gr_small)
tiles$n_medium <- countOverlaps(tiles, gr_medium)
tiles$n_large  <- countOverlaps(tiles, gr_large)
tiles$n_co     <- countOverlaps(tiles, gr_co)

tiles$dens_small  <- tiles$n_small  / tile_width
tiles$dens_medium <- tiles$n_medium / tile_width
tiles$dens_large  <- tiles$n_large  / tile_width
tiles$dens_co     <- tiles$n_co     / tile_width

# -------------------------------
# 4) FIGURE 1: 2x2 Heatmaps (karyoploteR) -> assemble ABCD
# -------------------------------
cat("Rendering karyoploteR heatmaps (PNG+PDF each)...\n")

# Create individual panels (vector PDF + raster PNG)
plot_karyo_heatmap_dual(tiles, cent_gr, custom.genome, tiles$dens_small,
                        file_stem = "Heatmap_Small",
                        title = "SMALL INDEL DENSITY HEATMAP (TILED)",
                        w_in = 11, h_in = 7.5, dpi = 350)

plot_karyo_heatmap_dual(tiles, cent_gr, custom.genome, tiles$dens_medium,
                        file_stem = "Heatmap_Medium",
                        title = "MEDIUM INDEL DENSITY HEATMAP (TILED)",
                        w_in = 11, h_in = 7.5, dpi = 350)

plot_karyo_heatmap_dual(tiles, cent_gr, custom.genome, tiles$dens_large,
                        file_stem = "Heatmap_Large",
                        title = "LARGE INDEL DENSITY HEATMAP (TILED)",
                        w_in = 11, h_in = 7.5, dpi = 350)

plot_karyo_heatmap_dual(tiles, cent_gr, custom.genome, tiles$dens_co,
                        file_stem = "Heatmap_CO",
                        title = "CROSSOVER (CO) DENSITY HEATMAP (TILED)",
                        w_in = 11, h_in = 7.5, dpi = 350)

# Assemble into one readable 2x2 panel figure (A–D labels do NOT overlap titles)
cat("Assembling Figure 1 (ABCD heatmaps)...\n")
panelA <- ggdraw() + draw_image("Heatmap_Small.png")  + draw_label("A", x=0.01, y=0.995, hjust=0, vjust=1, fontface="bold", size=18)
panelB <- ggdraw() + draw_image("Heatmap_Medium.png") + draw_label("B", x=0.01, y=0.995, hjust=0, vjust=1, fontface="bold", size=18)
panelC <- ggdraw() + draw_image("Heatmap_Large.png")  + draw_label("C", x=0.01, y=0.995, hjust=0, vjust=1, fontface="bold", size=18)
panelD <- ggdraw() + draw_image("Heatmap_CO.png")     + draw_label("D", x=0.01, y=0.995, hjust=0, vjust=1, fontface="bold", size=18)

fig1 <- plot_grid(panelA, panelB, panelC, panelD, ncol = 2, align = "hv")

save_dual_plot(fig1, out_heatmap_stem, w = heatmap_w_in, h = heatmap_h_in, dpi = dpi_png)

# -------------------------------
# 5) FIGURE 2: Spatial LOESS (2x2) with centromere shading -> PNG+PDF
# -------------------------------
cat("Building spatial LOESS panels...\n")
density_df <- as.data.frame(tiles) %>%
  transmute(chr = as.character(seqnames),
            start = start, end = end,
            mid_mb = ((start + end)/2) / 1e6,
            dens_small  = dens_small,
            dens_medium = dens_medium,
            dens_large  = dens_large,
            dens_co     = dens_co)

make_spatial_panel <- function(ycol, title) {
  ggplot(density_df, aes(x = mid_mb, y = .data[[ycol]])) +
    geom_rect(
      data = cent_df_mb,
      aes(xmin = start_mb, xmax = end_mb, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE,
      fill = "darkgray", alpha = 0.45
    ) +
    geom_smooth(method = "loess", span = 0.20, se = FALSE, linewidth = 0.8) +
    facet_wrap(~chr, scales = "free_x", ncol = 2) +
    labs(title = title,
         x = "Genomic coordinate (Mb)",
         y = paste0("Density per ", format(tile_width, scientific = TRUE), " bp tile")) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(b = 8)),
      strip.background = element_rect(fill = "grey90", color = NA),
      strip.text = element_text(size = 11),
      axis.title = element_text(size = 12),
      axis.text  = element_text(size = 10),
      plot.margin = margin(6, 6, 6, 6)
    )
}

p1 <- make_spatial_panel("dens_small",  "Small indel density across chromosomes (LOESS)")
p2 <- make_spatial_panel("dens_medium", "Medium indel density across chromosomes (LOESS)")
p3 <- make_spatial_panel("dens_large",  "Large indel density across chromosomes (LOESS)")
p4 <- make_spatial_panel("dens_co",     "CO window density across chromosomes (LOESS)")

fig2 <- (p1 + p2) / (p3 + p4) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 16),
        plot.tag.position = c(0.01, 0.99))

save_dual_plot(fig2, out_spatial_stem, w = spatial_w_in, h = spatial_h_in, dpi = dpi_png)

cat("✓ Done.\n")
cat("  - ", out_heatmap_stem, ".png/.pdf\n", sep = "")
cat("  - ", out_spatial_stem, ".png/.pdf\n", sep = "")

# ============================================================
# DROP-IN FIX (replace your Track1+Track2 construction with this)
#
# Goals:
#  (1) Track 1 + Track 2 share SAME x-axis in Mb (0 .. chr1_len)
#  (2) Track 1 ideogram (chr bar) is BIGGER (like your earlier version)
#  (3) Remove pericentromere "definition"/label text; ONLY keep centromere label
#      (but still OK to *draw* peri shading/lines if you want; NO text for it)
# ============================================================

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(ggplot2)
  library(dplyr)
  library(scales)
  library(cowplot)
  library(mgcv)
})

chr_pick <- "chr1"

# ---- Ensure df (chr1 tiles) exists ----
# Requires: tiles (GRanges), cent_gr (GRanges), tile_width numeric, custom.genome data.frame
if (!("density_co" %in% names(mcols(tiles)))) {
  if ("co_count" %in% names(mcols(tiles))) {
    tiles$density_co <- tiles$co_count / tile_width
  } else if ("small_count" %in% names(mcols(tiles))) {
    message("NOTE: using tiles$small_count as CO counts.")
    tiles$density_co <- tiles$small_count / tile_width
  } else stop("Need tiles$density_co (or co_count/small_count).")
}

tiles_chr1 <- tiles[as.character(seqnames(tiles)) == chr_pick]
df <- as.data.frame(tiles_chr1) %>%
  transmute(
    start_bp = start,
    end_bp   = end,
    mid_bp   = (start + end) / 2,
    mid_mb   = mid_bp / 1e6,
    dens     = mcols(tiles_chr1)$density_co
  ) %>% arrange(mid_mb)

chr_len_bp <- max(df$end_bp, na.rm = TRUE)
chr_len_mb <- chr_len_bp / 1e6

# ---- Centromere coordinates ----
cent_chr1 <- cent_gr[as.character(seqnames(cent_gr)) == chr_pick]
if (length(cent_chr1) == 0) stop("No centromere intervals for chr1 in cent_gr.")
cent_start_bp <- min(start(cent_chr1))
cent_end_bp   <- max(end(cent_chr1))
cent_start_mb <- cent_start_bp / 1e6
cent_end_mb   <- cent_end_bp / 1e6
cent_mid_mb   <- (cent_start_mb + cent_end_mb) / 2

# ---- Pericentromere region (used for shading/lines only; NO text) ----
peri_pad_bp   <- 1e6
peri_start_mb <- max(0, (cent_start_bp - peri_pad_bp) / 1e6)
peri_end_mb   <- min(chr_len_mb, (cent_end_bp + peri_pad_bp) / 1e6)

# ============================================================
# TRACK 1 (ggplot): heatmap strip + BIG ideogram bar
#   - same x scale as Track 2
#   - centromere label ONLY
# ============================================================

# Transform for heat colors
df$hm <- log1p(df$dens)
lo <- quantile(df$hm, 0.01, na.rm = TRUE)
hi <- quantile(df$hm, 0.99, na.rm = TRUE)
df$hm_clamp <- pmin(pmax(df$hm, lo), hi)

# Heatmap strip occupies y in [0.62, 0.86], ideogram bar in [0.18, 0.42]
# (so the chr bar is visibly "bigger")
strip_ymin <- 0.62
strip_ymax <- 0.86
bar_ymin   <- 0.18
bar_ymax   <- 0.42

track1 <- ggplot() +
  # centromere shading
  geom_rect(aes(xmin = cent_start_mb, xmax = cent_end_mb, ymin = -Inf, ymax = Inf),
            fill = "grey55", alpha = 0.14) +
  # heatmap strip
  geom_rect(data = df,
            aes(xmin = start_bp/1e6, xmax = end_bp/1e6,
                ymin = strip_ymin, ymax = strip_ymax,
                fill = hm_clamp),
            color = NA) +
  # centromere boundaries (dashed)
  geom_vline(xintercept = c(cent_start_mb, cent_end_mb),
             linetype = "dashed", linewidth = 0.8, color = "grey20") +
  # ONLY centromere label (no pericentromere label)
  annotate("text", x = cent_mid_mb, y = 0.95, label = "Centromere",
           fontface = "bold", size = 5, color = "grey20") +
  scale_fill_gradientn(
    colours = c("#2c7bb6", "#abd9e9", "#ffffbf", "#fdae61", "#d7191c"),
    name = "log(1 + CO)"
  ) +
  scale_x_continuous(limits = c(0, chr_len_mb), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  labs(title = "Chromosome 1: CO density heatmap", x = NULL, y = NULL) +
  theme_void(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 18, margin = margin(b = 8)),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    plot.margin = margin(10, 16, 2, 12)
  )

# ============================================================
# TRACK 2 (ggplot): smoothed function ONLY (no dots), less smooth, colored
#   - same x scale as Track 1
#   - keep region annotation in legend; remove any "±1Mb" text (done)
# ============================================================

df_line <- df %>% transmute(x = mid_mb, y = dens) %>% arrange(x)
y_cap <- quantile(df_line$y, 0.995, na.rm = TRUE)
df_line$y_fit <- pmin(df_line$y, y_cap)

# less smoothing (wigglier): increase k modestly; REML keeps it stable
fit <- mgcv::gam(y_fit ~ s(x, k = 220), data = df_line, method = "REML")
pred_df <- data.frame(x = seq(0, chr_len_mb, length.out = 1800))
pred_df$y <- as.numeric(predict(fit, newdata = pred_df))

seg_df <- data.frame(
  x0 = pred_df$x[-nrow(pred_df)],
  x1 = pred_df$x[-1],
  y0 = pred_df$y[-nrow(pred_df)],
  y1 = pred_df$y[-1]
)
seg_df$y_mid <- (seg_df$y0 + seg_df$y1)/2

region_df <- data.frame(
  xmin = cent_start_mb,
  xmax = cent_end_mb,
  band = factor("Centromere", levels = "Centromere")
)

boundary_df <- data.frame(
  x = c(cent_start_mb, cent_end_mb),
  what = factor("Centromere boundaries")
)

track2 <- ggplot() +
  geom_rect(data = region_df,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = band),
            alpha = 0.22) +
  geom_vline(data = boundary_df,
             aes(xintercept = x, linetype = what),
             linewidth = 0.75, color = "grey20") +
  geom_segment(data = seg_df,
               aes(x = x0, xend = x1, y = y0, yend = y1, color = y_mid),
               linewidth = 1.3, lineend = "round") +
  scale_x_continuous(limits = c(0, chr_len_mb), expand = c(0, 0)) +
  scale_color_gradientn(
    colours = c("#2c7bb6", "#abd9e9", "#ffffbf", "#fdae61", "#d7191c"),
    name = paste0("CO density\n(per ", format(tile_width, scientific = TRUE), " bp tile)")
  ) +
  scale_fill_manual(
    values = c("Centromere" = "grey55"),
    name = "Annotated regions"
  ) +
  scale_linetype_manual(
    values = c("Centromere boundaries" = "dashed"),
    name = "Dashed vertical lines"
  ) +
  labs(
    title = "Chromosome 1: CO density along chromosome",
    x = "Chr1 position (Mb)",
    y = paste0("CO density per ", format(tile_width, scientific = TRUE), " bp tile")
  ) +
  theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 18),
    legend.position = "right",
    legend.box = "vertical",
    legend.title = element_text(face = "bold"),
    plot.margin = margin(6, 16, 10, 12)
  ) +
  guides(
    fill = guide_legend(order = 1, override.aes = list(alpha = 0.35)),
    linetype = guide_legend(order = 2),
    color = guide_colorbar(order = 3)
  )

# ============================================================
# STACK + EXPORT (shared x-axis by construction)
# ============================================================

final_fig <- plot_grid(
  track1 + theme(legend.box.margin = margin(0, 0, 0, 8)),
  track2 + theme(legend.box.margin = margin(0, 0, 0, 8)),
  ncol = 1,
  rel_heights = c(1.0, 1.35),
  align = "v",
  axis = "lr"
)

ggsave("Fig_chr1_CO_heatmap_and_density_SHARED_X.png",
       final_fig, width = 14, height = 9, units = "in", dpi = 450, bg = "white")

ggsave("Fig_chr1_CO_heatmap_and_density_SHARED_X.pdf",
       final_fig, width = 14, height = 9, units = "in",
       device = cairo_pdf, bg = "white")