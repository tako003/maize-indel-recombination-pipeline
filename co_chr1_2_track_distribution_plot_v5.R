#!/usr/bin/env Rscript
# ============================================================
# Script: Chr1 CO heatmap + CO density curve (shared x-axis)
# Output: Fig_chr1_CO_heatmap_and_density_SHARED_X.{png,pdf}
#
# Features:
#   - Genome-wide tiling -> CO counts + density
#   - Track 1: Chr1 heatmap strip (tile-based)
#   - Track 2: Chr1 smoothed density curve (colored by density; no dots)
#   - Centromere shaded + dashed boundaries (legend only)
#   - Genome-average CO density as horizontal line (legend: "Crossover Genome Average")
#   - Two RED vertical dashed lines at leftmost/rightmost intersections
#     between chr1 curve and genome-average (legend: "Genome avg intersections")
#   - NEW annotated region: outside those two intersection lines are shaded as
#     "Recombination active regions" (legend under "Annotated regions")
#
# Requirements (working dir):
#   - B73_chr1-10_size_v5.bed
#   - centromeres_v5.bed
#   - co_2kb_up_down_merged_nam_v5.bed
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IRanges)
  library(ggplot2)
  library(dplyr)
  library(scales)
  library(cowplot)
  library(mgcv)
  library(grDevices)
})

# -------------------------------
# 0) Inputs
# -------------------------------
genome_file <- "B73_chr1-10_size_v5.bed"             # chr, start0, end
cent_file   <- "centromeres_v5.bed"                 # chr, start0, end
co_path     <- "co_2kb_up_down_merged_nam_v5.bed"    # chr, start0, end

tile_width  <- 2.5e5
chr_pick    <- "chr1"

out_png <- "Fig_chr1_CO_heatmap_and_density_SHARED_X.png"
out_pdf <- "Fig_chr1_CO_heatmap_and_density_SHARED_X.pdf"

# -------------------------------
# 1) Helpers
# -------------------------------
norm_chr <- function(x) {
  x <- as.character(x)
  x <- gsub("^chr", "", x, ignore.case = TRUE)
  paste0("chr", x)
}

read_bed3_gr <- function(path, has_header = FALSE) {
  dt <- fread(path, header = has_header, sep = "\t", showProgress = FALSE)
  if (ncol(dt) < 3) stop("BED needs >=3 columns: ", path)
  dt <- dt[, 1:3]
  setnames(dt, c("chr", "start0", "end"))
  dt[, chr := norm_chr(chr)]
  GRanges(
    seqnames = dt$chr,
    ranges   = IRanges(start = as.integer(dt$start0) + 1L, end = as.integer(dt$end))
  )
}

# -------------------------------
# 2) Load genome + centromere + CO
# -------------------------------
genome_dt <- fread(genome_file, header = FALSE, sep = "\t", showProgress = FALSE)
genome_dt <- genome_dt[, 1:3]
setnames(genome_dt, c("chr", "start0", "end"))
genome_dt[, chr := norm_chr(chr)]
genome_dt <- genome_dt[chr %in% paste0("chr", 1:10)]

custom.genome <- data.frame(
  chr   = genome_dt$chr,
  start = 0,
  end   = genome_dt$end,
  stringsAsFactors = FALSE
)

seqlengths_vec <- setNames(custom.genome$end, custom.genome$chr)

cent_gr <- read_bed3_gr(cent_file)
cent_gr <- cent_gr[as.character(seqnames(cent_gr)) %in% names(seqlengths_vec)]
cent_gr <- keepSeqlevels(cent_gr, names(seqlengths_vec), pruning.mode = "coarse")

co_gr <- read_bed3_gr(co_path)
co_gr <- co_gr[as.character(seqnames(co_gr)) %in% names(seqlengths_vec)]
co_gr <- keepSeqlevels(co_gr, names(seqlengths_vec), pruning.mode = "coarse")

# -------------------------------
# 3) Tile genome + compute CO density
# -------------------------------
tiles <- tileGenome(
  seqlengths = seqlengths_vec,
  tilewidth  = tile_width,
  cut.last.tile.in.chrom = TRUE
)
tiles$co_count   <- countOverlaps(tiles, co_gr)
tiles$density_co <- tiles$co_count / tile_width

# Genome-wide average CO density (same units as density_co)
co_genome_avg <- mean(mcols(tiles)$density_co, na.rm = TRUE)

# -------------------------------
# 4) Chr1 data frame + centromere coords
# -------------------------------
tiles_chr1 <- tiles[as.character(seqnames(tiles)) == chr_pick]
df <- as.data.frame(tiles_chr1) %>%
  transmute(
    start_bp = start,
    end_bp   = end,
    mid_bp   = (start + end) / 2,
    mid_mb   = mid_bp / 1e6,
    dens     = mcols(tiles_chr1)$density_co
  ) %>%
  arrange(mid_mb)

if (nrow(df) == 0) stop("No tiles found for ", chr_pick, ". Check chromosome naming.")

chr_len_bp <- max(df$end_bp, na.rm = TRUE)
chr_len_mb <- chr_len_bp / 1e6

cent_chr1 <- cent_gr[as.character(seqnames(cent_gr)) == chr_pick]
if (length(cent_chr1) == 0) stop("No centromere intervals for ", chr_pick, " in centromeres_v5.bed.")

cent_start_bp <- min(start(cent_chr1))
cent_end_bp   <- max(end(cent_chr1))
cent_start_mb <- cent_start_bp / 1e6
cent_end_mb   <- cent_end_bp / 1e6
cent_mid_mb   <- (cent_start_mb + cent_end_mb) / 2

# -------------------------------
# 5) Fit smooth curve on chr1 + compute intersections with genome avg
# -------------------------------
df_line <- df %>% transmute(x = mid_mb, y = dens) %>% arrange(x)

# cap extreme spikes for stable fit (keeps wiggles without being dominated)
y_cap <- quantile(df_line$y, 0.995, na.rm = TRUE)
df_line$y_fit <- pmin(df_line$y, y_cap)

# moderately wiggly smooth (tune k if needed)
fit <- mgcv::gam(y_fit ~ s(x, k = 180), data = df_line, method = "REML")
pred_df <- data.frame(x = seq(0, chr_len_mb, length.out = 1600))
pred_df$y <- as.numeric(predict(fit, newdata = pred_df))

# intersections between pred_df$y and co_genome_avg
d <- pred_df$y - co_genome_avg
sgn <- sign(d)
chg <- which(sgn[-length(sgn)] * sgn[-1] <= 0)  # sign flip or exact hit

x_cross <- numeric(0)
if (length(chg) > 0) {
  for (i in chg) {
    x0 <- pred_df$x[i];   x1 <- pred_df$x[i + 1]
    y0 <- pred_df$y[i];   y1 <- pred_df$y[i + 1]
    if (!is.na(y0) && !is.na(y1) && (y1 != y0)) {
      x_star <- x0 + (co_genome_avg - y0) * (x1 - x0) / (y1 - y0)
      x_cross <- c(x_cross, x_star)
    } else if (!is.na(y0) && y0 == co_genome_avg) {
      x_cross <- c(x_cross, x0)
    }
  }
}
x_cross <- x_cross[is.finite(x_cross) & x_cross >= 0 & x_cross <= chr_len_mb]
x_cross <- sort(unique(round(x_cross, 4)))

x_lr <- NULL
if (length(x_cross) >= 1) x_lr <- sort(unique(c(min(x_cross), max(x_cross))))

cross_df <- if (!is.null(x_lr) && length(x_lr) > 0) {
  data.frame(
    x = x_lr,
    what = factor(
      "Genome avg intersections",
      levels = c("Centromere boundaries", "Genome avg intersections", "Crossover Genome Average")
    )
  )
} else {
  data.frame(
    x = numeric(0),
    what = factor(
      character(0),
      levels = c("Centromere boundaries", "Genome avg intersections", "Crossover Genome Average")
    )
  )
}

# NEW: recombination-active regions = outside the two intersection lines
# (only if intersections exist)
if (nrow(cross_df) > 0) {
  x_left  <- min(cross_df$x, na.rm = TRUE)
  x_right <- max(cross_df$x, na.rm = TRUE)
  
  active_df <- data.frame(
    xmin = c(0, x_right),
    xmax = c(x_left, chr_len_mb),
    band = factor(
      "Recombination active regions",
      levels = c("Recombination active regions", "Centromere")
    )
  )
} else {
  active_df <- data.frame(
    xmin = numeric(0),
    xmax = numeric(0),
    band = factor(
      character(0),
      levels = c("Recombination active regions", "Centromere")
    )
  )
}

# -------------------------------
# 6) Prep objects for plotting
# -------------------------------
# segments for colored function line
seg_df <- data.frame(
  x0 = pred_df$x[-nrow(pred_df)],
  x1 = pred_df$x[-1],
  y0 = pred_df$y[-nrow(pred_df)],
  y1 = pred_df$y[-1]
)
seg_df$y_mid <- (seg_df$y0 + seg_df$y1) / 2

region_df <- data.frame(
  xmin = cent_start_mb,
  xmax = cent_end_mb,
  band = factor("Centromere", levels = c("Recombination active regions", "Centromere"))
)

boundary_df <- data.frame(
  x = c(cent_start_mb, cent_end_mb),
  what = factor(
    "Centromere boundaries",
    levels = c("Centromere boundaries", "Genome avg intersections", "Crossover Genome Average")
  )
)

# -------------------------------
# 7) Track 1: Chr1 heatmap strip (tile-based)
# -------------------------------
df$hm <- log1p(df$dens)
lo <- quantile(df$hm, 0.01, na.rm = TRUE)
hi <- quantile(df$hm, 0.99, na.rm = TRUE)
df$hm_clamp <- pmin(pmax(df$hm, lo), hi)

track1 <- ggplot() +
  # Recombination-active regions shading (outside intersection lines)
  geom_rect(
    data = active_df,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    fill  = "grey80",
    alpha = 0.16,
    inherit.aes = FALSE
  ) +
  # centromere shading
  geom_rect(
    aes(xmin = cent_start_mb, xmax = cent_end_mb, ymin = -Inf, ymax = Inf),
    fill = "blue", alpha = 0.14
  ) +
  # heatmap strip
  geom_rect(
    data = df,
    aes(
      xmin = start_bp / 1e6, xmax = end_bp / 1e6,
      ymin = 0.42, ymax = 0.66,
      fill = hm_clamp
    ),
    color = NA
  ) +
  # genome-average intersection boundaries 
  geom_vline(
    data = cross_df,
    aes(xintercept = x),
    linetype = "dashed",
    linewidth = 0.85,
    color = "grey20"
  ) +
  annotate(
    "text", x = cent_mid_mb, y = 0.80, label = "Centromere",
    fontface = "bold", size = 5, color = "grey20"
  ) +
  # explicit legend: convert back to CO COUNTS per tile for labels
  scale_fill_gradientn(
    colours = c("#2c7bb6", "#abd9e9", "#ffffbf", "#fdae61", "#d7191c"),
    name    = paste0(
      "CO count per ", format(tile_width / 1e6, trim = TRUE), " Mb tile\n",
      "(labels are counts per tile)"
    ),
    labels  = function(z) {
      # z is log1p(density); convert to COUNT per tile:
      # density = exp(z)-1 ; count = density * tile_width
      cnt <- (exp(z) - 1) * tile_width
      format(round(cnt, 0), big.mark = ",", scientific = FALSE)
    }
  ) +
  scale_x_continuous(limits = c(0, chr_len_mb), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  labs(title = "Maize B73 RefGen v5 Chromosome 1 Crossover Heatmap", x = NULL, y = NULL) +
  theme_void(base_size = 14) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 22, margin = margin(b = 6)),
    legend.position = "right",
    legend.title    = element_text(face = "bold"),
    plot.margin     = margin(10, 18, 0, 12)
  )

# -------------------------------
# 8) Track 2: colored curve + genome avg + intersection lines + annotated regions
# -------------------------------
track2 <- ggplot() +
  # Recombination-active regions (outside intersections)
  geom_rect(
    data = active_df,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = band),
    alpha = 0.16
  ) +
  # Centromere region
  geom_rect(
    data = region_df,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = band),
    alpha = 0.22
  ) +
  # intersection vertical lines 
  geom_vline(
    data = cross_df,
    aes(xintercept = x, linetype = what),
    linewidth = 0.85, color = "grey20"
  ) +
  # genome average horizontal line
  geom_hline(
    aes(yintercept = co_genome_avg, linetype = "Crossover Genome Average"),
    linewidth = 0.85, color = "grey20"
  ) +
  # colored function (no dots)
  geom_segment(
    data = seg_df,
    aes(x = x0, xend = x1, y = y0, yend = y1, color = y_mid),
    linewidth = 1.35, lineend = "round"
  ) +
  scale_x_continuous(limits = c(0, chr_len_mb), expand = c(0, 0)) +
  scale_color_gradientn(
    colours = c("#2c7bb6", "#abd9e9", "#ffffbf", "#fdae61", "#d7191c"),
    name = paste0("CO density\n(per ", format(tile_width, scientific = TRUE), " bp tile)")
  ) +
  scale_fill_manual(
    values = c(
      "Recombination active regions" = "grey80",
      "Centromere" = "blue"
    ),
    name = "Annotated regions"
  ) +
  scale_linetype_manual(
    values = c(
      "Centromere boundaries"      = "dashed",
      "Genome avg intersections"   = "dashed",
      "Crossover Genome Average"   = "solid"
    ),
    name = "Reference lines"
  ) +
  labs(
    title = "Maize B73 RefGen v5 Chromosome 1 Crossover Distribution",
    x     = "Chr1 position (Mb)",
    y     = paste0("CO density per ", format(tile_width, scientific = TRUE), " bp tile")
  ) +
  theme_classic(base_size = 15) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 22),
    legend.position = "right",
    legend.box      = "vertical",
    legend.title    = element_text(face = "bold"),
    plot.margin     = margin(6, 18, 10, 12)
  ) +
  guides(
    fill     = guide_legend(order = 1, override.aes = list(alpha = 0.35)),
    linetype = guide_legend(order = 2),
    color    = guide_colorbar(order = 3)
  )

# -------------------------------
# 9) Stack + export (PNG + PDF)
# -------------------------------
final_fig <- plot_grid(
  track1,
  track2,
  ncol = 1,
  rel_heights = c(1.0, 1.35),
  align = "v",
  axis = "lr"
)

ggsave(out_png, final_fig, width = 14, height = 9, units = "in", dpi = 450, bg = "white")
ggsave(out_pdf, final_fig, width = 14, height = 9, units = "in", device = cairo_pdf, bg = "white")

cat("✓ Saved:\n  ", out_png, "\n  ", out_pdf, "\n", sep = "")