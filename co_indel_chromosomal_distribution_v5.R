#!/usr/bin/env Rscript
# ============================================================
# Script: chr1–10 CO + small-indel dual-axis density (B73 RefGen v5)
# Output: Fig_chr1-10_CO_and_smallIndel_dualDensity.{png,pdf}
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(IRanges)
  library(ggplot2)
  library(scales)
  library(mgcv)
  library(dplyr)
  library(ggnewscale)
})

# -------------------------------
# 0) Inputs
# -------------------------------
genome_file <- "B73_chr1-10_size_v5.bed"
cent_file   <- "centromeres_v5.bed"
co_path     <- "co_2kb_up_down_merged_nam_v5.bed"
sml_path    <- "indels_1-50bp_all_v5_3col.bed"

tile_width  <- 2.5e5
chrs_keep   <- paste0("chr", 1:10)

out_png <- "Fig_chr1-10_CO_and_smallIndel_dualDensity.png"
out_pdf <- "Fig_chr1-10_CO_and_smallIndel_dualDensity.pdf"

main_title <- "Maize B73 RefGen v5 (chr1–chr10): CO and small-indel (1–50 bp) density along chromosomes (dual axis)"

# -------------------------------
# 1) Helpers
# -------------------------------
norm_chr <- function(x) {
  x <- as.character(x)
  x <- gsub("^chr", "", x, ignore.case = TRUE)
  paste0("chr", x)
}
drop_header_rows <- function(dt) dt[!grepl("^(#|track|browser)", dt[[1]]), ]

read_bed3_gr <- function(path, has_header = FALSE) {
  dt <- fread(path, header = has_header, sep = "\t", showProgress = FALSE)
  dt <- drop_header_rows(dt)
  if (ncol(dt) < 3) stop("BED needs >=3 columns: ", path)
  dt <- dt[, 1:3]
  setnames(dt, c("chr", "start0", "end"))
  dt[, chr := norm_chr(chr)]
  GRanges(
    seqnames = dt$chr,
    ranges   = IRanges(start = as.integer(dt$start0) + 1L, end = as.integer(dt$end))
  )
}

# intersections of smooth curve with y_ref -> return left/right x (Mb)
get_lr_intersections <- function(pred_df, y_ref) {
  d <- pred_df$y - y_ref
  sgn <- sign(d)
  chg <- which(sgn[-length(sgn)] * sgn[-1] <= 0)
  
  x_cross <- numeric(0)
  if (length(chg) > 0) {
    for (i in chg) {
      x0 <- pred_df$x[i];   x1 <- pred_df$x[i + 1]
      y0 <- pred_df$y[i];   y1 <- pred_df$y[i + 1]
      if (is.finite(y0) && is.finite(y1) && (y1 != y0)) {
        x_star <- x0 + (y_ref - y0) * (x1 - x0) / (y1 - y0)
        x_cross <- c(x_cross, x_star)
      } else if (is.finite(y0) && y0 == y_ref) {
        x_cross <- c(x_cross, x0)
      }
    }
  }
  x_cross <- x_cross[is.finite(x_cross)]
  if (!length(x_cross)) return(NULL)
  x_cross <- sort(unique(round(x_cross, 4)))
  c(min(x_cross), max(x_cross))
}

# -------------------------------
# 2) Load genome + features
# -------------------------------
genome_dt <- fread(genome_file, header = FALSE, sep = "\t", showProgress = FALSE)
genome_dt <- drop_header_rows(genome_dt)
genome_dt <- genome_dt[, 1:3]
setnames(genome_dt, c("chr", "start0", "end"))
genome_dt[, chr := norm_chr(chr)]
genome_dt <- genome_dt[chr %in% chrs_keep]
if (nrow(genome_dt) == 0) stop("No chr1–10 found in ", genome_file)

seqlengths_vec <- setNames(genome_dt$end, genome_dt$chr)

cent_gr <- read_bed3_gr(cent_file)
cent_gr <- cent_gr[as.character(seqnames(cent_gr)) %in% names(seqlengths_vec)]
cent_gr <- keepSeqlevels(cent_gr, names(seqlengths_vec), pruning.mode = "coarse")

co_gr <- read_bed3_gr(co_path)
co_gr <- co_gr[as.character(seqnames(co_gr)) %in% names(seqlengths_vec)]
co_gr <- keepSeqlevels(co_gr, names(seqlengths_vec), pruning.mode = "coarse")

sml_gr <- read_bed3_gr(sml_path)
sml_gr <- sml_gr[as.character(seqnames(sml_gr)) %in% names(seqlengths_vec)]
sml_gr <- keepSeqlevels(sml_gr, names(seqlengths_vec), pruning.mode = "coarse")

# -------------------------------
# 3) Tile genome + compute densities
# -------------------------------
tiles <- tileGenome(
  seqlengths = seqlengths_vec,
  tilewidth  = tile_width,
  cut.last.tile.in.chrom = TRUE
)

tiles$co_count    <- countOverlaps(tiles, co_gr)
tiles$co_density  <- tiles$co_count / tile_width

tiles$sml_count   <- countOverlaps(tiles, sml_gr)
tiles$sml_density <- tiles$sml_count / tile_width

# genome-wide average CO density (reference horizontal line)
co_genome_avg <- mean(mcols(tiles)$co_density, na.rm = TRUE)

# -------------------------------
# 4) Build per-chrom smooth predictions (CO + small indel)
# -------------------------------
pred_list_co  <- list()
pred_list_sml <- list()

for (chr in chrs_keep) {
  tchr <- tiles[as.character(seqnames(tiles)) == chr]
  if (length(tchr) == 0) next
  
  df_chr <- data.frame(
    Chr    = chr,
    mid_mb = (start(tchr) + end(tchr)) / 2 / 1e6,
    co     = mcols(tchr)$co_density,
    sml    = mcols(tchr)$sml_density
  )
  df_chr <- df_chr[order(df_chr$mid_mb), ]
  chr_len_mb <- max(end(tchr)) / 1e6
  
  # CO smooth
  y_cap_co <- quantile(df_chr$co, 0.995, na.rm = TRUE)
  df_chr$co_fit <- pmin(df_chr$co, y_cap_co)
  fit_co <- mgcv::gam(co_fit ~ s(mid_mb, k = 180), data = df_chr, method = "REML")
  pred_co <- data.frame(Chr = chr, x = seq(0, chr_len_mb, length.out = 1600))
  pred_co$y <- as.numeric(predict(fit_co, newdata = data.frame(mid_mb = pred_co$x)))
  
  # small indel smooth
  y_cap_s <- quantile(df_chr$sml, 0.995, na.rm = TRUE)
  df_chr$sml_fit <- pmin(df_chr$sml, y_cap_s)
  fit_s <- mgcv::gam(sml_fit ~ s(mid_mb, k = 180), data = df_chr, method = "REML")
  pred_s <- data.frame(Chr = chr, x = seq(0, chr_len_mb, length.out = 1600))
  pred_s$y <- as.numeric(predict(fit_s, newdata = data.frame(mid_mb = pred_s$x)))
  
  pred_list_co[[chr]]  <- pred_co
  pred_list_sml[[chr]] <- pred_s
}

pred_co_all  <- rbindlist(pred_list_co)
pred_sml_all <- rbindlist(pred_list_sml)

# Global transform for dual-axis (shared across facets):
# Map small-indel density -> CO axis: y_on_co = a*y_sml + b
co_rng  <- range(pred_co_all$y, na.rm = TRUE)
sml_rng <- range(pred_sml_all$y, na.rm = TRUE)
if (!all(is.finite(c(co_rng, sml_rng))) || diff(sml_rng) == 0) {
  stop("Bad ranges for scaling. Check whether small indel density is all-zero or missing.")
}
a <- diff(co_rng) / diff(sml_rng)
b <- co_rng[1] - a * sml_rng[1]
pred_sml_all$y_on_co <- a * pred_sml_all$y + b

# Segments for CO (colored by CO density)
seg_co <- pred_co_all %>%
  group_by(Chr) %>%
  arrange(x) %>%
  mutate(
    x0 = x, x1 = lead(x),
    y0 = y, y1 = lead(y),
    y_mid = (y + lead(y))/2
  ) %>%
  filter(!is.na(x1)) %>%
  ungroup() %>%
  select(Chr, x0, x1, y0, y1, y_mid)

# Segments for small indels (colored by small-indel density; plotted on CO axis)
seg_sml <- pred_sml_all %>%
  group_by(Chr) %>%
  arrange(x) %>%
  mutate(
    x0 = x, x1 = lead(x),
    y0 = y_on_co, y1 = lead(y_on_co),
    sml_mid = (y + lead(y))/2
  ) %>%
  filter(!is.na(x1)) %>%
  ungroup() %>%
  select(Chr, x0, x1, y0, y1, sml_mid)

# -------------------------------
# 5) Annotated regions (centromere + active regions)
# -------------------------------
# Centromere rectangles (per chr)
cent_df <- as.data.frame(cent_gr)
cent_df$Chr <- as.character(cent_df$seqnames)

cent_plot <- cent_df %>%
  filter(Chr %in% chrs_keep) %>%
  group_by(Chr) %>%
  summarise(
    xmin = min(start)/1e6,
    xmax = max(end)/1e6,
    .groups = "drop"
  )

# Per-chr intersection lines + active regions outside intersections
cross_lines <- list()
active_regs <- list()

for (chr in chrs_keep) {
  pc <- pred_list_co[[chr]]
  if (is.null(pc) || nrow(pc) < 2) next
  
  lr <- get_lr_intersections(pc, co_genome_avg)
  if (is.null(lr)) next
  
  x_left  <- lr[1]
  x_right <- lr[2]
  
  cross_lines[[chr]] <- data.frame(
    Chr = chr,
    x = c(x_left, x_right),
    what = factor("Genome avg intersections",
                  levels = c("Genome avg intersections", "Crossover Genome Average"))
  )
  
  chr_len_mb <- max(pc$x, na.rm = TRUE)
  active_regs[[chr]] <- data.frame(
    Chr  = chr,
    xmin = c(0, x_right),
    xmax = c(x_left, chr_len_mb),
    band = factor("Recombination active regions",
                  levels = c("Recombination active regions", "Centromere"))
  )
}

cross_df  <- rbindlist(cross_lines, fill = TRUE)

# Turn centromere into same “band” table for a fill legend
cent_band <- cent_plot %>%
  transmute(
    Chr = Chr,
    xmin = xmin,
    xmax = xmax,
    band = factor("Centromere",
                  levels = c("Recombination active regions", "Centromere"))
  )

active_df <- rbindlist(active_regs, fill = TRUE)

region_bands <- rbindlist(list(active_df, cent_band), fill = TRUE)

# Reference lines data (for linetype legend)
ref_hline <- data.frame(
  y = co_genome_avg,
  what = factor("Crossover Genome Average",
                levels = c("Genome avg intersections", "Crossover Genome Average"))
)

# --- FORCE facet order chr1 -> chr10 (top-to-bottom) ---
chr_levels <- paste0("chr", 1:10)

seg_co$Chr       <- factor(seg_co$Chr, levels = chr_levels)
seg_sml$Chr      <- factor(seg_sml$Chr, levels = chr_levels)
region_bands$Chr <- factor(region_bands$Chr, levels = chr_levels)
cross_df$Chr     <- factor(cross_df$Chr, levels = chr_levels)

# -------------------------------
# 6) Plot 
# -------------------------------
p <- ggplot() +
  # Annotated regions (legend via fill)
  geom_rect(
    data = region_bands,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = band),
    inherit.aes = FALSE,
    alpha = 0.18
  ) +
  # Reference lines (legend via linetype)
  geom_vline(
    data = cross_df,
    aes(xintercept = x, linetype = what),
    linewidth = 0.85,
    color = "red"
  ) +
  geom_hline(
    data = ref_hline,
    aes(yintercept = y, linetype = what),
    linewidth = 0.85,
    color = "grey20"
  ) +
  # CO curve colorbar (1)
  geom_segment(
    data = seg_co,
    aes(x = x0, xend = x1, y = y0, yend = y1, color = y_mid),
    linewidth = 1.35,
    lineend = "round"
  ) +
  scale_color_gradientn(
    colours = c("#2c7bb6", "#abd9e9", "#ffffbf", "#fdae61", "#d7191c"),
    name = paste0("CO density\n(per ", format(tile_width, scientific = TRUE), " bp tile)")
  ) +
  ggnewscale::new_scale_color() +
  # small indel curve colorbar (2)
  geom_segment(
    data = seg_sml,
    aes(x = x0, xend = x1, y = y0, yend = y1, color = sml_mid),
    linewidth = 1.35,
    lineend = "round",
    alpha = 0.95
  ) +
  scale_color_gradientn(
    colours = c("#0d0887", "#6a00a8", "#b12a90", "#e16462", "#fca636"),
    name = paste0("Small-indel density (1–50 bp)\n(per ", format(tile_width, scientific = TRUE), " bp tile)")
  ) +
  # Facets + axes
  facet_wrap(~Chr, ncol = 1, scales = "free_x", strip.position = "left") +
  scale_x_continuous("Position (Mb)", expand = c(0, 0)) +
  scale_y_continuous(
    name = paste0("CO density (per ", format(tile_width, scientific = TRUE), " bp tile)"),
    sec.axis = sec_axis(~ (. - b) / a,
                        name = paste0("Small-indel density (per ", format(tile_width, scientific = TRUE), " bp tile)"))
  ) +
  # legends for regions and reference lines
  scale_fill_manual(
    values = c(
      "Recombination active regions" = "grey80",
      "Centromere" = "grey55"
    ),
    name = "Annotated regions"
  ) +
  scale_linetype_manual(
    values = c(
      "Genome avg intersections" = "dashed",
      "Crossover Genome Average" = "solid"
    ),
    name = "Reference lines"
  ) +
  ggtitle(main_title) +
  theme_classic(base_size = 15) +
  theme(
    plot.title       = element_text(face = "bold", hjust = 0.5, size = 18, margin = margin(b = 10)),
    strip.background = element_blank(),
    strip.placement  = "outside",
    strip.text.y     = element_text(face = "bold", angle = 0),
    legend.position  = "right",
    legend.box       = "vertical",
    legend.title     = element_text(face = "bold"),
    plot.margin      = margin(8, 16, 8, 10)
  ) +
  guides(
    fill     = guide_legend(order = 1, override.aes = list(alpha = 0.35)),
    linetype = guide_legend(order = 2),
    color    = guide_colorbar(order = 3)  # both colorbars appear; ggnewscale preserves both
  )

# -------------------------------
# 7) Export
# -------------------------------
ggsave(out_png, p, width = 14, height = 18, units = "in", dpi = 450, bg = "white")
ggsave(out_pdf, p, width = 14, height = 18, units = "in", device = cairo_pdf, bg = "white")

cat("✓ Saved:\n  ", out_png, "\n  ", out_pdf, "\n", sep = "")


# ============================================================
# EXTRA ANALYSIS (MERGED):
# 1) % of small indels (1–50 bp) in recombination-active regions per chromosome (barplot)
# 2) % of CO intervals overlapping ≥1 small indel (donut chart)
# Outputs (PNG + PDF): Fig_chr1-10_activeIndelPct_and_COhostingIndel_donut.{png,pdf}
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(data.table)
  library(GenomicRanges)
  library(IRanges)
})

# -------------------------------
# 1) Build active regions GRanges from active_df (Mb -> bp)
# -------------------------------
active_gr_list <- lapply(chrs_keep, function(chr) {
  ad <- active_df[active_df$Chr == chr, , drop = FALSE]
  if (nrow(ad) == 0) return(NULL)
  
  chr_len_bp <- seqlengths_vec[[chr]]
  start_bp <- pmax(1L, floor(ad$xmin * 1e6) + 1L)
  end_bp   <- pmin(as.integer(chr_len_bp), ceiling(ad$xmax * 1e6))
  
  ok <- is.finite(start_bp) & is.finite(end_bp) & (end_bp >= start_bp)
  if (!any(ok)) return(NULL)
  
  GRanges(seqnames = chr, ranges = IRanges(start = start_bp[ok], end = end_bp[ok]))
})

active_gr <- suppressWarnings(reduce(do.call(c, active_gr_list)))
if (length(active_gr) == 0) {
  warning("No recombination-active regions were defined; check cross_df/active_df.")
}

# -------------------------------
# 2) % of small indels inside active regions, per chromosome
# -------------------------------
pct_tbl <- rbindlist(lapply(chrs_keep, function(chr) {
  sml_chr <- sml_gr[as.character(seqnames(sml_gr)) == chr]
  n_total <- length(sml_chr)
  
  if (n_total == 0) {
    return(data.table(Chr = chr, n_total = 0L, n_in_active = 0L, pct_in_active = NA_real_))
  }
  
  act_chr <- active_gr[as.character(seqnames(active_gr)) == chr]
  if (length(act_chr) == 0) {
    return(data.table(Chr = chr, n_total = n_total, n_in_active = 0L, pct_in_active = 0))
  }
  
  hit <- overlapsAny(sml_chr, act_chr)
  n_in <- sum(hit, na.rm = TRUE)
  
  data.table(
    Chr = chr,
    n_total = n_total,
    n_in_active = n_in,
    pct_in_active = 100 * n_in / n_total
  )
}), fill = TRUE)

pct_tbl$Chr <- factor(pct_tbl$Chr, levels = chrs_keep)

# For plotting: if pct is NA (no indels), plot 0 but keep label as "NA"
pct_tbl$pct_plot <- ifelse(is.na(pct_tbl$pct_in_active), 0, pct_tbl$pct_in_active)
pct_tbl$lab_pct  <- ifelse(is.na(pct_tbl$pct_in_active), "NA",
                           sprintf("%.1f%%", pct_tbl$pct_in_active))
pct_tbl$lab_n    <- ifelse(pct_tbl$n_total == 0, "n=0",
                           paste0("n=", format(pct_tbl$n_total, big.mark=",")))

# Barplot (colored by %)
p_bar <- ggplot(pct_tbl, aes(x = Chr, y = pct_plot, fill = pct_plot)) +
  geom_col(colour = "black", linewidth = 0.25, width = 0.85, alpha = 0.95) +
  scale_fill_gradient(low = "#b3cde3", high = "#005b96",
                      name = "Indels in\nactive regions (%)",
                      breaks = pretty_breaks(5)) +
  geom_text(aes(label = lab_pct), vjust = -0.55, size = 3.6, fontface = "bold") +
  geom_text(aes(label = lab_n),  vjust =  1.35, size = 3.2, colour = "black") +
  scale_y_continuous(
    "Small indels (1–50 bp) in recombination-active regions (%)",
    limits = c(0, 105), breaks = pretty_breaks(6), expand = expansion(mult = c(0, 0.02))
  ) +
  labs(title = "Small indels enriched in recombination-active regions") +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0, size = 14),
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    legend.position = "right"
  )

# -------------------------------
# 3) % of CO intervals overlapping ≥1 small indel (donut)
# -------------------------------
co_use  <- co_gr[as.character(seqnames(co_gr)) %in% chrs_keep]
sml_use <- sml_gr[as.character(seqnames(sml_gr)) %in% chrs_keep]

n_co_total <- length(co_use)
if (n_co_total == 0) stop("No CO intervals found after filtering to chr1–10.")

co_has_indel <- overlapsAny(co_use, sml_use)
n_yes <- sum(co_has_indel, na.rm = TRUE)
n_no  <- n_co_total - n_yes

pie_df <- data.frame(
  Category = c("CO intervals w/ ≥1 small indel", "CO intervals w/ 0 small indels"),
  N = c(n_yes, n_no)
)
pie_df$Pct <- 100 * pie_df$N / sum(pie_df$N)
pie_df$Label <- paste0("n=", format(pie_df$N, big.mark=","), "\n", sprintf("%.1f%%", pie_df$Pct))

# Donut chart (using x + xlim to create the hole)
pie_df$x <- 2

p_donut <- ggplot(pie_df, aes(x = x, y = N, fill = Category)) +
  geom_col(width = 1, colour = "black", linewidth = 0.25) +
  coord_polar(theta = "y") +
  xlim(0.6, 2.6) +
  geom_text(aes(label = Label), position = position_stack(vjust = 0.5),
            size = 3.8, fontface = "bold") +
  scale_fill_manual(
    values = c("CO intervals w/ ≥1 small indel" = "#2ca25f",
               "CO intervals w/ 0 small indels" = "#bdbdbd"),
    name = NULL
  ) +
  labs(
    title = "Crossover intervals often overlap small indels",
    subtitle = paste0("chr1–10 total CO intervals: n=", format(n_co_total, big.mark=","))
  ) +
  theme_void(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0, size = 14),
    plot.subtitle = element_text(hjust = 0, size = 11),
    legend.position = "right"
  )

# -------------------------------
# 4) Combine + export
# -------------------------------
combined_title <- "Maize B73 RefGen v5 (chr1–10): indels vs recombination-active regions"

p_combo <- (p_bar / p_donut) +
  plot_annotation(
    title = combined_title,
    theme = theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 16, margin = margin(b = 10)))
  ) +
  plot_layout(heights = c(1.25, 1.0))

# a bit taller now since it's stacked
ggsave(out2_png, p_combo, width = 12.5, height = 11.5, units = "in", dpi = 450, bg = "white")
ggsave(out2_pdf, p_combo, width = 12.5, height = 11.5, units = "in", device = cairo_pdf, bg = "white")

out2_png <- "Fig_chr1-10_activeIndelPct_and_COhostingIndel_donut.png"
out2_pdf <- "Fig_chr1-10_activeIndelPct_and_COhostingIndel_donut.pdf"


message("✓ Wrote: ", out2_png, " and ", out2_pdf)
message(sprintf("CO intervals overlapping ≥1 small indel: %s / %s (%.2f%%)",
                format(n_yes, big.mark=","), format(n_co_total, big.mark=","),
                100 * n_yes / n_co_total))