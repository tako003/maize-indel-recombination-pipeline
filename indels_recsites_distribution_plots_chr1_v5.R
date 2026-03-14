#!/usr/bin/env Rscript
# ============================================================
# B73 v5 (maize) • chr1-only: Interval-of-interest distributions (1 Mb bins)
# Panels A–F (bars; same aesthetic as your original script):
#   A: Small indels (1–50 bp)   B: Medium indels   C: Large indels
#   D: Crossovers (CO)         E: MLH3 (union)    F: DSB hotspots (Spo11-oligo/DSB proxies)
#
# Adds:
#   (1) Panel titles include total interval counts (n = ...)
#   (2) Publication-grade main title + explicit panel titles
#
# Centromere annotation:
#   - dashed line = centromere midpoint
#   - grey shading = ±1 Mb pericentromeric window (as in your original script)
#
# Exports:
#   - PNG + PDF (same size; wide layout)
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(IRanges)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(grid)
})

# -------------------------------
# Theme (same look)
# -------------------------------
theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.major = element_line(colour = "grey90", linewidth = .3),
      panel.grid.minor = element_blank(),
      panel.border     = element_blank(),
      axis.line        = element_line(colour = "black"),
      axis.title       = element_text(face = "bold"),
      axis.text        = element_text(colour = "black"),
      plot.title       = element_text(face = "bold", hjust = .5, size = rel(1.15)),
      legend.title     = element_text(face = "bold"),
      legend.key       = element_blank(),
      legend.margin    = margin(0, 6, 0, 6),
      plot.margin      = margin(20, 12, 12, 12)
    )
}

# -------------------------------
# Files (v5)
# -------------------------------
file_chrs <- "B73_chr1-10_size_v5.bed"
file_cent <- "centromeres_v5.bed"

file_sml  <- "indels_1-50bp_all_v5_3col.bed"
file_med  <- "medium_indels_cleaned_v5.bed"
file_lrg  <- "large_indels_cleaned_v5.bed"

file_co   <- "co_2kb_up_down_merged_nam_v5.bed"
file_dsb  <- "dsb_2kb_up_down_scalediff_v5.bed"

file_mlh3_union <- "mlh3_2kb_up_down_merged_union_v5.bed"
file_mlh3_zygo  <- "mlh3_2kb_up_down_merged_zygo_v5.bed"
file_mlh3_pachy <- "mlh3_2kb_up_down_merged_pachy_v5.bed"
file_mlh3_diplo <- "mlh3_2kb_up_down_merged_diplo_v5.bed"

# -------------------------------
# Parameters
# -------------------------------
chr_pick <- "chr1"
bin_size <- 1e6
peri_pad <- 1e6

out_png  <- "Fig_B73v5_chr1_interval_distributions_1Mb.png"
out_pdf  <- sub("\\.png$", ".pdf", out_png)

# Publication-grade, explicit title
top_title <- paste0(
  "Maize (B73 v5) chr1: Genome-wide indels and recombination landmark intervals ",
  "summarized in 1 Mb bins"
)

# -------------------------------
# Palettes (keep indels; distinct colors for landmarks)
# -------------------------------
pal_size <- c(Small="#0d0887", Medium="#2c5abe", Large="#e31a1c")
pal_site <- c(CO="#1f78b4", MLH3="#33a02c", DSB="#ff7f00")

# -------------------------------
# Helpers
# -------------------------------
norm_chr <- function(x){
  x <- tolower(as.character(x))
  ifelse(grepl("^chr", x), x, paste0("chr", x))
}
drop_header_rows <- function(dt) dt[!grepl("^(#|track|browser)", dt[[1]]), ]

read_chrom_sizes <- function(path){
  dt <- fread(path, header = FALSE, sep = "\t", fill = TRUE,
              col.names = c("chr","start0","end")) |>
    drop_header_rows()
  dt[, chr := norm_chr(chr)]
  size <- as.integer(if (all(dt$start0 %in% c(0, NA))) dt$end else (dt$end - dt$start0))
  out  <- data.table(chrom = dt$chr, end = size)
  out  <- out[chrom %in% paste0("chr", 1:10) & !is.na(end) & end > 0]
  if (!nrow(out)) stop("No valid chromosome sizes in ", path)
  out[order(as.integer(gsub("^chr","", chrom)))]
}

bed3_to_gr <- function(path){
  dt <- fread(path, header = FALSE, sep = "\t",
              col.names = c("chrom","start0","end"), showProgress = FALSE) |>
    drop_header_rows()
  dt[, chrom := norm_chr(chrom)]
  start1 <- pmax(1L, as.integer(dt$start0) + 1L)  # BED 0->1
  end1   <- as.integer(dt$end)
  GRanges(dt$chrom, IRanges(start = start1, end = end1))
}

make_bins_chr1 <- function(chr_len, bin_size){
  bins <- tileGenome(setNames(chr_len, chr_pick), tilewidth = bin_size, cut.last.tile.in.chrom = TRUE)
  list(
    bins_gr = bins,
    bins_dt = data.table(
      Chr    = chr_pick,
      bin    = seq_along(bins),
      mid_mb = (start(bins) + end(bins)) / 2 / 1e6
    )
  )
}

bin_counts_chr1 <- function(feature_gr, bins_gr){
  gi <- feature_gr[seqnames(feature_gr) == chr_pick]
  as.integer(countOverlaps(bins_gr, gi))
}

fmt_n <- function(n) paste0("n = ", format(n, big.mark = ",", scientific = FALSE))

save_png_pdf <- function(filename_png, plot, width, height, dpi = 300, bg = "white") {
  ggsave(filename_png, plot, width = width, height = height, dpi = dpi, bg = bg)
  filename_pdf <- sub("\\.png$", ".pdf", filename_png, ignore.case = TRUE)
  tryCatch({
    ggsave(filename_pdf, plot, width = width, height = height, bg = bg, device = cairo_pdf)
  }, error = function(e) {
    message("❌ PDF save failed for ", filename_pdf, ": ", e$message)
  })
  message("✓ Wrote: ", filename_png, " and ", filename_pdf)
}

# -------------------------------
# Load genome sizes + chr1 length
# -------------------------------
chrom_df <- read_chrom_sizes(file_chrs)
chr_len  <- chrom_df[chrom == chr_pick, end][1]
if (is.na(chr_len)) stop(chr_pick, " not found in ", file_chrs)

# -------------------------------
# Centromere shading (chr1): dashed midpoint + ±1 Mb shading
# -------------------------------
plot_cent <- data.table(Chr=chr_pick, cent_mid_mb=numeric(),
                        peri_start_mb=numeric(), peri_end_mb=numeric())
if (file.exists(file_cent)) {
  cent_df <- fread(file_cent, header=FALSE, sep="\t",
                   col.names=c("chrom","start0","end"), showProgress=FALSE) |>
    drop_header_rows()
  cent_df[, chrom := norm_chr(chrom)]
  cent_df <- cent_df[chrom == chr_pick]
  if (nrow(cent_df)) {
    cent_mid_bp <- (cent_df$start0[1] + cent_df$end[1]) / 2
    plot_cent <- data.table(
      Chr=chr_pick,
      cent_mid_mb   = cent_mid_bp / 1e6,
      peri_start_mb = max(0, cent_mid_bp - peri_pad) / 1e6,
      peri_end_mb   = min(chr_len, cent_mid_bp + peri_pad) / 1e6
    )
  }
}

# -------------------------------
# Load GRanges (once) + keep chr1
# -------------------------------
keep_chr1 <- function(gr) keepSeqlevels(gr, chr_pick, pruning.mode="coarse")

gr_small <- keep_chr1(bed3_to_gr(file_sml))
gr_med   <- keep_chr1(bed3_to_gr(file_med))
gr_lrg   <- keep_chr1(bed3_to_gr(file_lrg))

gr_co    <- keep_chr1(bed3_to_gr(file_co))
gr_dsb   <- keep_chr1(bed3_to_gr(file_dsb))

# MLH3 union: union file or build from stages
if (file.exists(file_mlh3_union)) {
  gr_mlh3 <- keep_chr1(bed3_to_gr(file_mlh3_union))
} else {
  if (!file.exists(file_mlh3_zygo) || !file.exists(file_mlh3_pachy) || !file.exists(file_mlh3_diplo)) {
    stop("MLH3 union missing AND one or more stage files missing. Provide union or all stages.")
  }
  gr_zy <- keep_chr1(bed3_to_gr(file_mlh3_zygo))
  gr_pa <- keep_chr1(bed3_to_gr(file_mlh3_pachy))
  gr_di <- keep_chr1(bed3_to_gr(file_mlh3_diplo))
  gr_mlh3 <- reduce(c(gr_zy, gr_pa, gr_di))
  gr_mlh3 <- keep_chr1(gr_mlh3)
}

# -------------------------------
# Compute TOTAL interval counts (chr1 only) for titles
# -------------------------------
n_small <- length(gr_small)
n_med   <- length(gr_med)
n_lrg   <- length(gr_lrg)
n_co    <- length(gr_co)
n_mlh3  <- length(gr_mlh3)
n_dsb   <- length(gr_dsb)

# -------------------------------
# Build chr1 bins + binned counts (1 Mb bins)
# -------------------------------
bins_obj <- make_bins_chr1(chr_len, bin_size)
bins_gr  <- bins_obj$bins_gr
bins_dt  <- bins_obj$bins_dt

tbl_small  <- copy(bins_dt)[, `:=`(N = bin_counts_chr1(gr_small, bins_gr))]
tbl_medium <- copy(bins_dt)[, `:=`(N = bin_counts_chr1(gr_med,   bins_gr))]
tbl_large  <- copy(bins_dt)[, `:=`(N = bin_counts_chr1(gr_lrg,   bins_gr))]

tbl_co   <- copy(bins_dt)[, `:=`(N = bin_counts_chr1(gr_co,   bins_gr))]
tbl_mlh3 <- copy(bins_dt)[, `:=`(N = bin_counts_chr1(gr_mlh3, bins_gr))]
tbl_dsb  <- copy(bins_dt)[, `:=`(N = bin_counts_chr1(gr_dsb,  bins_gr))]

lab_per_bin <- paste0("count per ", format(bin_size/1e6, trim=TRUE), " Mb bin")
bar_w <- bin_size / 1e6
x_lim <- c(0, chr_len/1e6)

# -------------------------------
# Plotters (bars; same aesthetic; upgraded titles w/ n=...)
# -------------------------------
plot_indel_chr1 <- function(tbl, size_key, size_label, n_total){
  ggplot(tbl, aes(mid_mb, N)) +
    geom_rect(data=plot_cent, inherit.aes=FALSE,
              aes(xmin=peri_start_mb, xmax=peri_end_mb, ymin=-Inf, ymax=Inf),
              fill="grey85", colour=NA) +
    geom_col(width=bar_w, fill=pal_size[[size_key]],
             colour="black", linewidth=.15, alpha=.75) +
    geom_vline(data=plot_cent, inherit.aes=FALSE,
               aes(xintercept=cent_mid_mb), colour="black",
               linewidth=.4, linetype="dashed") +
    scale_x_continuous("Position on chr1 (Mb)", expand=c(0,0), limits=x_lim) +
    scale_y_continuous(paste0("Indel intervals • ", lab_per_bin),
                       breaks=pretty_breaks(6), labels=comma_format(), expand=c(0,0)) +
    ggtitle(paste0(size_label, " indels on chr1 (", fmt_n(n_total), ")")) +
    theme_pub() +
    theme(legend.position="none")
}

plot_site_chr1 <- function(tbl, site_label, n_total){
  ylab <- paste0(site_label, " intervals • ", lab_per_bin)
  ggplot(tbl, aes(mid_mb, N)) +
    geom_rect(data=plot_cent, inherit.aes=FALSE,
              aes(xmin=peri_start_mb, xmax=peri_end_mb, ymin=-Inf, ymax=Inf),
              fill="grey85", colour=NA) +
    geom_col(width=bar_w, fill=pal_site[[site_label]],
             colour="black", linewidth=.15, alpha=.75) +
    geom_vline(data=plot_cent, inherit.aes=FALSE,
               aes(xintercept=cent_mid_mb), colour="black",
               linewidth=.4, linetype="dashed") +
    scale_x_continuous("Position on chr1 (Mb)", expand=c(0,0), limits=x_lim) +
    scale_y_continuous(ylab,
                       breaks=pretty_breaks(6), labels=comma_format(), expand=c(0,0)) +
    ggtitle(paste0(site_label, " intervals on chr1 (", fmt_n(n_total), ")")) +
    theme_pub() +
    theme(legend.position="none")
}

# -------------------------------
# Build A–F
# -------------------------------
pA <- plot_indel_chr1(tbl_small,  "Small",  "Small indels (1–50 bp)", n_small)
pB <- plot_indel_chr1(tbl_medium, "Medium", "Medium indels",          n_med)
pC <- plot_indel_chr1(tbl_large,  "Large",  "Large indels",           n_lrg)

pD <- plot_site_chr1(tbl_co,   "CO",   n_co)
pE <- plot_site_chr1(tbl_mlh3, "MLH3", n_mlh3)
pF <- plot_site_chr1(tbl_dsb,  "DSB",  n_dsb)

composite <- (pA | pB | pC) /
  (pD | pE | pF) +
  plot_annotation(
    tag_levels = "A",
    title = top_title,
    theme = theme(
      plot.title = element_text(face="bold", hjust=0.5, size=20, margin=margin(b=10)),
      plot.tag   = element_text(face="bold", colour="black", size=22)
    )
  )

# -------------------------------
# Export (wide)
# -------------------------------
save_png_pdf(out_png, composite, width = 44, height = 10, dpi = 300, bg = "white")
cat("✓ Done\n")