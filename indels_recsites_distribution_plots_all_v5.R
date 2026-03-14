#!/usr/bin/env Rscript
# v5 Indel (A–C) and Recombination (D–F) Distributions on chr1–10 (1 Mb bins)
# Main: CO, MLH3 (union), DSB panels colored by which indel class hosts sites
# Supp: MLH3 stage distribution (Zygo/Pachy/Diplo) as a separate figure

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

# --- Theme (unchanged aesthetic) ---
theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.major = element_line(colour = "grey90", linewidth = .3),
      panel.grid.minor = element_blank(),
      panel.border     = element_blank(),
      axis.line        = element_line(colour = "black"),
      axis.title       = element_text(face = "bold"),
      axis.text        = element_text(colour = "black"),
      plot.title       = element_text(face = "bold", hjust = .5, size = rel(1.2)),
      legend.title     = element_text(face = "bold"),
      legend.key       = element_blank(),
      legend.margin    = margin(0, 6, 0, 6),
      plot.margin      = margin(20, 12, 12, 12)
    )
}

# --- Files (v5) ---
file_chrs <- "B73_chr1-10_size_v5.bed"
file_cent <- "centromeres_v5.bed"

file_sml  <- "indels_1-50bp_all_v5_3col.bed"
file_med  <- "medium_indels_cleaned_v5.bed"
file_lrg  <- "large_indels_cleaned_v5.bed"

file_co   <- "co_2kb_up_down_merged_nam_v5.bed"
file_dsb  <- "dsb_2kb_up_down_scalediff_v5.bed"      # POS set

# MLH3: union (if available) + stages for supplement
file_mlh3_union <- "mlh3_2kb_up_down_merged_union_v5.bed"  # if missing, we’ll build from stages
file_mlh3_zygo  <- "mlh3_2kb_up_down_merged_zygo_v5.bed"
file_mlh3_pachy <- "mlh3_2kb_up_down_merged_pachy_v5.bed"
file_mlh3_diplo <- "mlh3_2kb_up_down_merged_diplo_v5.bed"

bin_size <- 1e6
peri_pad <- 1e6

# --- Palettes (keep your look) ---
pal_indel <- c(None="#febd2a", Small="#0d0887", Medium="#2c5abe", Large="#6fa8e4", Mixed="#e31a1c")
pal_size  <- c(Small="#0d0887", Medium="#2c5abe", Large="#e31a1c")
pal_mlh3_stage <- c(Zygotene="#1b9e77", Pachytene="#d95f02", Diplotene="#7570b3")

# --- Helpers ---------------------------------------------------------------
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
  if (!nrow(out)) stop("No valid chromosome sizes")
  out[order(as.integer(gsub("^chr","", chrom)))]
}

bed3_to_gr <- function(path){
  dt <- fread(path, header = FALSE, sep = "\t",
              col.names = c("chrom","start0","end"), showProgress = FALSE) |>
    drop_header_rows()
  dt[, chrom := norm_chr(chrom)]
  start1 <- pmax(1L, as.integer(dt$start0) + 1L)  # BED 0→1
  end1   <- as.integer(dt$end)
  GRanges(dt$chrom, IRanges(start = start1, end = end1))
}

make_bins_grid <- function(chrom_df, bin_size){
  res <- vector("list", 10L); names(res) <- paste0("chr", 1:10)
  for (chr in names(res)){
    L <- chrom_df[chrom == chr, end][1]; if (is.na(L)) next
    bins <- tileGenome(setNames(L, chr), tilewidth = bin_size, cut.last.tile.in.chrom = TRUE)
    res[[chr]] <- data.table(
      Chr    = chr,
      bin    = seq_along(bins),
      mid_mb = (start(bins) + end(bins)) / 2 / 1e6
    )
  }
  rbindlist(res, use.names = TRUE, fill = TRUE)
}

fill_bins_indel <- function(tbl, bins_grid){
  merge(bins_grid[, .(Chr, bin, mid_mb)],
        tbl[, .(Chr, bin, mid_mb, N, Size)],
        by = c("Chr","bin","mid_mb"), all.x = TRUE, sort = FALSE)[
          , N := fifelse(is.na(N), 0L, N)][]
}

fill_bins_site <- function(tbl, bins_grid, class_levels){
  chrs <- unique(bins_grid$Chr)
  skel <- rbindlist(lapply(chrs, function(ch){
    CJ(Chr = ch,
       bin = bins_grid[Chr == ch, unique(bin)],
       Class = factor(class_levels, levels = class_levels),
       unique = TRUE)
  }))
  skel <- merge(skel, bins_grid[, .(Chr, bin, mid_mb)],
                by = c("Chr","bin"), all.x = TRUE, sort = FALSE)
  out  <- merge(skel,
                tbl[, .(Chr, bin, mid_mb, Class, N, Site)],
                by = c("Chr","bin","mid_mb","Class"),
                all.x = TRUE, sort = FALSE)[
                  , N := fifelse(is.na(N), 0L, N)][]
  if (!"Site" %in% names(out) || all(is.na(out$Site))) out[, Site := tbl$Site[1L]]
  out[]
}

bin_indel <- function(indel_gr, size_label, chrom_df){
  res <- vector("list", 10L); names(res) <- paste0("chr", 1:10)
  for (chr in names(res)){
    L <- chrom_df[chrom == chr, end][1]; if (is.na(L)) next
    bins <- tileGenome(setNames(L, chr), tilewidth = bin_size, cut.last.tile.in.chrom = TRUE)
    gi <- indel_gr[seqnames(indel_gr) == chr]
    N  <- as.integer(countOverlaps(bins, gi))
    res[[chr]] <- data.table(
      bin    = seq_along(bins),
      N      = N,
      Chr    = chr,
      mid_mb = (start(bins) + end(bins)) / 2 / 1e6,
      Size   = size_label
    )
  }
  rbindlist(res, use.names = TRUE, fill = TRUE)
}

# classify each site window by which indel size(s) it overlaps
classify_and_bin <- function(site_gr, site_label, gr_small, gr_med, gr_lrg, chrom_df){
  ovS <- overlapsAny(site_gr, gr_small)
  ovM <- overlapsAny(site_gr, gr_med)
  ovL <- overlapsAny(site_gr, gr_lrg)
  n   <- ovS + ovM + ovL
  cls <- ifelse(n == 0, "None",
                ifelse(n == 1, ifelse(ovS, "Small", ifelse(ovM, "Medium", "Large")),
                       "Mixed"))
  mcols(site_gr)$Class <- factor(cls, levels = names(pal_indel))
  
  res <- vector("list", 10L); names(res) <- paste0("chr", 1:10)
  for (chr in names(res)){
    L <- chrom_df[chrom == chr, end][1]; if (is.na(L)) next
    bins <- tileGenome(setNames(L, chr), tilewidth = bin_size, cut.last.tile.in.chrom = TRUE)
    idx  <- seqnames(site_gr) == chr
    counts_list <- lapply(levels(mcols(site_gr)$Class), function(k){
      gk <- site_gr[idx][mcols(site_gr[idx])$Class == k]
      data.table(bin = seq_along(bins), Class = k,
                 N = as.integer(countOverlaps(bins, gk)))
    })
    chr_tbl <- rbindlist(counts_list, use.names = TRUE)
    chr_tbl[, `:=`(
      Chr    = chr,
      mid_mb = (start(bins)[bin] + end(bins)[bin]) / 2 / 1e6,
      Site   = site_label
    )]
    res[[chr]] <- chr_tbl
  }
  rbindlist(res, use.names = TRUE, fill = TRUE)
}

# MLH3 stage distribution (supplement)
bin_mlh3_stages <- function(stage_gr_list, chrom_df){
  stage_levels <- names(stage_gr_list)
  res_all <- vector("list", length(stage_levels)); names(res_all) <- stage_levels
  for (st in stage_levels){
    gr <- stage_gr_list[[st]]
    per_chr <- vector("list", 10L); names(per_chr) <- paste0("chr", 1:10)
    for (chr in names(per_chr)){
      L <- chrom_df[chrom == chr, end][1]; if (is.na(L)) next
      bins <- tileGenome(setNames(L, chr), tilewidth = bin_size, cut.last.tile.in.chrom = TRUE)
      gi <- gr[seqnames(gr) == chr]
      N  <- as.integer(countOverlaps(bins, gi))
      per_chr[[chr]] <- data.table(
        bin    = seq_along(bins),
        N      = N,
        Chr    = chr,
        mid_mb = (start(bins) + end(bins)) / 2 / 1e6,
        Stage  = st
      )
    }
    res_all[[st]] <- rbindlist(per_chr, use.names = TRUE, fill = TRUE)
  }
  out <- rbindlist(res_all, idcol = FALSE, use.names = TRUE, fill = TRUE)
  out[, Stage := factor(Stage, levels = names(pal_mlh3_stage))]
  out[]
}
fill_bins_mlh3_stage <- function(tbl, bins_grid, stage_levels){
  chrs <- unique(bins_grid$Chr)
  skel <- rbindlist(lapply(chrs, function(ch){
    CJ(Chr = ch,
       bin = bins_grid[Chr == ch, unique(bin)],
       Stage = factor(stage_levels, levels = stage_levels),
       unique = TRUE)
  }))
  skel <- merge(skel, bins_grid[, .(Chr, bin, mid_mb)],
                by = c("Chr","bin"), all.x = TRUE, sort = FALSE)
  out  <- merge(skel,
                tbl[, .(Chr, bin, mid_mb, Stage, N)],
                by = c("Chr","bin","mid_mb","Stage"),
                all.x = TRUE, sort = FALSE)[
                  , N := fifelse(is.na(N), 0L, N)][]
  out[]
}

# --- Save PNG + PDF together (same plot, same size) --------------------------
save_png_pdf <- function(filename_png, plot, width, height, dpi = 300, bg = "white") {
  # PNG
  ggsave(filename_png, plot, width = width, height = height, dpi = dpi, bg = bg)
  
  # PDF (same basename)
  filename_pdf <- sub("\\.png$", ".pdf", filename_png, ignore.case = TRUE)
  if (identical(filename_pdf, filename_png)) {
    filename_pdf <- paste0(filename_png, ".pdf")
  }
  
  tryCatch({
    ggsave(filename_pdf, plot, width = width, height = height, bg = bg)
  }, error = function(e) {
    message("❌ PDF save failed for ", filename_pdf, ": ", e$message)
  })
  
  message("✓ Wrote: ", filename_png, " and ", filename_pdf)
}

# --- Load inputs & skeleton ---
chrom_df <- read_chrom_sizes(file_chrs)

if(file.exists(file_cent)){
  cent_df <- fread(file_cent, header=FALSE, sep="\t", col.names=c("chrom","start0","end"))
  cent_df[, chrom:=norm_chr(chrom)][, .(chrom,start0,end)]
  cent_df <- cent_df[chrom %in% paste0("chr",1:10)]
  cent_df[, `:=`(cent_mid_mb=(start0+end)/2/1e6,
                 peri_start_mb=pmax((start0+end)/2 - peri_pad, 0)/1e6,
                 peri_end_mb=((start0+end)/2 + peri_pad)/1e6)]
  plot_cent <- cent_df[, .(Chr=chrom, cent_mid_mb, peri_start_mb, peri_end_mb)]
} else {
  plot_cent <- data.table(Chr=character(), cent_mid_mb=numeric(),
                          peri_start_mb=numeric(), peri_end_mb=numeric())
}

keep_chrs <- chrom_df$chrom

gr_small <- keepSeqlevels(bed3_to_gr(file_sml),  intersect(seqlevels(bed3_to_gr(file_sml)),  keep_chrs), pruning.mode="coarse")
gr_med   <- keepSeqlevels(bed3_to_gr(file_med),  intersect(seqlevels(bed3_to_gr(file_med)),  keep_chrs), pruning.mode="coarse")
gr_lrg   <- keepSeqlevels(bed3_to_gr(file_lrg),  intersect(seqlevels(bed3_to_gr(file_lrg)),  keep_chrs), pruning.mode="coarse")

gr_co    <- keepSeqlevels(bed3_to_gr(file_co),   intersect(seqlevels(bed3_to_gr(file_co)),   keep_chrs), pruning.mode="coarse")
gr_dsb   <- keepSeqlevels(bed3_to_gr(file_dsb),  intersect(seqlevels(bed3_to_gr(file_dsb)),  keep_chrs), pruning.mode="coarse")

# MLH3 union: use file if present; else union of stages
if (file.exists(file_mlh3_union)) {
  gr_mlh3_union <- keepSeqlevels(bed3_to_gr(file_mlh3_union),
                                 intersect(seqlevels(bed3_to_gr(file_mlh3_union)), keep_chrs),
                                 pruning.mode="coarse")
} else {
  gr_zy  <- keepSeqlevels(bed3_to_gr(file_mlh3_zygo),  keep_chrs, pruning.mode="coarse")
  gr_pa  <- keepSeqlevels(bed3_to_gr(file_mlh3_pachy), keep_chrs, pruning.mode="coarse")
  gr_di  <- keepSeqlevels(bed3_to_gr(file_mlh3_diplo), keep_chrs, pruning.mode="coarse")
  gr_mlh3_union <- reduce(c(gr_zy, gr_pa, gr_di))
}

# MLH3 stages for supplement
gr_mlh3_zygo  <- keepSeqlevels(bed3_to_gr(file_mlh3_zygo),  intersect(seqlevels(bed3_to_gr(file_mlh3_zygo)),  keep_chrs), pruning.mode="coarse")
gr_mlh3_pachy <- keepSeqlevels(bed3_to_gr(file_mlh3_pachy), intersect(seqlevels(bed3_to_gr(file_mlh3_pachy)), keep_chrs), pruning.mode="coarse")
gr_mlh3_diplo <- keepSeqlevels(bed3_to_gr(file_mlh3_diplo), intersect(seqlevels(bed3_to_gr(file_mlh3_diplo)), keep_chrs), pruning.mode="coarse")

bins_grid <- make_bins_grid(chrom_df, bin_size)

# --- Binned tables (Indels) ---
tbl_small  <- fill_bins_indel(bin_indel(gr_small,"Small",chrom_df),  bins_grid)
tbl_medium <- fill_bins_indel(bin_indel(gr_med,  "Medium",chrom_df), bins_grid)
tbl_large  <- fill_bins_indel(bin_indel(gr_lrg,  "Large",chrom_df),  bins_grid)

# --- Recomb panels (by indel-hosting class) ---
lvl_classes <- names(pal_indel)
tbl_co   <- fill_bins_site(classify_and_bin(gr_co,           "CO",   gr_small, gr_med, gr_lrg, chrom_df), bins_grid, lvl_classes)
tbl_mlh3 <- fill_bins_site(classify_and_bin(gr_mlh3_union,   "MLH3", gr_small, gr_med, gr_lrg, chrom_df), bins_grid, lvl_classes)
tbl_dsb  <- fill_bins_site(classify_and_bin(gr_dsb,          "DSB",  gr_small, gr_med, gr_lrg, chrom_df), bins_grid, lvl_classes)

# --- Plot helpers ---
lab_per_bin <- paste0("count per ", format(bin_size/1e6, trim=TRUE), " Mb bin")

plot_indel <- function(tbl, size_label){
  ggplot(tbl, aes(mid_mb, N)) +
    geom_rect(data=plot_cent, inherit.aes=FALSE,
              aes(xmin=peri_start_mb, xmax=peri_end_mb, ymin=-Inf, ymax=Inf),
              fill="grey85", colour=NA) +
    geom_col(width=bin_size/1e6, fill=pal_size[[size_label]],
             colour="black", size=.15, alpha=.75) +
    geom_vline(data=plot_cent, inherit.aes=FALSE,
               aes(xintercept=cent_mid_mb), colour="black",
               linewidth=.4, linetype="dashed") +
    facet_wrap(~ Chr, ncol=1, scales="free_x", strip.position="left") +
    scale_x_continuous("Position (Mb)", expand=c(0,0)) +
    scale_y_continuous(paste0(size_label, " InDel ", lab_per_bin),
                       breaks=pretty_breaks(6), labels=comma_format(), expand=c(0,0)) +
    ggtitle(paste0(size_label, " InDels (1-Mb bins) with centromere (dashed) and ±1 Mb pericentromere shading")) +
    theme_pub() +
    theme(strip.text.y = element_text(angle=0, face="bold"),
          legend.position = "none")
}

# CO / MLH3 / DSB by indel-hosting class
plot_site <- function(tbl, site_label, show_legend = FALSE){
  legend_labels <- setNames(
    c(
      paste0("No InDel in ", site_label, " Interval"),
      paste0("Small InDel Hosting ",  site_label, " Interval"),
      paste0("Medium InDel Hosting ", site_label, " Interval"),
      paste0("Large InDel Hosting ",  site_label, " Interval"),
      paste0("Mixed InDel Hosting ",  site_label, " Interval")
    ),
    names(pal_indel)
  )
  ggplot(tbl, aes(mid_mb, N, fill=Class)) +
    geom_rect(data=plot_cent, inherit.aes=FALSE,
              aes(xmin=peri_start_mb, xmax=peri_end_mb, ymin=-Inf, ymax=Inf),
              fill="grey85", colour=NA) +
    geom_col(width=bin_size/1e6, colour="black", size=.15, alpha=.75, position="stack") +
    geom_vline(data=plot_cent, inherit.aes=FALSE,
               aes(xintercept=cent_mid_mb), colour="black",
               linewidth=.4, linetype="dashed") +
    facet_wrap(~ Chr, ncol=1, scales="free_x", strip.position="left") +
    scale_fill_manual(values=pal_indel, limits=names(pal_indel), labels=legend_labels, name=NULL) +
    scale_x_continuous("Position (Mb)", expand=c(0,0)) +
    scale_y_continuous(paste0(site_label, " ", lab_per_bin),
                       breaks=pretty_breaks(6), labels=comma_format(), expand=c(0,0)) +
    ggtitle(paste0(site_label, " counts (1-Mb bins) with centromere (dashed) and ±1 Mb pericentromere shading")) +
    theme_pub() +
    theme(strip.text.y = element_text(angle=0, face="bold"),
          legend.key.size = grid::unit(0.8, "cm"),
          legend.margin   = margin(0,6,0,6),
          legend.position = if (show_legend) "bottom" else "none")
}

# Supplement: MLH3 stage panel (stacked stages; 3 colors)
plot_mlh3_stage <- function(tbl){
  ggplot(tbl, aes(mid_mb, N, fill=Stage)) +
    geom_rect(data=plot_cent, inherit.aes=FALSE,
              aes(xmin=peri_start_mb, xmax=peri_end_mb, ymin=-Inf, ymax=Inf),
              fill="grey85", colour=NA) +
    geom_col(width=bin_size/1e6, colour="black", size=.15, alpha=.80, position="stack") +
    geom_vline(data=plot_cent, inherit.aes=FALSE,
               aes(xintercept=cent_mid_mb), colour="black",
               linewidth=.4, linetype="dashed") +
    facet_wrap(~ Chr, ncol=1, scales="free_x", strip.position="left") +
    scale_fill_manual(values=pal_mlh3_stage, name="MLH3 stage") +
    scale_x_continuous("Position (Mb)", expand=c(0,0)) +
    scale_y_continuous(paste0("MLH3 (Zygo/Pachy/Diplo) ", lab_per_bin),
                       breaks=pretty_breaks(6), labels=comma_format(), expand=c(0,0)) +
    ggtitle("MLH3 counts by stage (1-Mb bins) with centromere (dashed) and ±1 Mb pericentromere shading") +
    theme_pub() +
    theme(strip.text.y = element_text(angle=0, face="bold"),
          legend.key.size = grid::unit(0.8, "cm"),
          legend.margin   = margin(0,6,0,6),
          legend.position = "bottom")
}

# --- Build MAIN plots (single shared indel-class legend shown only in MLH3) ---
pA <- plot_indel(tbl_small,  "Small")
pB <- plot_indel(tbl_medium, "Medium")
pC <- plot_indel(tbl_large,  "Large")
pD <- plot_site(tbl_co,   "CO",   show_legend = FALSE)
pE <- plot_site(tbl_mlh3, "MLH3", show_legend = TRUE)    # only here we show the legend
pF <- plot_site(tbl_dsb,  "DSB",  show_legend = FALSE)

composite <- (pA | pB | pC) /
  (pD | pE | pF) +
  plot_annotation(tag_levels = "A")

# enlarge panel tag style
composite <- composite & theme(
  plot.tag = element_text(face = "bold", colour = "black", size = 22)
)

save_png_pdf("Fig_v5_indels_and_recombination_chr1-10_MAIN.png",
             composite, width = 34, height = 26, dpi = 300, bg = "white")
message("✓  Wrote: Fig_v5_indels_and_recombination_chr1-10_MAIN.png")

# --- Build SUPPLEMENT: MLH3 stage distribution ---
mlh3_stage_list <- list(Zygotene = gr_mlh3_zygo, Pachytene = gr_mlh3_pachy, Diplotene = gr_mlh3_diplo)
tbl_mlh3_stage  <- bin_mlh3_stages(mlh3_stage_list, chrom_df)
tbl_mlh3_stage  <- fill_bins_mlh3_stage(tbl_mlh3_stage, bins_grid, names(pal_mlh3_stage))

pSupp <- plot_mlh3_stage(tbl_mlh3_stage)
save_png_pdf("Supp_MLH3_stage_distribution_chr1-10.png",
             pSupp, width = 12, height = 26, dpi = 300, bg = "white")
message("✓  Wrote: Supp_MLH3_stage_distribution_chr1-10.png")


# --- Statistical examination: CO-high vs CO-low bins (recombination-defined “distal”) -------
# New definition:
#   For each chromosome, define "CO-high" bins as those with CO count > chromosome-wide mean CO count.
#   Define "CO-low" bins as those with CO count <= chromosome-wide mean CO count.
# Then, for each indel size class:
#   - compute indel density (counts per Mb) in CO-high vs CO-low bins per chromosome
#   - paired Wilcoxon test across chromosomes (CO-high > CO-low)
#   - report global fold, median per-chr fold, P value
#   - write v5_indel_COhigh_vs_COlow_stats.tsv

# Requirements: bins_grid (Chr, bin, mid_mb), bin_size, tbl_small/tbl_medium/tbl_large (Chr, bin, N),
#               and gr_co (CO windows as GRanges), chrom_df (chr lengths)

# 0) Bin CO counts per 1-Mb bin (same binning as the figure panels)
bin_co_counts <- function(gr_co, chrom_df, bin_size) {
  res <- vector("list", 10L); names(res) <- paste0("chr", 1:10)
  for (chr in names(res)) {
    L <- chrom_df[chrom == chr, end][1]; if (is.na(L)) next
    bins <- tileGenome(setNames(L, chr), tilewidth = bin_size, cut.last.tile.in.chrom = TRUE)
    gi   <- gr_co[seqnames(gr_co) == chr]
    N    <- as.integer(countOverlaps(bins, gi))
    res[[chr]] <- data.table(
      Chr    = chr,
      bin    = seq_along(bins),
      CO_N   = N
    )
  }
  rbindlist(res, use.names = TRUE, fill = TRUE)
}

# 1) Make a per-bin map labeling bins as CO-high vs CO-low, within each chromosome
make_CO_domain_map <- function(co_tbl, bins_grid) {
  # skeleton of all bins to ensure zeros are present
  skel <- bins_grid[, .(Chr, bin, mid_mb)]
  dt <- merge(skel, co_tbl, by = c("Chr","bin"), all.x = TRUE, sort = FALSE)
  dt[is.na(CO_N), CO_N := 0L]
  
  # chromosome-wide mean CO per bin, then label bins
  dt[, CO_mean := mean(CO_N), by = Chr]
  dt[, domain := fifelse(CO_N > CO_mean, "CO_high", "CO_low")]
  
  # keep minimal columns
  dt[, .(Chr, bin, domain, CO_N, CO_mean)]
}

# 2) Helper: compute per-chrom indel densities in CO_high vs CO_low, then paired Wilcoxon
test_COhigh_COlow <- function(tbl_indel, domain_map, label) {
  # join indels with domains
  dt <- merge(tbl_indel[, .(Chr, bin, N)],
              domain_map[, .(Chr, bin, domain)],
              by = c("Chr","bin"), all.x = FALSE, all.y = FALSE)
  
  # summarize counts per Mb within each chromosome × domain
  sum_by <- dt[, .(
    tot = sum(N),
    Mb  = .N * (bin_size / 1e6)
  ), by = .(Chr, domain)][, dens := tot / pmax(Mb, .Machine$double.eps)]
  
  # wide per chromosome for paired testing
  wide <- dcast(sum_by, Chr ~ domain, value.var = "dens")
  wide <- wide[!is.na(CO_high) & !is.na(CO_low)]
  
  # paired Wilcoxon (CO_high > CO_low expected)
  w <- suppressWarnings(wilcox.test(wide$CO_high, wide$CO_low,
                                    paired = TRUE, alternative = "greater"))
  
  # per-chr fold (avoid divide-by-0)
  per_chr_ratio <- wide$CO_high / pmax(wide$CO_low, .Machine$double.eps)
  median_ratio  <- median(per_chr_ratio, na.rm = TRUE)
  
  # global (pooled) fold: pooled density high / pooled density low
  global <- sum_by[, .(tot = sum(tot), Mb = sum(Mb)), by = domain]
  global_ratio <- (global[domain == "CO_high", tot] / global[domain == "CO_high", Mb]) /
    (global[domain == "CO_low",  tot] / global[domain == "CO_low",  Mb])
  
  data.table(
    Size            = label,
    N_chrom         = nrow(wide),
    Fold_global     = as.numeric(global_ratio),
    Fold_median_chr = as.numeric(median_ratio),
    P_wilcoxon      = as.numeric(w$p.value),
    W_stat          = unname(w$statistic)
  )
}

# Run the CO-defined domain test
co_tbl <- bin_co_counts(gr_co, chrom_df, bin_size)
co_domain_map <- make_CO_domain_map(co_tbl, bins_grid)

res_small  <- test_COhigh_COlow(tbl_small,  co_domain_map, "Small (≤50 bp)")
res_medium <- test_COhigh_COlow(tbl_medium, co_domain_map, "Medium (100–500 bp)")
res_large  <- test_COhigh_COlow(tbl_large,  co_domain_map, "Large (>500 bp)")

v5_indel_COhigh_vs_COlow_results <- rbindlist(list(res_small, res_medium, res_large))
print(v5_indel_COhigh_vs_COlow_results)

cat("\n== v5 CO-high (> chr mean CO/bin) vs CO-low (≤ chr mean) (1 Mb bins) ==\n")
for (i in seq_len(nrow(v5_indel_COhigh_vs_COlow_results))) {
  r <- v5_indel_COhigh_vs_COlow_results[i]
  cat(sprintf(
    "%s: CO-high/CO-low fold (global) = %.2f; median per-chrom ratio = %.2f; paired Wilcoxon P = %.3g (n=%d)\n",
    r$Size, r$Fold_global, r$Fold_median_chr, r$P_wilcoxon, r$N_chrom
  ))
}

# write TSV for SI
fwrite(v5_indel_COhigh_vs_COlow_results,
       file = "v5_indel_COhigh_vs_COlow_stats.tsv", sep = "\t")

# =============================================================================
# SUPPLEMENT: Scatter plots of Indel Counts per Bin with Quadratic Regression
#             + centromere shading + 10% arm/peri boundaries
# =============================================================================
suppressPackageStartupMessages({
  library(cowplot)    # plot_grid
  library(patchwork)  # combine 3 grids as A–C
})

# 1) Build a wide per-bin table: small/medium/large counts side-by-side
indel_counts_df <- merge(
  bins_grid[, .(Chr, bin, mid_mb)],
  tbl_small[,  .(Chr, bin, small_count  = N)],
  by = c("Chr","bin"), all.x = TRUE, sort = FALSE
)
indel_counts_df <- merge(
  indel_counts_df,
  tbl_medium[, .(Chr, bin, medium_count = N)],
  by = c("Chr","bin"), all.x = TRUE, sort = FALSE
)
indel_counts_df <- merge(
  indel_counts_df,
  tbl_large[,  .(Chr, bin, large_count  = N)],
  by = c("Chr","bin"), all.x = TRUE, sort = FALSE
)

# zero-fill missing counts and add a 0-based bin index per chromosome
indel_counts_df[is.na(small_count),  small_count  := 0L]
indel_counts_df[is.na(medium_count), medium_count := 0L]
indel_counts_df[is.na(large_count),  large_count  := 0L]
setorder(indel_counts_df, Chr, bin)
indel_counts_df[, bin_number := bin - 1L]  # 0-based like your template
indel_counts_df[, chr := Chr]               # alias for template-style naming

# 2) Precompute overlay coordinates (in BIN NUMBER units)
#    For each chromosome, map Mb boundaries -> nearest bin_number
if (!nrow(plot_cent)) {
  warning("Centromeres missing; overlays (rect & dashed lines) will be omitted.")
  rect_df  <- data.table(chr = character(), xmin = numeric(), xmax = numeric())
  vline_df <- data.table(chr = character(), xint = numeric(), which = character())
} else {
  chr_list <- paste0("chr", 1:10)
  
  map_mb_to_bin <- function(bins_chr, val_mb) {
    # nearest bin by mid-point
    bins_chr$bin[which.min(abs(bins_chr$mid_mb - val_mb))] - 1L  # 0-based
  }
  
  lines_dt <- rbindlist(lapply(chr_list, function(ch) {
    bins_chr <- bins_grid[Chr == ch][order(bin)]
    pc       <- plot_cent[Chr == ch]
    L_mb     <- chrom_df[chrom == ch, end][1] / 1e6
    if (!nrow(pc) || is.na(L_mb)) return(NULL)
    
    left_len  <- pc$cent_mid_mb
    right_len <- L_mb - pc$cent_mid_mb
    
    # Mb boundaries
    l_distal_mb <- 0.10 * left_len
    l_core_mb   <- pc$cent_mid_mb - 0.10 * left_len
    r_core_mb   <- pc$cent_mid_mb + 0.10 * right_len
    r_distal_mb <- L_mb - 0.10 * right_len
    
    # Map Mb -> bin_number (0-based)
    data.table(
      chr            = ch,
      peri_start_bin = map_mb_to_bin(bins_chr, pc$peri_start_mb),
      peri_end_bin   = map_mb_to_bin(bins_chr, pc$peri_end_mb),
      l_distal_bin   = map_mb_to_bin(bins_chr, l_distal_mb),
      l_core_bin     = map_mb_to_bin(bins_chr, l_core_mb),
      r_core_bin     = map_mb_to_bin(bins_chr, r_core_mb),
      r_distal_bin   = map_mb_to_bin(bins_chr, r_distal_mb)
    )
  }), fill = TRUE)
  
  # Centromere rectangle (per chromosome) in bin-number coordinates
  rect_df <- lines_dt[, .(chr, xmin = pmin(peri_start_bin, peri_end_bin),
                          xmax = pmax(peri_start_bin, peri_end_bin))]
  
  # Vertical dashed lines: two per arm (distal 10% boundary, peri 10% boundary)
  vline_df <- melt(
    lines_dt,
    id.vars = "chr",
    measure.vars = c("l_distal_bin","l_core_bin","r_core_bin","r_distal_bin"),
    variable.name = "which", value.name = "xint"
  )
}

# 3) Per-chrom plotting function with quadratic regression + overlays
plot_quad_by_chr <- function(data, chrom, indel_type = c("small","medium","large")) {
  indel_type <- match.arg(indel_type)
  df_chr <- data[chr == chrom]
  
  if (indel_type == "small") {
    y_var <- "small_count";  y_lab <- "Small Indel Count"
  } else if (indel_type == "medium") {
    y_var <- "medium_count"; y_lab <- "Medium Indel Count"
  } else {
    y_var <- "large_count";  y_lab <- "Large Indel Count"
  }
  
  # Fit quadratic: count ~ poly(bin_number, 2)
  y <- df_chr[[y_var]]
  x <- df_chr[["bin_number"]]
  lm_model <- lm(y ~ poly(x, 2, raw = TRUE))
  adj_r2   <- round(summary(lm_model)$adj.r.squared, 3)
  
  dfp <- data.frame(bin_number = x, y = y)
  
  # overlays for this chromosome
  rect_chr  <- rect_df[chr == chrom]
  vline_chr <- vline_df[chr == chrom]
  
  ggplot(dfp, aes(x = bin_number, y = y)) +
    # Pericentromere shading (bin-number space)
    { if (nrow(rect_chr)) geom_rect(
      data = rect_chr, inherit.aes = FALSE,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      fill = "grey85", colour = NA
    ) } +
    # 10% distal & 10% pericentromeric boundaries (both arms) as dashed vlines
    { if (nrow(vline_chr)) geom_vline(
      data = vline_chr, inherit.aes = FALSE,
      aes(xintercept = xint), linetype = "dashed", linewidth = 0.5, colour = "grey20"
    ) } +
    geom_point(color = "steelblue", size = 1.5, alpha = 0.6) +
    geom_smooth(method = "lm", formula = y ~ poly(x, 2, raw = TRUE),
                se = FALSE, color = "black", linewidth = 1) +
    labs(
      title = sprintf("%s Indel Distribution for %s\n(Adj R² = %.3f)",
                      tools::toTitleCase(indel_type), chrom, adj_r2),
      x = "Bin Number",
      y = y_lab
    ) +
    theme_pub() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}

# 4) Build 10-panel grids for each size class
chr_list <- paste0("chr", 1:10)

grid_small  <- cowplot::plot_grid(plotlist = lapply(chr_list, \(ch) plot_quad_by_chr(indel_counts_df, ch, "small")),  ncol = 2)
grid_medium <- cowplot::plot_grid(plotlist = lapply(chr_list, \(ch) plot_quad_by_chr(indel_counts_df, ch, "medium")), ncol = 2)
grid_large  <- cowplot::plot_grid(plotlist = lapply(chr_list, \(ch) plot_quad_by_chr(indel_counts_df, ch, "large")),  ncol = 2)

# 5) Save each grid (optional, keep if you want individual supplements)
save_png_pdf("Supp_Scatter_Small_chr1-10.png",  grid_small,  width = 14, height = 18, dpi = 300, bg = "white")
save_png_pdf("Supp_Scatter_Medium_chr1-10.png", grid_medium, width = 14, height = 18, dpi = 300, bg = "white")
save_png_pdf("Supp_Scatter_Large_chr1-10.png",  grid_large,  width = 14, height = 18, dpi = 300, bg = "white")


# 6) Merge the three grids into a single figure with panels A–C
supp_ABC <- (grid_small | grid_medium | grid_large) + plot_annotation(tag_levels = "A")
supp_ABC <- supp_ABC & theme(plot.tag = element_text(face = "bold", colour = "black", size = 22))

save_png_pdf("Supp_Indel_Scatter_Quadratic_ABC.png",
             supp_ABC, width = 30, height = 18, dpi = 300, bg = "white")

message("✓  Supplementary scatter figures with overlays written.")