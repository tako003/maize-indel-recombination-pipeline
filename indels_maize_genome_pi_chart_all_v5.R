#!/usr/bin/env Rscript
# ============================================================================
# Comprehensive InDel overview  (v5 inputs)
#   • Block A  – Size-frequency distributions (raw + outlier-marked)
#   • Block B  – Two pie charts
#       – Genome-feature annotation
#       – CO / DSB ± 2 kb categories
#   • Combined figure written as Figure_indel_overview.png
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(GenomicRanges)
  library(rtracklayer)
  library(patchwork)
  library(scales)
  library(viridis)
  library(stringr)
})

# ─────────────────────────────────────────────────────────────────────────────
# SAVE HELPERS: write BOTH PNG + PDF for every plot
# ─────────────────────────────────────────────────────────────────────────────
save_plot_dual <- function(plot, stem, width, height, dpi = 300, bg = "white") {
  # PNG
  ggsave(paste0(stem, ".png"),
         plot, width = width, height = height, dpi = dpi, bg = bg)
  # PDF (vector)
  ggsave(paste0(stem, ".pdf"),
         plot, width = width, height = height, device = "pdf", bg = bg)
}

# ─────────────────────────────────────────────────────────────────────────────
# 0)  File paths (v5)
# ─────────────────────────────────────────────────────────────────────────────
chrom_size_file <- "B73_chr1-10_size_v5.bed"                       # chr   start0   end
gff_path        <- "Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3"     # v5 GFF3
co_path         <- "co_2kb_up_down_merged_nam_v5.bed"              # v5 CO windows
dsb_path        <- "dsb_2kb_up_down_scalediff_v5.bed"              # v5 DSB windows

files <- list(                                                         # v5 indels
  small  = "indels_1-50bp_all_v5_3col.bed",
  medium = "medium_indels_cleaned_v5.bed",
  large  = "large_indels_cleaned_v5.bed"
)

# ─────────────────────────────────────────────────────────────────────────────
# 1)  Genome basics (chr1…chr10 only)
# ─────────────────────────────────────────────────────────────────────────────
chrom_sizes <- fread(chrom_size_file, col.names = c("chr","start0","end"))
chrom_sizes[, chr := as.character(chr)]
chr_len <- setNames(chrom_sizes$end, chrom_sizes$chr)
keep_chrs <- names(chr_len)   # "chr1" … "chr10"

seqinfo_obj <- Seqinfo(seqnames = keep_chrs, seqlengths = chr_len)

genome_gr <- GRanges(seqnames = chrom_sizes$chr,
                     ranges   = IRanges(1, chrom_sizes$end),
                     seqinfo  = seqinfo_obj)

# ─────────────────────────────────────────────────────────────────────────────
# 2)  Read all InDels once (filter to chr1…chr10; convert to 1-based closed)
# ─────────────────────────────────────────────────────────────────────────────
indel_dt <- rbindlist(lapply(names(files), function(size) {
  fread(files[[size]], col.names = c("chr","start0","end1")) %>%
    filter(chr %in% keep_chrs) %>%
    mutate(size_class = size,
           start      = start0 + 1L,
           end        = end1)
}), use.names = TRUE)

indel_gr <- GRanges(seqnames = indel_dt$chr,
                    ranges   = IRanges(indel_dt$start, indel_dt$end),
                    seqinfo  = seqinfo_obj)

# ─────────────────────────────────────────────────────────────────────────────
# 3) Genome‐feature annotation & per‐strand percentages  (v5 GFF)
# ─────────────────────────────────────────────────────────────────────────────
gff <- import(gff_path, format = "gff3")
gff <- keepSeqlevels(gff, value = keep_chrs, pruning.mode = "coarse")

# 3A) Basic genic features
genes    <- gff[gff$type == "gene"]
exon_gr  <- GenomicRanges::reduce(gff[gff$type == "exon"],            ignore.strand = FALSE)
cds      <- GenomicRanges::reduce(gff[gff$type == "CDS"],             ignore.strand = FALSE)
utr5     <- GenomicRanges::reduce(gff[gff$type == "five_prime_UTR"],  ignore.strand = FALSE)
utr3     <- GenomicRanges::reduce(gff[gff$type == "three_prime_UTR"], ignore.strand = FALSE)

# (you already used fully qualified setdiff)
introns_tmp <- GenomicRanges::setdiff(genes, exon_gr, ignore.strand = FALSE)
introns     <- if (is(introns_tmp, "GRangesList")) unlist(introns_tmp) else introns_tmp

for (obj in list(genes, exon_gr, cds, utr5, utr3, introns)) seqinfo(obj) <- seqinfo_obj

# 3B) ±2 kb windows around TSS/TTS
mk_window <- function(gr, upstream = TRUE, kb = 2) {
  if (upstream) {
    start(gr) <- pmax(start(gr) - kb*1000L, 1L)
    end(gr)   <- start(gr) + kb*1000L - 1L
  } else {
    end(gr)   <- pmin(end(gr) + kb*1000L, chr_len[as.character(seqnames(gr))])
    start(gr) <- end(gr) - kb*1000L + 1L
  }
  gr
}
tss_pt    <- resize(genes, width = 1, fix = "start")
tts_pt    <- resize(genes, width = 1, fix = "end")
gr_tss_up <- mk_window(tss_pt, TRUE)
gr_tss_dn <- mk_window(tss_pt, FALSE)
gr_tts_up <- mk_window(tts_pt, TRUE)
gr_tts_dn <- mk_window(tts_pt, FALSE)

# 3C) Prepare indel midpoints and helper
indel_mid <- resize(indel_gr, 1, "center")
total     <- length(indel_mid)
pct_and_count <- function(win) {
  hits <- findOverlaps(indel_mid, win, ignore.strand = FALSE)
  n    <- length(unique(queryHits(hits)))
  pct  <- n / total * 100
  list(n = n, pct = pct)
}

# 3D) per-strand reporting of windows + features (fixed denominator + intergenic)
indel_mid <- resize(indel_gr, 1, "center")
total     <- length(indel_mid)

for (strand_sym in c("+","-")) {
  strand_label <- ifelse(strand_sym == "+","plus","minus")
  cat(sprintf("\n[%s-strand]\n", strand_label))
  # windows
  wins <- list(
    "TSS-up"   = gr_tss_up  [strand(gr_tss_up)   == strand_sym],
    "TSS-down" = gr_tss_dn  [strand(gr_tss_dn)   == strand_sym],
    "TTS-up"   = gr_tts_up  [strand(gr_tts_up)   == strand_sym],
    "TTS-down" = gr_tts_dn  [strand(gr_tts_dn)   == strand_sym]
  )
  win_n <- sapply(wins, function(w)
    length(unique(queryHits(findOverlaps(indel_mid, w, ignore.strand=FALSE)))))
  win_pct <- win_n / total * 100
  for (nm in names(win_n)) {
    cat(sprintf("  %-9s: %5.2f %%  %7d/%d\n", nm, win_pct[nm], win_n[nm], total))
  }
  # genic features
  cat("  Genic categories:\n")
  feats <- list(
    "Exon"     = exon_gr[strand(exon_gr)   == strand_sym],
    "UTR5"     = utr5   [strand(utr5)      == strand_sym],
    "UTR3"     = utr3   [strand(utr3)      == strand_sym],
    "Intronic" = introns[strand(introns)   == strand_sym]
  )
  feat_n   <- sapply(feats, function(g)
    length(unique(queryHits(findOverlaps(indel_mid, g, ignore.strand=FALSE)))))
  feat_pct <- feat_n / total * 100
  for (nm in names(feat_n)) {
    cat(sprintf("    %-10s: %5.2f %%  %7d/%d\n",
                nm, feat_pct[nm], feat_n[nm], total))
  }
  # intergenic
  n_int   <- total - sum(win_n) - sum(feat_n)
  pct_int <- n_int / total * 100
  cat(sprintf("    %-10s: %5.2f %%  %7d/%d\n", "Intergenic", pct_int, n_int, total))
}

# ─────────────────────────────────────────────────────────────────────────────
# 3E) Publication-style donut charts per strand (same palette/aesthetics)
# ─────────────────────────────────────────────────────────────────────────────
my_cols <- c(
  "TSS-upstream-2kb"    = "#fee5d9",
  "TSS-downstream-2kb"  = "#fee5d9",
  "TTS-upstream-2kb"    = "#fcae91",
  "TTS-downstream-2kb"  = "#fcae91",
  "Exon"                = "#fb6a4a",
  "UTR5"                = "#de2d26",
  "UTR3"                = "#cb181d",
  "Intronic"            = "#a50f15",
  "Intergenic"          = "#67000d"
)

p_pies <- list()
for (strand_sym in c("+", "-")) {
  strand_label <- ifelse(strand_sym == "+", "plus", "minus")
  cats <- list(
    "TSS-upstream-2kb"   = gr_tss_up[strand(gr_tss_up) == strand_sym],
    "TSS-downstream-2kb" = gr_tss_dn[strand(gr_tss_dn) == strand_sym],
    "TTS-upstream-2kb"   = gr_tts_up[strand(gr_tts_up) == strand_sym],
    "TTS-downstream-2kb" = gr_tts_dn[strand(gr_tts_dn) == strand_sym],
    "Exon"               = exon_gr[strand(exon_gr) == strand_sym],
    "UTR5"               = utr5[strand(utr5) == strand_sym],
    "UTR3"               = utr3[strand(utr3) == strand_sym],
    "Intronic"           = introns[strand(introns) == strand_sym]
  )
  counts <- sapply(cats, function(gr)
    length(unique(queryHits(findOverlaps(indel_mid, gr, ignore.strand = FALSE)))))
  n_int  <- total - sum(counts)
  df_pie <- data.frame(anno = c(names(counts), "Intergenic"),
                       n    = c(counts, n_int), stringsAsFactors = FALSE) %>%
    arrange(desc(anno))
  p <- ggplot(df_pie, aes(x = 2, y = n, fill = anno)) +
    geom_col(color = "white", size = 0.4, width = 1) +
    coord_polar(theta = "y") + xlim(0.5, 2.5) +
    scale_fill_manual(values = my_cols,
                      labels = with(df_pie, sprintf("%s — %s (%.1f%%)",
                                                    anno, format(n, big.mark=","), 100*n/sum(n))),
                      name = NULL) +
    labs(title = paste0("InDel Genome-Wide Annotation (", strand_label, " strand)")) +
    theme_void(base_size = 14) +
    theme(plot.background  = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA),
          legend.position  = "right",
          legend.key.size  = unit(0.4, "cm"),
          legend.text      = element_text(size = 10),
          plot.title       = element_text(face = "bold", hjust = 0.5, size = 16)) +
    guides(fill = guide_legend(ncol = 1, byrow = TRUE))
  p_pies[[strand_label]] <- p
}

# was:
# ggsave("pie_feature_annotation_plus.png",  p_pies$plus,  width = 6, height = 6, dpi = 300, bg = "white")
# ggsave("pie_feature_annotation_minus.png", p_pies$minus, width = 6, height = 6, dpi = 300, bg = "white")

save_plot_dual(p_pies$plus,  "pie_feature_annotation_plus",  width = 6, height = 6, dpi = 300, bg = "white")
save_plot_dual(p_pies$minus, "pie_feature_annotation_minus", width = 6, height = 6, dpi = 300, bg = "white")

# ─────────────────────────────────────────────────────────────────────────────
# 3F) Combined plot (unchanged aesthetics)
# ─────────────────────────────────────────────────────────────────────────────
combined <- (p_pies$plus  + labs(tag = "A")) +
  (p_pies$minus + labs(tag = "B")) +
  plot_layout(ncol = 2) &
  theme(plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.005, 0.98))

# was:
# ggsave("pie_feature_annotation_both.png", combined, width = 18, height = 6, dpi = 300, bg = "white")

save_plot_dual(combined, "pie_feature_annotation_both", width = 18, height = 6, dpi = 300, bg = "white")

# ─────────────────────────────────────────────────────────────────────────────
# 3G) Enrichment tests for TSS/TTS ±2 kb (unchanged)
# ─────────────────────────────────────────────────────────────────────────────
indel_mid <- resize(indel_gr, 1, "center")
N_total   <- length(indel_mid)
L_total   <- sum(width(genome_gr))

window_list <- list(
  "TSS-up"   = gr_tss_up,
  "TSS-down" = gr_tss_dn,
  "TTS-up"   = gr_tts_up,
  "TTS-down" = gr_tts_dn
)

enrichment_results <- lapply(names(window_list), function(nm) {
  win    <- window_list[[nm]]
  L_win  <- sum(width(win))
  k_obs  <- length(unique(queryHits(findOverlaps(indel_mid, win, ignore.strand = FALSE))))
  p0     <- L_win / L_total
  bt     <- binom.test(k_obs, N_total, p = p0)
  data.frame(
    window       = nm,
    observed     = k_obs,
    window_bp    = L_win,
    pct_observed = k_obs / N_total * 100,
    pct_expected = p0 * 100,
    p_value      = bt$p.value
  )
})
enrichment_df <- do.call(rbind, enrichment_results)
print(enrichment_df)

fisher_results <- lapply(names(window_list), function(nm) {
  win   <- window_list[[nm]]
  L_win <- sum(width(win))
  k_obs <- enrichment_df$observed[enrichment_df$window == nm]
  mat   <- matrix(c(k_obs, N_total - k_obs, L_win, L_total - L_win),
                  nrow = 2,
                  dimnames = list(Indel = c("in_window","out_window"),
                                  Genome = c("indel_midpoints","non_midpoints")))
  ft <- fisher.test(mat)
  c(window = nm, p_value_fisher = ft$p.value)
})
fisher_df <- do.call(rbind, fisher_results)
print(fisher_df)

# ─────────────────────────────────────────────────────────────────────────────
# 4)  CO / DSB ± 2 kb pie (second pie of Block B)  — v5 files
# ─────────────────────────────────────────────────────────────────────────────
keep_chr <- seqlevels(genome_gr)

co_df  <- fread(co_path,  col.names = c("chr","start0","end1")) %>%
  filter(chr %in% keep_chr)
dsb_df <- fread(dsb_path, col.names = c("chr","start0","end1")) %>%
  filter(chr %in% keep_chr)

co_gr  <- GRanges(co_df$chr,  IRanges(co_df$start0 + 1L, co_df$end1),  seqinfo = seqinfo_obj)
dsb_gr <- GRanges(dsb_df$chr, IRanges(dsb_df$start0 + 1L, dsb_df$end1), seqinfo = seqinfo_obj)

adjacent <- function(gr, dir, kb = 2) {
  if (dir == "up") {
    IRanges(start = pmax(start(gr) - kb*1000L, 1L), end = start(gr) - 1L)
  } else {
    IRanges(start = end(gr) + 1L,
            end   = pmin(end(gr) + kb*1000L, chr_len[as.character(seqnames(gr))]))
  }
}

# 4) CO/DSB adjacent windows (later in the script)
dsb_up   <- GenomicRanges::reduce(GRanges(seqnames(dsb_gr), adjacent(dsb_gr, "up"),   seqinfo = seqinfo_obj))
dsb_down <- GenomicRanges::reduce(GRanges(seqnames(dsb_gr), adjacent(dsb_gr, "down"), seqinfo = seqinfo_obj))
co_up    <- GenomicRanges::reduce(GRanges(seqnames(co_gr),  adjacent(co_gr,  "up"),   seqinfo = seqinfo_obj))
co_down  <- GenomicRanges::reduce(GRanges(seqnames(co_gr),  adjacent(co_gr,  "down"), seqinfo = seqinfo_obj))

# donut for CO/DSB classes (unchanged aesthetics)
cat_lab <- rep("Other", length(indel_gr))
assign_hits <- function(target, lbl) {
  idx <- unique(queryHits(findOverlaps(indel_gr, target, ignore.strand=FALSE)))
  cat_lab[idx] <<- lbl
}
assign_hits(dsb_gr,   "DSB site")
assign_hits(dsb_up,   "DSB up 2 kb")
assign_hits(dsb_down, "DSB down 2 kb")
assign_hits(co_gr,    "CO site")
assign_hits(co_up,    "CO up 2 kb")
assign_hits(co_down,  "CO down 2 kb")

order_lvl <- c("DSB site","DSB up 2 kb","DSB down 2 kb",
               "CO site","CO up 2 kb","CO down 2 kb","Other")

pie2_df <- tibble(region = factor(cat_lab, levels = order_lvl)) %>%
  count(region) %>%
  mutate(pct = 100 * n / sum(n),
         lbl = sprintf("%s — %s (%.1f%%)", region, format(n, big.mark=","), pct))

pal_co_dsb <- c(
  "DSB site"      = "#fee5d9",
  "DSB up 2 kb"   = "#fee5d9",
  "DSB down 2 kb" = "#fcae91",
  "CO site"       = "#fb6a4a",
  "CO up 2 kb"    = "#de2d26",
  "CO down 2 kb"  = "#cb181d",
  "Other"         = "#67000d"
)

pie2 <- ggplot(pie2_df, aes(x = 2, y = n, fill = region)) +
  geom_col(color = "white", size = 0.4, width = 1) +
  coord_polar(theta = "y") + xlim(0.5, 2.5) +
  scale_fill_manual(values = pal_co_dsb, labels = pie2_df$lbl, name = NULL) +
  labs(title = "InDel CO/DSB site annotation") +
  theme_void(base_size = 14) +
  theme(plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        legend.position  = "right",
        legend.key.size  = unit(0.4, "cm"),
        legend.text      = element_text(size = 10),
        plot.title       = element_text(face = "bold", hjust = 0.5, size = 16)) +
  guides(fill = guide_legend(ncol = 1, byrow = TRUE))

# was:
# ggsave("pie_co_dsb_annotation_donut.png", pie2, width = 6, height = 6, dpi = 300, bg = "white")

save_plot_dual(pie2, "pie_co_dsb_annotation_donut", width = 6, height = 6, dpi = 300, bg = "white")

# ─────────────────────────────────────────────────────────────────────────────
# 5) Chromosome‐length‐normalized χ² tests & post‐hoc residuals (unchanged look)
# ─────────────────────────────────────────────────────────────────────────────
# (Reuse chr_len already loaded)
p_exp <- chr_len / sum(chr_len)

run_chr_tests <- function(size){
  sub <- indel_dt[size_class == size]
  obs <- as.integer(table(factor(sub$chr, levels = names(chr_len))))
  N   <- sum(obs)
  E   <- N * p_exp
  gt  <- chisq.test(obs, p = p_exp)
  std_resid <- (obs - E) / sqrt(E * (1 - p_exp))
  pvals     <- 2 * pnorm(-abs(std_resid))
  data.frame(
    chr        = names(chr_len),
    observed   = obs,
    expected   = round(E),
    std_resid  = round(std_resid, 2),
    p_value    = signif(pvals, 3),
    enriched   = ifelse(std_resid >  2, "over",
                        ifelse(std_resid < -2, "under", "ns"))
  ) |> (\(df) list(global_test = gt, posthoc = df))()
}

cat("Per‐size‐class χ² tests (H₀: InDels ∝ chromosome length)\n")
results_H <- lapply(names(files), function(sz){
  res <- run_chr_tests(sz)
  gt  <- res$global_test
  cat(sprintf("  %8s: χ²=%.1f, df=%d, p=%s\n",
              sz, unname(gt$statistic), unname(gt$parameter),
              format.pval(gt$p.value, digits=3)))
  res$posthoc
})
names(results_H) <- names(files)
for(sz in names(results_H)){
  cat(sprintf("\nPost‐hoc standardized residuals for %s InDels:\n", sz))
  print(results_H[[sz]])
}

ctab  <- table(indel_dt$size_class, factor(indel_dt$chr, levels = names(chr_len)))
test2 <- chisq.test(ctab)
cat("\nGlobal test of size_class vs. chromosome (independence):\n")
cat(sprintf("  χ²=%.1f, df=%d, p=%s\n",
            unname(test2$statistic), unname(test2$parameter),
            format.pval(test2$p.value, digits=3)))

# ——— Optional extra donuts (per-chrom & size-class) remain identical ———
chrom_order <- seqlevels(genome_gr)
pie3_df <- as.data.frame(indel_gr) %>%
  dplyr::count(chrom = factor(seqnames, levels = chrom_order)) %>%
  dplyr::mutate(pct = 100 * n / sum(n),
                lbl = sprintf("%s — %s (%.1f%%)", chrom, scales::comma(n), pct))
size_order <- c("small","medium","large")
pie4_df <- indel_dt %>%
  dplyr::count(size_class = factor(size_class, levels = size_order)) %>%
  dplyr::mutate(pct = 100 * n / sum(n),
                lbl = sprintf("%s — %s (%.1f%%)",
                              stringr::str_to_title(size_class),
                              scales::comma(n), pct))

chr_pal <- setNames(
  grDevices::colorRampPalette(c("#eff3ff","#08519c"))(length(chrom_order)),
  chrom_order
)
size_pal <- setNames(
  grDevices::colorRampPalette(c("#08519c","#eff3ff"))(length(size_order)),
  size_order
)

pie3_donut <- ggplot(pie3_df, aes(x = 2, y = n, fill = chrom)) +
  geom_col(color = "white", size = 0.4, width = 1) +
  coord_polar(theta = "y") + xlim(0.5, 2.5) +
  scale_fill_manual(values = chr_pal, labels = pie3_df$lbl, name = NULL) +
  labs(title = "Per-chromosome InDel share") +
  theme_void(base_size = 14) +
  theme(legend.position = "right",
        legend.key.size = unit(0.4, "cm"),
        legend.text     = element_text(size = 9),
        plot.title      = element_text(face = "bold", hjust = 0.5)) +
  guides(fill = guide_legend(ncol = 1, byrow = TRUE))

pie4_donut <- ggplot(pie4_df, aes(x = 2, y = n, fill = size_class)) +
  geom_col(color = "white", size = 0.4, width = 1) +
  coord_polar(theta = "y") + xlim(0.5, 2.5) +
  scale_fill_manual(values = size_pal, labels = pie4_df$lbl, name = NULL) +
  labs(title = "InDel size-class mix") +
  theme_void(base_size = 14) +
  theme(legend.position = "right",
        legend.key.size = unit(0.4, "cm"),
        legend.text     = element_text(size = 9),
        plot.title      = element_text(face = "bold", hjust = 0.5)) +
  guides(fill = guide_legend(ncol = 1, byrow = TRUE))

combined2 <- (pie3_donut + labs(tag = "A")) +
  (pie4_donut + labs(tag = "B")) +
  plot_layout(ncol = 2) &
  theme(plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.01, 0.98))

# was:
# ggsave("Figure_indel_chrom_vs_size_donuts.png", combined2, width = 14, height = 6, dpi = 300, bg = "white")

save_plot_dual(combined2, "Figure_indel_chrom_vs_size_donuts", width = 14, height = 6, dpi = 300, bg = "white")
