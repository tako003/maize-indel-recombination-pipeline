#!/usr/bin/env Rscript
# ============================================================================
#  v5: Non-centromeric TE coverage + TE-overlap fractions + size histograms
#      (Medium/Large) with updated TE classes from Zm-B73-REFERENCE-NAM-5.0.TE.gff3
#      AESTHETICS UNCHANGED (same palettes, layout, titles)
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(scales)
  library(GenomeInfoDb)
  library(patchwork)
})

# ── 1) FILES (v5) ────────────────────────────────────────────────────────────
file_te    <- "Zm-B73-REFERENCE-NAM-5.0.TE.gff3"        # v5 TE GFF3
file_chrs  <- "B73_chr1-10_size_v5.bed"                 # chr size (3-col)
file_cent  <- "centromeres_v5.bed"                      # centromeres (3-col)
file_sml   <- "indels_1-50bp_all_v5_3col.bed"           # small  v5 (3-col)
file_med   <- "medium_indels_cleaned_v5.bed"            # medium v5 (3-col)
file_lrg   <- "large_indels_cleaned_v5.bed"             # large  v5 (3-col)

# (Optional) simple-repeat motif track; if missing, we skip motif panels
file_motif <- "B73_v5_simpleRepeats.bed"

# ── 2) Helpers: I/O + formatting (unchanged aesthetics) ──────────────────────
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
      plot.margin      = margin(10, 10, 10, 10)
    )
}
norm_chr <- function(x){x<-tolower(as.character(x)); ifelse(grepl("^chr",x),x,paste0("chr",x))}
drop_header_rows <- function(dt) dt[!grepl("^(#|track|browser)", dt[[1]]), ]

bed_to_gr <- function(path) {
  dt <- fread(path, header = FALSE, sep = "\t", data.table = TRUE)
  dt <- drop_header_rows(dt)
  stopifnot(ncol(dt) >= 3)
  setnames(dt, paste0("V", seq_len(ncol(dt))))
  GRanges(seqnames = norm_chr(dt$V1),
          ranges   = IRanges(start = as.integer(dt$V2) + 1L, end = as.integer(dt$V3)))
}

# ── 3) Read genome + centromeres; build non-centromeric mask ─────────────────
chrom_df <- fread(file_chrs, header = FALSE,
                  col.names = c("chrom","start0","end"))
chrom_df[, chrom := norm_chr(chrom)]
chrom_df <- chrom_df[chrom %in% paste0("chr",1:10)]
gr_chrom <- GRanges(seqnames = chrom_df$chrom, ranges = IRanges(1L, chrom_df$end))

cent_df <- fread(file_cent, header = FALSE,
                 col.names = c("chrom","start0","end"))
cent_df[, chrom := norm_chr(chrom)]
cent_df <- cent_df[chrom %in% paste0("chr",1:10)]
gr_cent <- GRanges(seqnames = cent_df$chrom,
                   ranges   = IRanges(cent_df$start0 + 1L, cent_df$end))

gr_genome_nc <- GenomicRanges::setdiff(gr_chrom, gr_cent)  # non-centromeric genome

# ── 4) Read v5 TE GFF3; map col3 "type" → 10 plotting classes (exact list) ──
#    Observed types:
#    CACTA_TIR_transposon, centromeric_repeat, Copia_LTR_retrotransposon,
#    Gypsy_LTR_retrotransposon, hAT_TIR_transposon, helitron, knob,
#    L1_LINE_retrotransposon, LINE_element, long_terminal_repeat,
#    low_complexity, LTR_retrotransposon, Mutator_TIR_transposon,
#    PIF_Harbinger_TIR_transposon, rDNA_intergenic_spacer_element,
#    repeat_region, RTE_LINE_retrotransposon, subtelomere,
#    target_site_duplication, Tc1_Mariner_TIR_transposon

pal_attr <- c(
  `Gypsy-LTR`    = "#0d0887",
  `Copia-LTR`    = "#5302a3",
  `LTR-other`    = "#8b0aa5",
  `Helitron`     = "#b83289",
  `TIR-PIF/Harb` = "#db5c68",
  `TIR-CACTA`    = "#f48849",
  `TIR-hAT`      = "#febd2a",
  `LINE`         = "#f0f921",
  `Satellites`   = "#b5de2b",  # knob/centromere/subtel/rDNA
  `Other`        = "#fde725"
)
pal2_attr <- c(TE = "#3182bd", `Non-TE` = "#bdbdbd")

# --- ultra-robust GFF3 reader (works for space/tab + gzipped files) ----------
.read_lines_any <- function(path) {
  stopifnot(file.exists(path))
  # sniff gzip
  con1  <- file(path, open = "rb")
  magic <- tryCatch(readBin(con1, "raw", n = 2L),
                    finally = try(close(con1), silent = TRUE))
  is_gz <- (length(magic) == 2L &&
              magic[1] == as.raw(0x1f) && magic[2] == as.raw(0x8b))
  
  # open exactly one text connection; register exactly one on.exit
  con2 <- if (is_gz) gzfile(path, open = "rt") else file(path, open = "r")
  on.exit(try(close(con2), silent = TRUE), add = FALSE)
  
  readLines(con2, warn = FALSE)
}

.read_gff3_cols <- function(path){
  lines <- .read_lines_any(path)
  if (!length(lines)) stop("Empty GFF3 file: ", basename(path))
  # drop comments/blank
  lines <- lines[!grepl("^\\s*#", lines)]
  lines <- lines[nzchar(trimws(lines))]
  if (!length(lines)) stop("No non-comment lines in GFF3: ", basename(path))
  
  # split on ANY whitespace (tabs or spaces)
  parts <- strsplit(lines, "\\s+")
  kmax  <- max(lengths(parts))
  kmax  <- max(9L, kmax)  # ensure ≥ 9 columns exist (pad with NA)
  parts <- lapply(parts, function(x){ length(x) <- kmax; x })
  
  # build character matrix → data.table
  mat <- do.call(rbind, parts)
  dt  <- data.table::as.data.table(mat)
  # name as V1..Vk
  data.table::setnames(dt, paste0("V", seq_len(ncol(dt))))
  # keep first 9 cols; pad if fewer (shouldn't happen due to kmax above)
  if (ncol(dt) < 9L) for (i in (ncol(dt)+1):9) dt[, (paste0("V", i)) := NA_character_]
  dt[, paste0("V", 10:ncol(dt)) := NULL]
  dt
}

# Map V3 "type" to 10 plotting classes (based ONLY on the exact list you printed)
.map_type_to_class10 <- function(type_chr){
  tp <- tolower(trimws(type_chr))
  data.table::fcase(
    tp == "gypsy_ltr_retrotransposon",                          "Gypsy-LTR",
    tp == "copia_ltr_retrotransposon",                          "Copia-LTR",
    tp %chin% c("ltr_retrotransposon","long_terminal_repeat"),  "LTR-other",
    tp == "helitron",                                           "Helitron",
    tp == "pif_harbinger_tir_transposon",                       "TIR-PIF/Harb",
    tp == "cacta_tir_transposon",                               "TIR-CACTA",
    tp == "hat_tir_transposon",                                 "TIR-hAT",
    tp %chin% c("l1_line_retrotransposon","rte_line_retrotransposon","line_element"),
    "LINE",
    tp %chin% c("knob","centromeric_repeat","subtelomere","rdna_intergenic_spacer_element"),
    "Satellites",
    tp %chin% c("mutator_tir_transposon","tc1_mariner_tir_transposon",
                "repeat_region","target_site_duplication","low_complexity"),
    "Other",
    default = "Other"
  )
}

# TE GFF3 → GRanges with class10 from col3 (type)
gff3_to_te_gr <- function(path){
  dt <- .read_gff3_cols(path)
  
  # require seqid, type, start, end present and valid
  # coerce start/end safely
  suppressWarnings({
    v4 <- as.integer(dt$V4)
    v5 <- as.integer(dt$V5)
  })
  keep <- !is.na(dt$V1) & !is.na(dt$V3) & !is.na(v4) & !is.na(v5) & (v4 <= v5)
  dt   <- dt[keep]
  if (!nrow(dt)) stop("No valid rows with (seqid,type,start,end) in ", basename(path))
  
  dt[, `:=`(
    chr   = norm_chr(V1),
    type  = tolower(trimws(V3)),
    start = v4,
    end   = v5
  )]
  
  gr <- GRanges(seqnames = dt$chr,
                ranges   = IRanges(dt$start, dt$end),
                type     = dt$type)
  
  cls <- .map_type_to_class10(mcols(gr)$type)
  mcols(gr)$class10 <- factor(cls, levels = names(pal_attr))
  gr
}

gr_te_full <- gff3_to_te_gr(file_te)

# Keep only seqlevels present in non-centromeric genome, then intersect
common_seq   <- intersect(seqlevels(gr_te_full), seqlevels(gr_genome_nc))
gr_te_full   <- keepSeqlevels(gr_te_full, common_seq, pruning.mode = "coarse")
gr_genome_nc <- keepSeqlevels(gr_genome_nc, common_seq, pruning.mode = "coarse")


hits_te  <- findOverlaps(gr_te_full, gr_genome_nc)

# intersect and carry class labels from gr_te_full onto the intersected pieces
gr_te_nc <- pintersect(gr_te_full[queryHits(hits_te)],
                       gr_genome_nc[subjectHits(hits_te)])
mcols(gr_te_nc)$class10 <- mcols(gr_te_full)$class10[ queryHits(hits_te) ]

# save the class labels of the PIECES before reducing
cls_piece <- mcols(gr_te_nc)$class10

# reduce overlapping pieces and assign the majority class using the piece indices
gr_te_nc <- reduce(gr_te_nc, with.revmap = TRUE)
mcols(gr_te_nc)$class10 <- factor(
  sapply(mcols(gr_te_nc)$revmap, function(ix){
    if (!length(ix)) return("Other")
    names(sort(table(cls_piece[ix]), decreasing = TRUE))[1]
  }),
  levels = names(pal_attr)
)
mcols(gr_te_nc)$revmap <- NULL  # clean up

# Report coverage
total_nc_bp <- sum(width(gr_genome_nc))
te_nc_bp    <- sum(width(gr_te_nc))
cat("Non-centromeric genome (v5):", format(total_nc_bp, big.mark=","), "bp\n")
cat("TE bp in that space        :", format(te_nc_bp,    big.mark=","), "bp\n")
cat(sprintf("Fraction TE (bp)         : %.2f %%\n\n", 100 * te_nc_bp / total_nc_bp))

# ── 5) Read v5 indels + restrict to non-centromeric seqlevels ───────────────
gr_small  <- bed_to_gr(file_sml)
gr_medium <- bed_to_gr(file_med)
gr_large  <- bed_to_gr(file_lrg)

restrict_to_nc <- function(gr) {
  keepSeqlevels(gr, seqlevels(gr_genome_nc), pruning.mode = "coarse")
}
gr_small  <- restrict_to_nc(gr_small)
gr_medium <- restrict_to_nc(gr_medium)
gr_large  <- restrict_to_nc(gr_large)

# ── 6) Event-level TE overlap fractions (unchanged calculation) ──────────────
frac_in_te <- function(indel_gr, te_mask) {
  n_total <- length(indel_gr)
  n_hit   <- length(unique(queryHits(findOverlaps(indel_gr, te_mask))))
  list(total = n_total, in_te = n_hit,
       frac = if (n_total) n_hit / n_total else NA_real_)
}
tbl_frac <- rbindlist(list(
  Small  = frac_in_te(gr_small,  gr_te_nc),
  Medium = frac_in_te(gr_medium, gr_te_nc),
  Large  = frac_in_te(gr_large,  gr_te_nc)
), idcol = "size")
cat("Event-level TE overlap (non-centromeric, v5):\n")
print(tbl_frac[, .(size, total_indels = total, indels_in_TE = in_te,
                   fraction = sprintf("%.2f %%", 100*frac))], row.names = FALSE)

# ── 7) Classify medium/large indels by NEW v5 TE class (longest-overlap wins) ─
classify_hits_v5 <- function(indel_gr, te_gr) {
  ov <- findOverlaps(indel_gr, te_gr, ignore.strand = TRUE)
  if (!length(ov)) return(data.table(class10 = factor(levels = levels(mcols(te_gr)$class10))))
  ov_len <- width(pintersect(indel_gr[queryHits(ov)],
                             te_gr[subjectHits(ov)]))
  dt <- data.table(indel = queryHits(ov),
                   te    = subjectHits(ov),
                   ovlen = ov_len)
  dt <- dt[ dt[, .I[which.max(ovlen)], by = indel]$V1 ]
  data.table(class10 = mcols(te_gr)$class10[ dt$te ])
}

medium_cls <- classify_hits_v5(gr_medium, gr_te_nc)[ , .N, by = class10]
large_cls  <- classify_hits_v5(gr_large,  gr_te_nc)[ , .N, by = class10]

medium_cls[ , size := "Medium"]
large_cls [ , size := "Large"]
cls_tbl <- rbind(medium_cls, large_cls, fill = TRUE)
cls_tbl[is.na(class10), class10 := factor("Other", levels = names(pal_attr))]
cls_tbl[is.na(N), N := 0L]

totals <- data.table(
  size  = c("Medium","Large"),
  total = c(length(gr_medium), length(gr_large))
)
cls_tbl <- merge(cls_tbl, totals, by = "size")
cls_tbl[ , fraction := sprintf("%.2f %%", 100 * N / total) ]
setorder(cls_tbl, size, -N)

cat("\nMedium / Large indels by v5 TE class (non-centromeric):\n")
print(cls_tbl[, .(size, class = as.character(class10), indels = N, fraction)], row.names = FALSE)

# ── 8) Size-frequency histograms (by TE class) — robust class labelling ─────
pal_levels <- names(pal_attr)  # enforce these labels everywhere

# Build per-event length table with TE class for Medium/Large
len_table_v5 <- function(indel_gr, te_gr, size_label) {
  ov <- findOverlaps(indel_gr, te_gr, ignore.strand = TRUE)
  if (!length(ov)) {
    return(data.table(size = character(0),
                      class10 = factor(character(0), levels = pal_levels),
                      length = numeric(0)))
  }
  ov_len <- width(pintersect(indel_gr[queryHits(ov)], te_gr[subjectHits(ov)]))
  dt <- data.table(indel = queryHits(ov),
                   te    = subjectHits(ov),
                   ovlen = ov_len)
  # keep longest-overlap TE per indel
  dt <- dt[ dt[, .I[which.max(ovlen)], by = indel]$V1 ]
  
  # extract TE class labels, coerce to clean palette levels
  cls_chr <- as.character(mcols(te_gr)$class10[ dt$te ])
  cls_chr[is.na(cls_chr) | !(cls_chr %in% pal_levels)] <- "Other"
  
  data.table(
    size    = size_label,
    class10 = factor(cls_chr, levels = pal_levels),
    length  = width(indel_gr)[ dt$indel ]
  )
}

len_med <- len_table_v5(gr_medium, gr_te_nc, "Medium")
len_lrg <- len_table_v5(gr_large,  gr_te_nc, "Large")

# Histogram helper (enforce levels + limits so colors always map)
make_hist_attr <- function(df, size_label, bin_w) {
  dat <- df[size == size_label]
  # make sure factor levels match palette; drop empties for legend %
  dat[, class10 := factor(as.character(class10), levels = pal_levels)]
  present <- levels(droplevels(dat$class10))
  
  # legend with percentages for present classes only
  counts <- dat[, .N, by = class10][class10 %in% present]
  total  <- sum(counts$N)
  counts[, pct := sprintf("%.1f%%", 100 * N / total)]
  legend_labels <- setNames(paste0(as.character(counts$class10), " (", counts$pct, ")"),
                            as.character(counts$class10))
  
  ggplot(dat, aes(x = length, fill = class10, colour = class10)) +
    geom_histogram(binwidth = bin_w, position = "stack",
                   linewidth = .25, alpha = .55) +
    scale_fill_manual(values = pal_attr,
                      breaks = present,
                      limits = pal_levels,   # explicit limits tie scale to palette
                      labels = legend_labels,
                      name   = "TE class",
                      drop   = TRUE) +
    scale_colour_manual(values = pal_attr,
                        breaks = present,
                        limits = pal_levels,
                        guide  = "none",
                        drop   = TRUE) +
    scale_x_continuous("InDel length (bp)", breaks = scales::pretty_breaks(6)) +
    scale_y_continuous("Count", labels = scales::comma_format()) +
    ggtitle(paste(size_label, "InDels by TE class")) +
    coord_cartesian(clip = "off") +
    theme_pub(base_size = 12) +
    theme(legend.title = element_text(size = 9),
          legend.text  = element_text(size = 8),
          legend.spacing.y = unit(2, "pt"))
}

p_hist_medium <- make_hist_attr(len_med, "Medium", bin_w = 5)
p_hist_large  <- make_hist_attr(len_lrg, "Large",  bin_w = 100)

add_nonTE <- function(indel_gr, te_gr, len_tbl, size_lbl) {
  # which indels overlap any TE?
  hit_idx <- unique(queryHits(findOverlaps(indel_gr, te_gr)))
  non_idx <- setdiff(seq_along(indel_gr), hit_idx)
  
  # TE rows come directly from len_tbl (these are the overlapped ones)
  te_dt <- data.table(
    size    = size_lbl,
    class10 = rep("TE", nrow(len_tbl)),
    length  = len_tbl$length
  )
  
  # Non-TE rows are the remaining indels
  non_dt <- if (length(non_idx)) {
    data.table(
      size    = size_lbl,
      class10 = rep("Non-TE", length(non_idx)),
      length  = width(indel_gr)[non_idx]
    )
  } else {
    data.table(size = character(0), class10 = character(0), length = numeric(0))
  }
  
  out <- rbind(te_dt, non_dt, use.names = TRUE)
  out[, class10 := factor(class10, levels = c("TE","Non-TE"))]
  out[]
}

len_med_all <- add_nonTE(gr_medium, gr_te_nc, len_med, "Medium")
len_lrg_all <- add_nonTE(gr_large,  gr_te_nc, len_lrg, "Large")

make_hist_all_attr <- function(df, size_label, bin_w) {
  dat <- df[size == size_label]
  counts <- dat[, .N, by = class10]
  total  <- sum(counts$N)
  counts[, pct := sprintf("%.1f%%", 100 * N / total)]
  legend_labels <- setNames(paste0(as.character(counts$class10), " (", counts$pct, ")"),
                            as.character(counts$class10))
  
  ggplot(dat, aes(x = length, fill = class10, colour = class10)) +
    geom_histogram(binwidth = bin_w, position = "stack",
                   linewidth = .25, alpha = .60) +
    scale_fill_manual(values = pal2_attr, labels = legend_labels, name = NULL) +
    scale_colour_manual(values = pal2_attr, guide = "none") +
    scale_x_continuous("InDel length (bp)", breaks = pretty_breaks(6)) +
    scale_y_continuous("Count", labels = comma_format()) +
    ggtitle(paste(size_label, "InDels: TE vs Non-TE")) +
    coord_cartesian(clip = "off") +
    theme_pub(base_size = 12) +
    theme(legend.position = "right",
          legend.text = element_text(size = 8),
          legend.key.height = unit(0.4, "cm"),
          plot.title = element_text(hjust = .5, face = "bold"))
}

p_med_all <- make_hist_all_attr(len_med_all, "Medium", bin_w = 10)
p_lrg_all <- make_hist_all_attr(len_lrg_all, "Large",  bin_w = 100)

# ── 9) (Optional) motif-based panels (RepeatMasker .out) ─────────────────────
# Point to your v5 RepeatMasker output:
file_motif <- "Zm-B73-REFERENCE-NAM-5.0.motif.out"

# Robust reader for RepeatMasker .out → GRanges of Simple_repeat
read_repeatmasker_simple_repeats <- function(path) {
  if (!file.exists(path)) return(NULL)
  dt <- tryCatch(
    data.table::fread(path, skip = 2, header = FALSE, fill = TRUE, data.table = TRUE),
    error = function(e) NULL
  )
  if (is.null(dt) || !nrow(dt)) return(NULL)
  nC <- ncol(dt); if (nC < 14) return(NULL)
  as_chr <- function(x) { x <- as.character(x); x }
  as_int <- function(x) { suppressWarnings(as.integer(gsub("[()]", "", x))) }
  seqid <- as_chr(dt[[5]]); begin <- as_int(dt[[6]]); end <- as_int(dt[[7]])
  rep_col <- if (nC >= 15) 10L else 9L; class_col <- rep_col + 1L
  rpt <- as_chr(dt[[rep_col]]); class <- as_chr(dt[[class_col]])
  keep <- !is.na(class) & grepl("^\\s*Simple_repeat\\s*$", class, ignore.case = TRUE)
  if (!any(keep)) return(NULL)
  GRanges(seqnames = norm_chr(seqid[keep]),
          ranges   = IRanges(start = begin[keep], end = end[keep]),
          motif    = rpt[keep])
}

# placeholders
plot_hist_flag  <- NULL  # Small: Motif vs Non-motif
plot_hist_motif <- NULL  # Small: by motif
p_med_all       <- NULL  # Medium: Motif vs Non-motif (panel B)
p_hist_medium_motif <- NULL  # Medium: by motif (panel E)

motif_gr_all <- read_repeatmasker_simple_repeats(file_motif)
if (!is.null(motif_gr_all)) {
  motif_gr_all <- keepSeqlevels(motif_gr_all, seqlevels(gr_genome_nc), pruning.mode = "coarse")
  motif_gr_all <- motif_gr_all[ width(motif_gr_all) <= 100 ]  # focus on short SSRs
  ov_nc <- findOverlaps(motif_gr_all, gr_genome_nc)
  motif_nc <- if (length(ov_nc)) {
    out <- pintersect(motif_gr_all[queryHits(ov_nc)], gr_genome_nc[subjectHits(ov_nc)])
    mcols(out)$motif <- mcols(motif_gr_all)$motif[queryHits(ov_nc)]
    out
  } else motif_gr_all[0]
  
  # Helper: annotate by longest-overlap motif (else "Non-motif")
  annotate_by_motif <- function(indel_gr, motif_gr) {
    ov <- findOverlaps(indel_gr, motif_gr, ignore.strand = TRUE)
    lab <- rep("Non-motif", length(indel_gr))
    if (length(ov)) {
      ov_len <- width(pintersect(indel_gr[queryHits(ov)], motif_gr[subjectHits(ov)]))
      dt <- data.table(indel = queryHits(ov),
                       motif = mcols(motif_gr)$motif[subjectHits(ov)],
                       ovlen = ov_len)
      dt <- dt[ dt[, .I[which.max(ovlen)], by = indel]$V1 ]
      lab[dt$indel] <- dt$motif
    }
    data.table(length = width(indel_gr),
               motif  = lab,
               group  = fifelse(lab == "Non-motif", "Non-motif", "Motif"))
  }
  
  ## ── Small-indel panels (A & D) ────────────────────────────────────────────
  len_small_dt <- annotate_by_motif(gr_small, motif_nc)
  pal_motifFlag <- c(`Motif` = "#3182bd", `Non-motif` = "#bdbdbd")
  
  # A) Small: Motif vs Non-motif
  {
    df <- len_small_dt[, .(length, group)]
    counts <- df[, .N, by = group]; total <- sum(counts$N)
    counts[, pct := sprintf("%.1f%%", 100 * N / total)]
    legend_labels <- setNames(paste0(counts$group, " (", counts$pct, ")"), counts$group)
    plot_hist_flag <- ggplot(df, aes(x = length, fill = group, colour = group)) +
      geom_histogram(binwidth = 1, position = "stack", linewidth = .2, alpha = .65) +
      scale_fill_manual(values = pal_motifFlag, labels = legend_labels, name = NULL) +
      scale_colour_manual(values = pal_motifFlag, guide = "none") +
      scale_x_continuous("InDel length (bp)", breaks = scales::pretty_breaks(6)) +
      scale_y_continuous("Count", labels = scales::comma_format()) +
      ggtitle("Small InDels by Motif hit / Non-motif") +
      theme_bw(base_size = 12) +
      theme(panel.grid.major = element_line(colour = "grey90", linewidth = .3),
            panel.grid.minor = element_blank(),
            axis.title = element_text(face = "bold"),
            plot.title = element_text(hjust = .5, face = "bold"),
            legend.position = "right",
            legend.text = element_text(size = 8))
  }
  
  # D) Small: by motif (top-8 + Other)
  {
    df <- len_small_dt[motif != "Non-motif", .(length, motif)]
    if (nrow(df)) {
      counts <- df[, .N, by = motif][order(-N)]; total <- sum(counts$N)
      counts[, pct := sprintf("%.1f%%", 100 * N / total)]
      top8 <- head(counts$motif, 8)
      df[!(motif %in% top8), motif := "Other"]
      motif_levels <- unique(c(sort(top8), "Other"))
      df$motif <- factor(df$motif, levels = motif_levels)
      motif_cols <- setNames(viridis::viridis(length(motif_levels), option = "C"), motif_levels)
      legend_labels <- setNames(paste0(counts$motif, " (", counts$pct, ")"), counts$motif)
      legend_labels <- legend_labels[names(legend_labels) %in% motif_levels]
      plot_hist_motif <- ggplot(df, aes(x = length, fill = motif, colour = motif)) +
        geom_histogram(binwidth = 1, position = "stack", linewidth = .2, alpha = .7) +
        scale_fill_manual(values = motif_cols, labels = legend_labels, name = "Motif") +
        scale_colour_manual(values = motif_cols, guide = "none") +
        scale_x_continuous("InDel length (bp)", breaks = scales::pretty_breaks(6)) +
        scale_y_continuous("Count", labels = scales::comma_format()) +
        ggtitle("Small InDels by Motif hit") +
        theme_bw(base_size = 12) +
        theme(panel.grid.major = element_line(colour = "grey90", linewidth = .3),
              panel.grid.minor = element_blank(),
              axis.title = element_text(face = "bold"),
              plot.title = element_text(hjust = .5, face = "bold"),
              legend.position = "right",
              legend.text = element_text(size = 7),
              legend.title = element_text(size = 8))
    } else {
      plot_hist_motif <- ggplot() + theme_void() + ggtitle("Small Motif breakdown (no motif overlaps)")
    }
  }
  
  ## ── Medium panels: replace TE with Motif logic (B & E) ────────────────────
  # B) Medium: Motif vs Non-motif (replaces previous TE vs Non-TE panel)
  medium_flag_dt <- annotate_by_motif(gr_medium, motif_nc)[,
                                                           .(size = "Medium",
                                                             flag = factor(ifelse(motif == "Non-motif", "Non-motif", "Motif"),
                                                                           levels = c("Motif","Non-motif")),
                                                             length)]
  countsM <- medium_flag_dt[, .N, by = flag]; totalM <- sum(countsM$N)
  countsM[, pct := sprintf("%.1f%%", if (totalM) 100 * N / totalM else 0)]
  legend_labelsM <- setNames(paste0(as.character(countsM$flag), " (", countsM$pct, ")"),
                             as.character(countsM$flag))
  pal2_motif <- c(`Motif` = "#3182bd", `Non-motif` = "#bdbdbd")
  p_med_all <- ggplot(medium_flag_dt, aes(x = length, fill = flag, colour = flag)) +
    geom_histogram(binwidth = 10, position = "stack", linewidth = .25, alpha = .60) +
    scale_fill_manual(values = pal2_motif, labels = legend_labelsM, name = NULL) +
    scale_colour_manual(values = pal2_motif, guide = "none") +
    scale_x_continuous("InDel length (bp)", breaks = scales::pretty_breaks(6)) +
    scale_y_continuous("Count", labels = scales::comma_format()) +
    ggtitle("Medium InDels: Motif vs Non-motif") +
    coord_cartesian(clip = "off") +
    theme_pub(base_size = 12) +
    theme(legend.position = "right",
          legend.text = element_text(size = 8),
          legend.key.height = unit(0.4, "cm"),
          plot.title = element_text(hjust = .5, face = "bold"))
  
  # E) Medium: by motif (top-8 + Other)  ← this will replace the old TE-class panel
  {
    dfM <- medium_flag_dt[flag == "Motif", .(length)]
    # Recover per-event motif labels for Motif hits
    med_anno <- annotate_by_motif(gr_medium, motif_nc)
    dfM <- med_anno[motif != "Non-motif", .(length, motif)]
    if (nrow(dfM)) {
      counts <- dfM[, .N, by = motif][order(-N)]; total <- sum(counts$N)
      counts[, pct := sprintf("%.1f%%", 100 * N / total)]
      top8 <- head(counts$motif, 8)
      dfM[!(motif %in% top8), motif := "Other"]
      motif_levels <- unique(c(sort(top8), "Other"))
      dfM$motif <- factor(dfM$motif, levels = motif_levels)
      motif_cols <- setNames(viridis::viridis(length(motif_levels), option = "C"), motif_levels)
      legend_labels <- setNames(paste0(counts$motif, " (", counts$pct, ")"), counts$motif)
      legend_labels <- legend_labels[names(legend_labels) %in% motif_levels]
      p_hist_medium_motif <- ggplot(dfM, aes(x = length, fill = motif, colour = motif)) +
        geom_histogram(binwidth = 5, position = "stack", linewidth = .25, alpha = .7) +
        scale_fill_manual(values = motif_cols, labels = legend_labels, name = "Motif") +
        scale_colour_manual(values = motif_cols, guide = "none") +
        scale_x_continuous("InDel length (bp)", breaks = scales::pretty_breaks(6)) +
        scale_y_continuous("Count", labels = scales::comma_format()) +
        ggtitle("Medium InDels by Motif hit") +
        theme_pub(base_size = 12) +
        theme(legend.title = element_text(size = 9),
              legend.text  = element_text(size = 8),
              legend.spacing.y = unit(2, "pt"))
    } else {
      p_hist_medium_motif <- ggplot() + theme_void() + ggtitle("Medium Motif breakdown (no motif overlaps)")
    }
    }
  
  # Optional console audit
  ovM <- findOverlaps(gr_medium, motif_nc, ignore.strand = TRUE)
  if (length(ovM) && "motif" %in% names(mcols(motif_nc))) {
    topM <- sort(table(mcols(motif_nc)$motif[subjectHits(ovM)]), decreasing = TRUE)
    cat("\nTop Medium-overlapping motifs (head):\n"); print(head(topM, 10))
  }
  
} else {
  plot_hist_flag  <- ggplot() + theme_void() + ggtitle("Small motif panel (motif .out not found)")
  plot_hist_motif <- ggplot() + theme_void() + ggtitle("Small motif breakdown (motif .out not found)")
  if (!exists("p_med_all")) p_med_all <- ggplot() + theme_void() + ggtitle("Medium panel (motif .out not found)")
  if (!exists("p_hist_medium_motif")) p_hist_medium_motif <- ggplot() + theme_void() + ggtitle("Medium by motif (motif .out not found)")
}

# ── 10) Save individual histograms (same sizes as before) ────────────────────
# (keep TE-class exports intact)
ggsave("Medium_indel_size_hist_by_TEclass_attr.png",
       p_hist_medium, width = 18, height = 10, units = "cm", dpi = 600)
ggsave("Large_indel_size_hist_by_TEclass_attr.png",
       p_hist_large,  width = 18, height = 10, units = "cm", dpi = 600)

# New motif-based medium exports
ggsave("Medium_indel_size_hist_Motif_vs_NonMotif.png",
       p_med_all, width = 18, height = 10, units = "cm", dpi = 600)
ggsave("Medium_indel_size_hist_by_Motif.png",
       p_hist_medium_motif, width = 18, height = 10, units = "cm", dpi = 600)

ggsave("Large_indel_size_hist_TEvsNonTE.png",
       p_lrg_all,  width = 18, height = 10, units = "cm", dpi = 600)

if (!is.null(plot_hist_flag)) {
  ggsave("Small_indel_Motif_vs_NonMotif.png",
         plot_hist_flag, width = 16, height = 9, units = "cm", dpi = 600)
}
if (!is.null(plot_hist_motif)) {
  ggsave("Small_indel_by_Motif.png",
         plot_hist_motif, width = 18, height = 10, units = "cm", dpi = 600)
}

message("✓  Small (motif), Medium (motif), and Large (TE) panels saved.")

# ── 11) Composite 2×3 panel with tags A–F (B & E now motif-based) ───────────
# Top row: (A) Small Motif vs Non-motif   (B) Medium Motif vs Non-motif   (C) Large TE vs Non-TE
# Bottom:  (D) Small by motif             (E) Medium by motif             (F) Large by TE class

if (is.null(plot_hist_flag))   plot_hist_flag  <- ggplot() + theme_void() + ggtitle("Small motif panel (no motif file)")
if (is.null(plot_hist_motif))  plot_hist_motif <- ggplot() + theme_void() + ggtitle("Small motif breakdown (no motif file)")
if (is.null(p_hist_medium_motif)) p_hist_medium_motif <- ggplot() + theme_void() + ggtitle("Medium by motif (no motif file)")

top_row <- plot_hist_flag + labs(tag = "A") | p_med_all + labs(tag = "B") | p_lrg_all + labs(tag = "C")
bot_row <- plot_hist_motif + labs(tag = "D") | p_hist_medium_motif + labs(tag = "E") | p_hist_large + labs(tag = "F")

combined <- (top_row) / (bot_row) +
  plot_layout(heights = c(1,1), widths = c(1,1,1), guides = "keep")

combined <- combined &
  theme(plot.tag.position = c(0.015, 0.95),
        plot.tag = element_text(face = "bold", size = 20))

ggsave("Figure_all_indel_panels.png",
       combined, width = 25, height = 12, units = "in", dpi = 600, bg = "white")

message("✓  All six panels saved → Figure_all_indel_panels.png")

# =============================================================================
# EXTRA (ADD-ON ONLY; does NOT modify the original script):
# Plot 1 (A–F):  A–C = TE overlap fraction (Small/Medium/Large)
#               D–F = TE class composition (Small/Medium/Large)
# Plot 2 (A–D): Motif panels for Small + Medium (Motif vs Non-motif; by motif)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(viridis)
})

stopifnot(exists("gr_small"), exists("gr_medium"), exists("gr_large"), exists("gr_te_nc"))
stopifnot(exists("pal2_attr"), exists("pal_attr"), exists("theme_pub"))
stopifnot(exists("classify_hits_v5"))  # defined in your script

# -----------------------------
# Plot 1: TE overlap fraction
# -----------------------------
make_te_fraction_panel <- function(indel_gr, te_gr, size_label, binw = 1L) {
  hit <- overlapsAny(indel_gr, te_gr, ignore.strand = TRUE)
  dt  <- data.table(
    group = factor(ifelse(hit, "TE", "Non-TE"), levels = c("TE","Non-TE"))
  )[, .N, by = group]
  dt[, pct := 100 * N / sum(N)]
  dt[, lab := sprintf("%s\n(n=%s)", sprintf("%.1f%%", pct), format(N, big.mark=","))]
  
  ggplot(dt, aes(x = group, y = pct, fill = group)) +
    geom_col(width = 0.7, colour = "black", linewidth = 0.25, alpha = 0.75) +
    geom_text(aes(label = lab), vjust = -0.35, size = 3.5) +
    scale_fill_manual(values = pal2_attr, name = NULL) +
    scale_y_continuous("Fraction of indels overlapping TE (%)",
                       limits = c(0, 100),
                       breaks = seq(0, 100, 20),
                       expand = expansion(mult = c(0, 0.08))) +
    ggtitle(paste0(size_label, ": TE overlap fraction")) +
    theme_pub(base_size = 12) +
    theme(legend.position = "none")
}

# -----------------------------
# Plot 1: TE class composition
# -----------------------------
make_te_class_panel <- function(indel_gr, te_gr, size_label) {
  cls <- classify_hits_v5(indel_gr, te_gr)
  # classify_hits_v5 returns a dt with class10 column for indels that overlap TE
  if (!nrow(cls)) {
    return(ggplot() + theme_void() + ggtitle(paste0(size_label, ": TE class (no TE-overlaps)")))
  }
  
  dt <- cls[, .N, by = class10]
  # enforce full palette levels (10 classes) so colors stay fixed
  dt[, class10 := factor(as.character(class10), levels = names(pal_attr))]
  dt <- dt[!is.na(class10)]
  dt <- dt[order(-N)]
  dt[, pct := 100 * N / sum(N)]
  dt[, lab := sprintf("%.1f%%", pct)]
  
  ggplot(dt, aes(x = class10, y = pct, fill = class10)) +
    geom_col(width = 0.85, colour = "black", linewidth = 0.2, alpha = 0.80) +
    geom_text(aes(label = lab), vjust = -0.30, size = 3.1) +
    scale_fill_manual(values = pal_attr, limits = names(pal_attr), name = "TE class") +
    scale_y_continuous("Composition among TE-overlapping indels (%)",
                       breaks = pretty_breaks(6),
                       expand = expansion(mult = c(0, 0.08))) +
    scale_x_discrete(NULL) +
    ggtitle(paste0(size_label, ": TE class composition")) +
    theme_pub(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
      legend.position = "none"
    )
}

p1A <- make_te_fraction_panel(gr_small,  gr_te_nc, "Small")
p1B <- make_te_fraction_panel(gr_medium, gr_te_nc, "Medium")
p1C <- make_te_fraction_panel(gr_large,  gr_te_nc, "Large")

p1D <- make_te_class_panel(gr_small,  gr_te_nc, "Small")
p1E <- make_te_class_panel(gr_medium, gr_te_nc, "Medium")
p1F <- make_te_class_panel(gr_large,  gr_te_nc, "Large")

plot1 <- (p1A | p1B | p1C) / (p1D | p1E | p1F) +
  plot_annotation(tag_levels = "A",
                  title = "Plot 1 — TE overlap fractions (A–C) and TE class composition (D–F)")

plot1 <- plot1 & theme(plot.tag = element_text(face = "bold", size = 18))

ggsave("Plot1_TE_overlap_fraction_and_TEclass_v5.png",
       plot1, width = 18, height = 10, units = "in", dpi = 600, bg = "white")
ggsave("Plot1_TE_overlap_fraction_and_TEclass_v5.pdf",
       plot1, width = 18, height = 10, units = "in", bg = "white")

message("✅ Wrote: Plot1_TE_overlap_fraction_and_TEclass_v5.(png|pdf)")


# =============================================================================
# Plot 2 — Motif panels for Small + Medium
#   A: Small Motif vs Non-motif
#   B: Medium Motif vs Non-motif
#   C: Small by motif (top8 + Other)
#   D: Medium by motif (top8 + Other)
# =============================================================================

# ---- RepeatMasker .out → GRanges(Simple_repeat) (robust) ----
# If your script already defined file_motif and/or read_repeatmasker_simple_repeats,
# this will still work without changing them.
if (!exists("file_motif") || is.null(file_motif)) {
  file_motif <- "Zm-B73-REFERENCE-NAM-5.0.motif.out"
}

read_repeatmasker_simple_repeats_addon <- function(path) {
  if (!file.exists(path)) return(NULL)
  dt <- tryCatch(
    data.table::fread(path, skip = 2, header = FALSE, fill = TRUE, data.table = TRUE),
    error = function(e) NULL
  )
  if (is.null(dt) || !nrow(dt) || ncol(dt) < 14) return(NULL)
  
  as_chr <- function(x) as.character(x)
  as_int <- function(x) suppressWarnings(as.integer(gsub("[()]", "", as.character(x))))
  
  seqid <- as_chr(dt[[5]])
  begin <- as_int(dt[[6]])
  end   <- as_int(dt[[7]])
  rep_col   <- if (ncol(dt) >= 15) 10L else 9L
  class_col <- rep_col + 1L
  
  rpt   <- as_chr(dt[[rep_col]])
  klass <- as_chr(dt[[class_col]])
  
  keep <- !is.na(klass) & grepl("^\\s*Simple_repeat\\s*$", klass, ignore.case = TRUE)
  if (!any(keep)) return(NULL)
  
  GRanges(
    seqnames = norm_chr(seqid[keep]),
    ranges   = IRanges(start = begin[keep], end = end[keep]),
    motif    = rpt[keep]
  )
}

# Need gr_genome_nc from your script to clip motifs to non-centromeric space
stopifnot(exists("gr_genome_nc"))

motif_gr_all <- read_repeatmasker_simple_repeats_addon(file_motif)
if (is.null(motif_gr_all)) {
  warning("Motif .out not found or no Simple_repeat entries; skipping Plot 2.")
} else {
  motif_gr_all <- keepSeqlevels(motif_gr_all, seqlevels(gr_genome_nc), pruning.mode = "coarse")
  motif_gr_all <- motif_gr_all[width(motif_gr_all) <= 100]  # keep short SSRs (same logic)
  ov_nc <- findOverlaps(motif_gr_all, gr_genome_nc)
  motif_nc <- if (length(ov_nc)) {
    out <- pintersect(motif_gr_all[queryHits(ov_nc)], gr_genome_nc[subjectHits(ov_nc)])
    mcols(out)$motif <- mcols(motif_gr_all)$motif[queryHits(ov_nc)]
    out
  } else motif_gr_all[0]
  
  annotate_by_motif_addon <- function(indel_gr, motif_gr) {
    ov <- findOverlaps(indel_gr, motif_gr, ignore.strand = TRUE)
    lab <- rep("Non-motif", length(indel_gr))
    if (length(ov)) {
      ov_len <- width(pintersect(indel_gr[queryHits(ov)], motif_gr[subjectHits(ov)]))
      dt <- data.table(
        indel = queryHits(ov),
        motif = mcols(motif_gr)$motif[subjectHits(ov)],
        ovlen = ov_len
      )
      dt <- dt[dt[, .I[which.max(ovlen)], by = indel]$V1]
      lab[dt$indel] <- dt$motif
    }
    data.table(length = width(indel_gr),
               motif  = lab,
               group  = fifelse(lab == "Non-motif", "Non-motif", "Motif"))
  }
  
  make_motif_flag_hist <- function(dt_len, title, bin_w) {
    df <- dt_len[, .(length, group = factor(group, levels = c("Motif","Non-motif")))]
    counts <- df[, .N, by = group]
    total  <- sum(counts$N)
    counts[, pct := sprintf("%.1f%%", 100 * N / total)]
    legend_labels <- setNames(paste0(as.character(counts$group), " (", counts$pct, ")"),
                              as.character(counts$group))
    pal_motifFlag <- c(`Motif` = "#3182bd", `Non-motif` = "#bdbdbd")
    
    ggplot(df, aes(x = length, fill = group, colour = group)) +
      geom_histogram(binwidth = bin_w, position = "stack", linewidth = .2, alpha = .65) +
      scale_fill_manual(values = pal_motifFlag, labels = legend_labels, name = NULL) +
      scale_colour_manual(values = pal_motifFlag, guide = "none") +
      scale_x_continuous("InDel length (bp)", breaks = pretty_breaks(6)) +
      scale_y_continuous("Count", labels = comma_format()) +
      ggtitle(title) +
      theme_pub(base_size = 12) +
      theme(legend.position = "right",
            legend.text = element_text(size = 8))
  }
  
  make_motif_by_hist <- function(dt_len, title, bin_w, top_k = 8L) {
    df <- dt_len[motif != "Non-motif", .(length, motif)]
    if (!nrow(df)) return(ggplot() + theme_void() + ggtitle(paste0(title, " (no motif overlaps)")))
    
    counts <- df[, .N, by = motif][order(-N)]
    total  <- sum(counts$N)
    counts[, pct := sprintf("%.1f%%", 100 * N / total)]
    
    top <- head(counts$motif, top_k)
    df[!(motif %in% top), motif := "Other"]
    lev <- unique(c(sort(top), "Other"))
    df[, motif := factor(motif, levels = lev)]
    
    cols <- setNames(viridis::viridis(length(lev), option = "C"), lev)
    legend_labels <- setNames(paste0(as.character(counts$motif), " (", counts$pct, ")"),
                              as.character(counts$motif))
    legend_labels <- legend_labels[names(legend_labels) %in% lev]
    
    ggplot(df, aes(x = length, fill = motif, colour = motif)) +
      geom_histogram(binwidth = bin_w, position = "stack", linewidth = .2, alpha = .70) +
      scale_fill_manual(values = cols, labels = legend_labels, name = "Motif") +
      scale_colour_manual(values = cols, guide = "none") +
      scale_x_continuous("InDel length (bp)", breaks = pretty_breaks(6)) +
      scale_y_continuous("Count", labels = comma_format()) +
      ggtitle(title) +
      theme_pub(base_size = 12) +
      theme(legend.title = element_text(size = 9),
            legend.text  = element_text(size = 8))
  }
  
  small_dt  <- annotate_by_motif_addon(gr_small,  motif_nc)
  medium_dt <- annotate_by_motif_addon(gr_medium, motif_nc)
  
  p2A <- make_motif_flag_hist(small_dt,  "Small InDels: Motif vs Non-motif",  bin_w = 1)
  p2B <- make_motif_flag_hist(medium_dt, "Medium InDels: Motif vs Non-motif", bin_w = 10)
  p2C <- make_motif_by_hist(small_dt,    "Small InDels by Motif hit (top motifs)",  bin_w = 1)
  p2D <- make_motif_by_hist(medium_dt,   "Medium InDels by Motif hit (top motifs)", bin_w = 5)
  
  plot2 <- (p2A | p2B) / (p2C | p2D) +
    plot_annotation(tag_levels = "A",
                    title = "Plot 2 — Motif-associated indels (Small + Medium)")
  plot2 <- plot2 & theme(plot.tag = element_text(face = "bold", size = 18))
  
  ggsave("Plot2_Motif_small_medium_v5.png",
         plot2, width = 18, height = 10, units = "in", dpi = 600, bg = "white")
  ggsave("Plot2_Motif_small_medium_v5.pdf",
         plot2, width = 18, height = 10, units = "in", bg = "white")
  
  message("✅ Wrote: Plot2_Motif_small_medium_v5.(png|pdf)")
}