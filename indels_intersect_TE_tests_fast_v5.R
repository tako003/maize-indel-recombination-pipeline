#!/usr/bin/env Rscript
# =============================================================================
# FAST TE-only enrichment (NO permutation / NO bootstrap)
# Event-wise overlap vs TE, expected from TE base coverage within NC genome.
#
# Tests:
#  (1) Global z-test (score test) stratified by chromosome:
#      Z = sum_chr (X - n*p) / sqrt(sum_chr n*p*(1-p))
#  (2) Chi-square across chromosomes for consistency: sum z_chr^2 ~ chisq(df=k)
#
# Also reports a MIDPOINT sensitivity version (shrink indels to 1 bp center).
#
# Output:
#   v5_TEonly_FAST_enrichment.tsv
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(IRanges)
})

# -------------------------------
# 0) Files
# -------------------------------
file_chrs  <- "B73_chr1-10_size_v5.bed"
file_cent  <- "centromeres_v5.bed"
file_te    <- "Zm-B73-REFERENCE-NAM-5.0.TE.gff3"

file_small <- "indels_1-50bp_all_v5_3col.bed"
file_med   <- "medium_indels_cleaned_v5.bed"
file_large <- "large_indels_cleaned_v5.bed"

# -------------------------------
# 1) Helpers
# -------------------------------
norm_chr <- function(x){
  x <- tolower(as.character(x))
  ifelse(grepl("^chr", x), x, paste0("chr", x))
}
drop_headers <- function(dt) dt[!grepl("^(#|track|browser)", dt[[1]]), ]

bed3_to_gr <- function(path){
  if (!file.exists(path)) stop("Missing file: ", path)
  dt <- fread(path, header=FALSE, sep="\t", showProgress=FALSE)
  dt <- drop_headers(dt)
  if (ncol(dt) < 3) stop("BED <3 cols: ", path)
  dt <- dt[, 1:3]
  setnames(dt, c("chr","start0","end"))
  dt[, chr := norm_chr(chr)]
  gr <- GRanges(seqnames = dt$chr,
                ranges   = IRanges(start = as.integer(dt$start0) + 1L,
                                   end   = as.integer(dt$end)))
  mcols(gr)$event_id <- seq_along(gr)  # stable per BED row
  gr
}

gff3_to_gr <- function(path){
  if (!file.exists(path)) stop("Missing TE GFF3: ", path)
  cmd <- sprintf("grep -v '^#' %s", shQuote(path))
  dt <- fread(cmd = cmd, header = FALSE, sep = "\t", quote = "", fill = TRUE, showProgress = FALSE)
  if (ncol(dt) < 9) stop("TE GFF3 parse failed: expected >=9 columns, got ", ncol(dt))
  dt <- dt[, 1:9]
  setnames(dt, paste0("V", 1:9))
  dt <- dt[!is.na(V4) & !is.na(V5)]
  dt[, `:=`(chr = norm_chr(V1), start = as.integer(V4), end = as.integer(V5))]
  GRanges(seqnames = dt$chr, ranges = IRanges(dt$start, dt$end))
}

# -------------------------------
# 2) Build non-centromeric mask (NC)
# -------------------------------
chrom_dt <- fread(file_chrs, header=FALSE, col.names=c("chr","start0","end"))
chrom_dt[, chr := norm_chr(chr)]
chrom_dt <- chrom_dt[chr %in% paste0("chr", 1:10)]
gr_chrom <- GRanges(seqnames = chrom_dt$chr, ranges = IRanges(1L, chrom_dt$end))

cent_dt <- fread(file_cent, header=FALSE, col.names=c("chr","start0","end"))
cent_dt[, chr := norm_chr(chr)]
cent_dt <- cent_dt[chr %in% paste0("chr", 1:10)]
gr_cent <- GRanges(seqnames = cent_dt$chr,
                   ranges   = IRanges(cent_dt$start0 + 1L, cent_dt$end))

gr_nc <- GenomicRanges::setdiff(gr_chrom, gr_cent)

keep_to_nc <- function(gr){
  if (!length(gr)) return(gr)
  common <- intersect(seqlevels(gr), seqlevels(gr_nc))
  gr     <- keepSeqlevels(gr, common, pruning.mode="coarse")
  ov     <- findOverlaps(gr, gr_nc, ignore.strand=TRUE)
  if (!length(ov)) return(GRanges())
  q <- gr[queryHits(ov)]
  s <- gr_nc[subjectHits(ov)]
  out <- pintersect(q, s)
  mcols(out) <- mcols(q)
  out
}

# -------------------------------
# 3) Load TE + reduce; compute TE coverage fraction per chr in NC
# -------------------------------
gr_te_nc <- keep_to_nc(gff3_to_gr(file_te))
gr_te_nc <- reduce(gr_te_nc, ignore.strand=TRUE)   # speed

# NC length per chr
nc_len <- tapply(width(gr_nc), as.character(seqnames(gr_nc)), sum)
# TE bp within NC per chr (already NC-trimmed + reduced)
te_len <- tapply(width(gr_te_nc), as.character(seqnames(gr_te_nc)), sum)

chr_levels <- paste0("chr", 1:10)
nc_len <- nc_len[chr_levels]; te_len <- te_len[chr_levels]
te_len[is.na(te_len)] <- 0
p_chr <- te_len / nc_len
p_chr[!is.finite(p_chr)] <- NA_real_

# -------------------------------
# 4) Event-wise overlap + fast z-test
# -------------------------------
event_overlap_table <- function(indels, te_reduced, use_midpoint=FALSE){
  if (!length(indels)) return(data.table())
  
  if (use_midpoint) indels_use <- resize(indels, width=1L, fix="center") else indels_use <- indels
  
  # overlap per PIECE
  sel <- findOverlaps(indels_use, te_reduced, ignore.strand=TRUE, select="first")
  dt <- data.table(
    chr      = as.character(seqnames(indels_use)),
    event_id = mcols(indels_use)$event_id,
    hit      = !is.na(sel)
  )
  
  # collapse to EVENT: any piece hits TE?
  evt <- dt[, .(
    chr = chr[1],
    hit = any(hit)
  ), by=event_id]
  
  evt
}

fast_stratified_test <- function(evt_dt, p_chr){
  if (!nrow(evt_dt)) return(list(k=0, Z=NA, pZ=NA, chisq=NA, pchisq=NA,
                                 obs=NA, exp=NA, obs_prop=NA, exp_prop=NA))
  
  tab <- evt_dt[, .(n = .N, x = sum(hit)), by=chr]
  tab[, p := p_chr[chr]]
  tab <- tab[is.finite(p) & p > 0 & p < 1 & n > 0]
  
  if (!nrow(tab)) return(list(k=0, Z=NA, pZ=NA, chisq=NA, pchisq=NA,
                              obs=NA, exp=NA, obs_prop=NA, exp_prop=NA))
  
  tab[, exp := n * p]
  tab[, var := n * p * (1 - p)]
  tab <- tab[var > 0]
  
  # global z
  num <- sum(tab$x - tab$exp)
  den <- sqrt(sum(tab$var))
  Z   <- num / den
  pZ  <- 2 * pnorm(-abs(Z))
  
  # heterogeneity / “is it consistent across chr?”
  z_chr <- (tab$x - tab$exp) / sqrt(tab$var)
  chisq <- sum(z_chr^2)
  pchisq <- pchisq(chisq, df=nrow(tab), lower.tail=FALSE)
  
  list(
    k = nrow(tab),
    Z = Z, pZ = pZ,
    chisq = chisq, pchisq = pchisq,
    obs = sum(tab$x), exp = sum(tab$exp),
    obs_prop = sum(tab$x) / sum(tab$n),
    exp_prop = sum(tab$exp) / sum(tab$n),
    per_chr = tab
  )
}

run_one_size <- function(label, bedfile){
  gr <- keep_to_nc(bed3_to_gr(bedfile))
  
  evt_full <- event_overlap_table(gr, gr_te_nc, use_midpoint=FALSE)
  res_full <- fast_stratified_test(evt_full, p_chr)
  
  evt_mid  <- event_overlap_table(gr, gr_te_nc, use_midpoint=TRUE)
  res_mid  <- fast_stratified_test(evt_mid, p_chr)
  
  data.table(
    Size = label,
    n_events = uniqueN(evt_full$event_id),
    # Full-interval overlap
    obs_prop_eventwise = res_full$obs_prop,
    exp_prop_eventwise = res_full$exp_prop,
    Z = res_full$Z,
    p_two_sided = res_full$pZ,
    chisq_chr = res_full$chisq,
    p_chisq_chr = res_full$pchisq,
    # Midpoint sensitivity
    obs_prop_midpoint = res_mid$obs_prop,
    exp_prop_midpoint = res_mid$exp_prop,
    Z_midpoint = res_mid$Z,
    p_midpoint = res_mid$pZ
  )
}

rows <- rbindlist(list(
  run_one_size("Small",  file_small),
  run_one_size("Medium", file_med),
  run_one_size("Large",  file_large)
), fill=TRUE)

rows[, p_fdr := p.adjust(p_two_sided, method="BH")]
rows[, p_midpoint_fdr := p.adjust(p_midpoint, method="BH")]

fwrite(rows, "v5_TEonly_FAST_enrichment.tsv", sep="\t")
cat("✓ Saved: v5_TEonly_FAST_enrichment.tsv\n")
print(rows)