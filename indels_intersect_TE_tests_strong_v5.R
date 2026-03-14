#!/usr/bin/env Rscript
# =============================================================================
# TE-only strongest test (Permutation + Block Bootstrap; no RF/CO/DSB/MLH3)
#
# Question:
#   "Are indel EVENTS enriched in TE regions more than expected by chance?"
#
# Statistic (event-wise):
#   frac = (# unique indel events that overlap any TE base) / (total events)
#
# Primary test (P-value):
#   Circular permutation of indel ranges within NON-CENTROMERIC (NC) space,
#   separately per chromosome (one random shift per chromosome per replicate).
#   -> preserves widths + within-chr clustering; respects callable genome mask.
#
# Uncertainty (CI on observed frac):
#   Block bootstrap of events in NC space (resample NC blocks within chromosome).
#   -> robust to spatial autocorrelation.
#
# Outputs:
#   v5_TEonly_strong_enrichment.tsv
#   supp_figs/Supp_TEonly_perm_<Size>.png
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(IRanges)
  library(stats)
  library(ggplot2)
})

# -------------------------------
# USER SETTINGS (robust defaults)
# -------------------------------
B_perm   <- 10000L     # permutations per size (increase if you want tighter p)
B_boot   <- 5000L      # bootstrap replicates per size
block_bp <- 50000L     # NC block size for bootstrap (10kb–200kb are common)
seed     <- 1L
ncores   <- 16L        # set to your server cores; mclapply (non-Windows)

dir.create("supp_figs", showWarnings = FALSE)

# -------------------------------
# 0) File paths (B73 v5)
# -------------------------------
file_chrs  <- "B73_chr1-10_size_v5.bed"            # 3-col: chr start0 end
file_cent  <- "centromeres_v5.bed"                 # 3-col: chr start0 end
file_te    <- "Zm-B73-REFERENCE-NAM-5.0.TE.gff3"   # GFF3

file_small <- "indels_1-50bp_all_v5_3col.bed"
file_med   <- "medium_indels_cleaned_v5.bed"
file_large <- "large_indels_cleaned_v5.bed"

# -------------------------------
# 1) Helpers
# -------------------------------
theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) %+replace%
    theme(
      panel.grid.major = element_line(colour = "grey90", linewidth = .3),
      panel.grid.minor = element_blank(),
      panel.border     = element_blank(),
      axis.line        = element_line(colour = "black"),
      axis.title       = element_text(face = "bold"),
      axis.text        = element_text(colour = "black"),
      plot.title       = element_text(face = "bold", hjust = .5, size = rel(1.10))
    )
}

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

# Robust GFF3 reader (skips comment lines)
gff3_to_gr <- function(path){
  if (!file.exists(path)) stop("Missing TE GFF3: ", path)
  cmd <- sprintf("grep -v '^#' %s", shQuote(path))
  dt <- tryCatch(
    fread(cmd = cmd, header = FALSE, sep = "\t", quote = "", fill = TRUE, showProgress = FALSE),
    error = function(e) NULL
  )
  if (is.null(dt) || ncol(dt) < 9) {
    got <- if (is.null(dt)) 0 else ncol(dt)
    stop("TE GFF3 parse failed: expected >=9 cols, got ", got, ". File: ", basename(path))
  }
  dt <- dt[, 1:9]
  setnames(dt, paste0("V", 1:9))
  dt <- dt[!is.na(V4) & !is.na(V5)]
  dt[, `:=`(
    chr   = norm_chr(V1),
    start = as.integer(V4),
    end   = as.integer(V5),
    type  = as.character(V3)
  )]
  GRanges(seqnames = dt$chr, ranges = IRanges(dt$start, dt$end), type = dt$type)
}

# -------------------------------
# 2) Build NC mask (chr1–10 minus centromeres)
# -------------------------------
chrom_dt <- fread(file_chrs, header=FALSE, col.names=c("chr","start0","end"))
chrom_dt[, chr := norm_chr(chr)]
chrom_dt <- chrom_dt[chr %in% paste0("chr", 1:10)]
gr_chrom <- GRanges(seqnames = chrom_dt$chr, ranges = IRanges(1L, chrom_dt$end))

cent_dt <- fread(file_cent, header=FALSE, col.names=c("chr","start0","end"))
cent_dt[, chr := norm_chr(chr)]
cent_dt <- cent_dt[chr %in% paste0("chr", 1:10)]
gr_cent <- GRanges(seqnames = cent_dt$chr, ranges = IRanges(cent_dt$start0 + 1L, cent_dt$end))

gr_nc <- GenomicRanges::setdiff(gr_chrom, gr_cent)

keep_to_nc <- function(gr){
  if (!length(gr)) return(gr)
  common <- intersect(seqlevels(gr), seqlevels(gr_nc))
  gr     <- keepSeqlevels(gr, common, pruning.mode = "coarse")
  ov     <- findOverlaps(gr, gr_nc, ignore.strand=TRUE)
  if (!length(ov)) return(GRanges())
  q <- gr[queryHits(ov)]
  s <- gr_nc[subjectHits(ov)]
  out <- pintersect(q, s)
  mcols(out) <- mcols(q)
  out
}

# -------------------------------
# 3) Load TE + indels; reduce TE for speed
# -------------------------------
gr_te_full <- gff3_to_gr(file_te)
gr_te_nc   <- keep_to_nc(gr_te_full)
gr_te_nc   <- reduce(gr_te_nc, ignore.strand=TRUE)  # major speedup

gr_small <- keep_to_nc(bed3_to_gr(file_small))
gr_med   <- keep_to_nc(bed3_to_gr(file_med))
gr_large <- keep_to_nc(bed3_to_gr(file_large))

# -------------------------------
# 4) NC coordinate map for circular permutation
# -------------------------------
build_nc_map <- function(gr_nc_chr){
  if (!length(gr_nc_chr)) return(NULL)
  gr_nc_chr <- sort(gr_nc_chr)
  segs <- data.table(seg_start = start(gr_nc_chr), seg_end = end(gr_nc_chr))
  segs[, seg_len := seg_end - seg_start + 1L]
  segs[, cum0 := c(0L, cumsum(seg_len)[-.N])]
  segs[, cum1 := cum0 + seg_len - 1L]
  segs
}
nc_by_chr <- split(gr_nc, seqnames(gr_nc))
nc_map <- lapply(nc_by_chr, build_nc_map)

nc_total_len <- function(chr){
  segs <- nc_map[[chr]]
  if (is.null(segs) || !nrow(segs)) return(0L)
  as.integer(sum(segs$seg_len))
}

genome_pos_to_nc <- function(chr, pos){
  segs <- nc_map[[chr]]
  if (is.null(segs) || !nrow(segs)) return(NA_integer_)
  hit <- which(segs$seg_start <= pos & pos <= segs$seg_end)
  if (!length(hit)) return(NA_integer_)
  i <- hit[1]
  as.integer(segs$cum0[i] + (pos - segs$seg_start[i]))
}

nc_pos_to_genome <- function(chr, nc_pos){
  segs <- nc_map[[chr]]
  hit <- which(segs$cum0 <= nc_pos & nc_pos <= segs$cum1)
  i <- hit[1]
  as.integer(segs$seg_start[i] + (nc_pos - segs$cum0[i]))
}

nc_interval_to_genome_ranges <- function(chr, start_nc0, w){
  segs <- nc_map[[chr]]
  if (is.null(segs) || !nrow(segs)) return(IRanges())
  L <- sum(segs$seg_len)
  if (L <= 0) return(IRanges())
  
  s0  <- as.integer(start_nc0 %% L)
  rem <- as.integer(w)
  out <- IRanges()
  cur <- s0
  
  while (rem > 0L){
    hit <- which(segs$cum0 <= cur & cur <= segs$cum1)
    i <- hit[1]
    room <- as.integer(segs$cum1[i] - cur + 1L)
    take <- min(rem, room)
    
    g_start <- nc_pos_to_genome(chr, cur)
    g_end   <- g_start + take - 1L
    out <- c(out, IRanges(g_start, g_end))
    
    rem <- rem - take
    cur <- cur + take
    if (cur >= L) cur <- as.integer(cur %% L)
  }
  out
}

circ_permute_nc <- function(gr){
  if (!length(gr)) return(gr)
  if (is.null(mcols(gr)$event_id)) mcols(gr)$event_id <- seq_along(gr)
  
  sp  <- split(gr, seqnames(gr))
  out <- GRanges()
  
  for (chr in names(sp)){
    gchr <- sp[[chr]]
    Lnc  <- nc_total_len(chr)
    if (!length(gchr) || Lnc <= 0L) next
    
    k <- sample.int(Lnc, 1L) - 1L  # 0..Lnc-1
    
    s_nc <- vapply(start(gchr), \(p) genome_pos_to_nc(chr, p), integer(1))
    w    <- width(gchr)
    
    for (j in seq_along(gchr)){
      if (is.na(s_nc[j])) next
      s2 <- as.integer((s_nc[j] + k) %% Lnc)
      ir <- nc_interval_to_genome_ranges(chr, s2, w[j])
      if (!length(ir)) next
      
      grj <- GRanges(seqnames = chr, ranges = ir)
      mcols(grj)$event_id <- mcols(gchr)$event_id[j]
      out <- c(out, grj)
    }
  }
  out
}

# -------------------------------
# 5) Core statistic + permutation P
# -------------------------------
frac_eventwise_overlap_fast <- function(indels, te_reduced){
  if (!length(indels)) return(NA_real_)
  if (!length(te_reduced)) return(0)
  
  if (is.null(mcols(indels)$event_id)) mcols(indels)$event_id <- seq_along(indels)
  ids_all <- unique(mcols(indels)$event_id)
  
  sel <- findOverlaps(indels, te_reduced, ignore.strand=TRUE, select="first")
  ids_hit <- unique(mcols(indels)$event_id[!is.na(sel)])
  
  length(ids_hit) / length(ids_all)
}

emp_p_two_sided_center <- function(null, obs){
  center  <- median(null, na.rm=TRUE)
  dev_obs <- abs(obs - center)
  dev_null<- abs(null - center)
  (sum(dev_null >= dev_obs, na.rm=TRUE) + 1) / (length(dev_null) + 1)
}

perm_te_enrichment <- function(indels, te_reduced, B, seed, ncores){
  set.seed(seed)
  obs <- frac_eventwise_overlap_fast(indels, te_reduced)
  if (is.na(obs)) return(list(obs=NA, null=numeric(0), p=NA, ci_null=c(NA,NA)))
  
  # parallel permutations (Linux/macOS)
  if (ncores > 1L && .Platform$OS.type != "windows") {
    RNGkind("L'Ecuyer-CMRG")
    null <- unlist(parallel::mclapply(seq_len(B), function(i){
      grb <- circ_permute_nc(indels)
      frac_eventwise_overlap_fast(grb, te_reduced)
    }, mc.cores = ncores), use.names = FALSE)
  } else {
    null <- numeric(B)
    for (b in seq_len(B)){
      grb <- circ_permute_nc(indels)
      null[b] <- frac_eventwise_overlap_fast(grb, te_reduced)
    }
  }
  
  list(
    obs  = obs,
    null = null,
    p    = emp_p_two_sided_center(null, obs),
    ci_null = quantile(null, c(.025, .975), na.rm=TRUE, names=FALSE)
  )
}

plot_perm_hist <- function(null_vals, obs_val, title){
  p_emp <- emp_p_two_sided_center(null_vals, obs_val)
  ggplot(data.frame(x = null_vals), aes(x)) +
    geom_histogram(fill="grey70", colour="grey40", bins=50) +
    geom_vline(xintercept = obs_val, colour="red", linewidth=1) +
    labs(
      title = title,
      x = "Null: fraction of indel events overlapping TE",
      y = "Count",
      subtitle = sprintf("Two-sided empirical P = %.3g", p_emp)
    ) +
    theme_pub()
}

# -------------------------------
# 6) Block bootstrap CI on observed fraction (spatially robust)
# -------------------------------
# Strategy:
#   - Precompute per-event TE overlap indicator (0/1)
#   - Assign each event to an NC-space block by its anchor position
#   - Within each chromosome, resample blocks with replacement
#   - Recompute mean(overlap) across resampled events
block_bootstrap_ci <- function(indels, te_reduced, block_bp, B, seed){
  set.seed(seed)
  if (!length(indels)) return(list(obs=NA_real_, ci=c(NA_real_, NA_real_)))
  
  if (is.null(mcols(indels)$event_id)) mcols(indels)$event_id <- seq_along(indels)
  
  # event TE overlap indicator
  sel <- findOverlaps(indels, te_reduced, ignore.strand=TRUE, select="first")
  ids_te <- unique(mcols(indels)$event_id[!is.na(sel)])
  ids_all <- unique(mcols(indels)$event_id)
  obs <- mean(ids_all %in% ids_te)
  
  # event anchor per chr/event (use min start as anchor)
  dt <- data.table(
    chr = as.character(seqnames(indels)),
    start = start(indels),
    event_id = mcols(indels)$event_id
  )
  evt_anchor <- dt[, .(anchor_start = min(start)), by=.(chr, event_id)]
  evt_anchor[, y := as.integer(event_id %in% ids_te)]
  
  # build NC blocks per chr (tile the NC mask)
  blocks_by_chr <- list()
  ev_by_block   <- list()
  
  for (chr in names(nc_by_chr)){
    segs <- nc_by_chr[[chr]]
    tiles <- unlist(tile(segs, width = block_bp), use.names = FALSE)
    tiles <- tiles[width(tiles) == block_bp]
    if (!length(tiles)) next
    
    blocks_by_chr[[chr]] <- tiles
    
    ev_chr <- evt_anchor[chr == as.character(chr)]
    if (!nrow(ev_chr)) next
    
    # assign events to block by anchor_start
    block_id <- findInterval(ev_chr$anchor_start, start(tiles))
    block_id[block_id < 1L] <- NA_integer_
    block_id[block_id > length(tiles)] <- NA_integer_
    ok <- !is.na(block_id) & ev_chr$anchor_start <= end(tiles)[block_id]
    ev_chr <- ev_chr[ok]
    block_id <- block_id[ok]
    
    # store y values per block
    ev_by_block[[chr]] <- split(ev_chr$y, block_id)
  }
  
  boot <- numeric(B)
  for (b in seq_len(B)){
    y_samp <- integer(0)
    
    for (chr in names(blocks_by_chr)){
      tiles <- blocks_by_chr[[chr]]
      E <- ev_by_block[[chr]]
      if (is.null(E) || !length(tiles)) next
      
      idx <- sample.int(length(tiles), size = length(tiles), replace = TRUE)
      for (ii in idx){
        yy <- E[[as.character(ii)]]
        if (!is.null(yy) && length(yy)) y_samp <- c(y_samp, yy)
      }
    }
    
    boot[b] <- if (!length(y_samp)) NA_real_ else mean(y_samp)
  }
  
  boot <- boot[is.finite(boot)]
  ci <- if (length(boot)) quantile(boot, c(.025, .975), names=FALSE) else c(NA_real_, NA_real_)
  list(obs = obs, ci = ci)
}

# -------------------------------
# 7) Run TE-only for 3 indel sizes
# -------------------------------
sizes <- list(Small=gr_small, Medium=gr_med, Large=gr_large)
rows  <- list()

set.seed(seed)

for (sz in names(sizes)){
  indels <- sizes[[sz]]
  if (!length(indels)) next
  
  sz_i <- match(sz, names(sizes))
  
  # permutation p-value (null distribution)
  pe <- perm_te_enrichment(indels, gr_te_nc, B=B_perm, seed=seed + 1000L*sz_i, ncores=ncores)
  
  # block bootstrap CI for observed statistic
  bb <- block_bootstrap_ci(indels, gr_te_nc, block_bp=block_bp, B=B_boot, seed=seed + 2000L*sz_i)
  
  rows[[length(rows)+1]] <- data.table(
    Size = sz,
    B_perm = B_perm,
    B_boot = B_boot,
    block_bp = block_bp,
    n_indel_ranges = length(indels),
    n_indel_events = length(unique(mcols(indels)$event_id)),
    obs_frac_eventwise = pe$obs,
    obs_ci_boot_lo = bb$ci[1],
    obs_ci_boot_hi = bb$ci[2],
    null_mean = if (length(pe$null)) mean(pe$null) else NA_real_,
    null_sd   = if (length(pe$null)) sd(pe$null) else NA_real_,
    null_ci_lo = pe$ci_null[1],
    null_ci_hi = pe$ci_null[2],
    emp_p_two_sided = pe$p,
    enr_ratio = if (!is.na(pe$obs) && length(pe$null)) pe$obs / mean(pe$null) else NA_real_
  )
  
  if (length(pe$null)){
    p <- plot_perm_hist(pe$null, pe$obs, sprintf("TE enrichment (event-wise) — %s indels", sz))
    ggsave(file.path("supp_figs", sprintf("Supp_TEonly_perm_%s.png", sz)),
           p, width=6, height=4, dpi=300, bg="white")
  }
}

out_dt <- rbindlist(rows, use.names=TRUE, fill=TRUE)
out_dt[, emp_p_fdr := p.adjust(emp_p_two_sided, method="BH")]
fwrite(out_dt, "v5_TEonly_strong_enrichment.tsv", sep="\t")

cat("✓ Saved: v5_TEonly_strong_enrichment.tsv\n")
cat("✓ Saved: supp_figs/Supp_TEonly_perm_<Size>.png\n")