#!/usr/bin/env Rscript
# =============================================================================
# v5 statistical tests for indel ↔ recombination/TE (+ supplement figures)
#  - Enrichment with circular permutation + block bootstrap (+ null hist PNGs)
#  - Odds ratio vs size-matched negative controls (+ forest plot)
#  - Correlations with blocked/circular permutation (+ null hist PNGs)
#  - Robust models: GLS (AR1|Chr) + GAM (smooth over position + Chr RE)
#  - Window-size sensitivity (0.5/1/2 Mb for correlations; figs shown for 1 Mb)
#  - FDR correction; tidy TSV outputs
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(IRanges)
  library(stats)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(nlme)   # GLS/LME (AR1|Chr)
  library(mgcv)   # GAM
})

# -------------------------------
# Minimal plotting theme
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
      plot.title       = element_text(face = "bold", hjust = .5, size = rel(1.15)),
      legend.title     = element_text(face = "bold"),
      legend.key       = element_blank(),
      legend.margin    = margin(0, 4, 0, 4),
      plot.margin      = margin(10, 10, 10, 10)
    )
}

# -------------------------------
# 0) File paths (B73 v5)
# -------------------------------
file_chrs  <- "B73_chr1-10_size_v5.bed"            # 3-col
file_cent  <- "centromeres_v5.bed"                 # 3-col
file_te    <- "Zm-B73-REFERENCE-NAM-5.0.TE.gff3"   # v5 TE GFF3

# Indels
file_small <- "indels_1-50bp_all_v5_3col.bed"
file_med   <- "medium_indels_cleaned_v5.bed"
file_large <- "large_indels_cleaned_v5.bed"

# Recomb windows (±2 kb already baked in your tracks)
file_co_pos   <- "co_2kb_up_down_merged_nam_v5.bed"
file_co_neg   <- "co_2kb_up_down_merged_nam_negctrl_v5.bed"
file_mlh3_pos <- "mlh3_2kb_up_down_merged_union_v5.bed"
file_mlh3_neg <- "mlh3_2kb_up_down_merged_union_negctrl_v5.bed"
file_dsb_pos  <- "dsb_2kb_up_down_scalediff_v5.bed"
file_dsb_neg  <- "dsb_2kb_up_down_scalediff_negctrl_v5.bed"

# -------------------------------
# 1) Helpers (I/O + normalizers)
# -------------------------------
norm_chr <- function(x){x<-tolower(as.character(x)); ifelse(grepl("^chr",x),x,paste0("chr",x))}
drop_headers <- function(dt) dt[!grepl("^(#|track|browser)", dt[[1]]), ]

bed3_to_gr <- function(path){
  if (!file.exists(path)) stop("Missing file: ", path)
  dt <- fread(path, header=FALSE, sep="\t", showProgress=FALSE)
  dt <- drop_headers(dt)
  if (ncol(dt) < 3) stop("BED <3 cols: ", path)
  setnames(dt, paste0("V", seq_len(ncol(dt))))
  
  gr <- GRanges(
    seqnames = norm_chr(dt$V1),
    ranges   = IRanges(start = as.integer(dt$V2)+1L,
                       end   = as.integer(dt$V3))
  )
  mcols(gr)$event_id <- seq_along(gr)   # stable per original BED row
  gr
}

gff3_to_gr <- function(path){
  if (!file.exists(path)) stop("Missing TE GFF3: ", path)
  
  # find first non-comment line so we can skip the header reliably
  hdr <- readLines(path, n = 5000, warn = FALSE)
  first_data_i <- which(!grepl("^#", hdr))[1]
  if (is.na(first_data_i)) stop("No data lines found (all lines start with '#'): ", path)
  
  # try a few separators on a small preview; pick the one that yields most columns
  guess_sep <- function(){
    cands <- c("\t", "", " ")  # tab, auto-whitespace, single-space
    best_sep <- "\t"; best_cols <- 0
    for (s in cands){
      dt0 <- tryCatch(
        fread(path, sep = s, header = FALSE, quote = "", fill = TRUE,
              skip = first_data_i - 1, nrows = 200, showProgress = FALSE),
        error = function(e) NULL
      )
      if (!is.null(dt0) && ncol(dt0) > best_cols){
        best_cols <- ncol(dt0); best_sep <- s
      }
    }
    list(sep = best_sep, ncol = best_cols)
  }
  
  g <- guess_sep()
  dt <- fread(path, sep = g$sep, header = FALSE, quote = "", fill = TRUE,
              skip = first_data_i - 1, showProgress = FALSE, data.table = TRUE)
  
  if (ncol(dt) < 9) {
    stop("TE GFF3 parse failed: expected >=9 columns, got ", ncol(dt),
         ". (sep guess produced ", g$ncol, " cols). File: ", path)
  }
  
  setnames(dt, paste0("V", seq_len(ncol(dt))))
  
  # If attributes got split into extra columns, stitch them back into V9
  if (ncol(dt) > 9) {
    extra <- paste0("V", 10:ncol(dt))
    dt[, V9 := do.call(paste, c(.SD, sep = "\t")), .SDcols = c("V9", extra)]
    dt[, (extra) := NULL]
  }
  
  dt[, `:=`(
    chr   = norm_chr(V1),
    type  = V3,
    start = as.integer(V4),
    end   = as.integer(V5),
    attr  = V9
  )]
  dt <- dt[!is.na(start) & !is.na(end) & start <= end]
  
  GRanges(seqnames = dt$chr,
          ranges   = IRanges(dt$start, dt$end),
          type     = dt$type,
          attr     = dt$attr)
}

# -------------------------------
# 2) Genome masks (chr1–10; non-centromeric)
# -------------------------------
chrom_dt <- fread(file_chrs, header=FALSE, col.names=c("chr","start0","end"))
chrom_dt[, chr := norm_chr(chr)]
chrom_dt <- chrom_dt[chr %in% paste0("chr",1:10)]
gr_chrom <- GRanges(seqnames = chrom_dt$chr, ranges = IRanges(1L, chrom_dt$end))

cent_dt <- fread(file_cent, header=FALSE, col.names=c("chr","start0","end"))
cent_dt[, chr := norm_chr(chr)]
cent_dt <- cent_dt[chr %in% paste0("chr",1:10)]
gr_cent <- GRanges(seqnames = cent_dt$chr, ranges = IRanges(cent_dt$start0+1L, cent_dt$end))

gr_nc <- GenomicRanges::setdiff(gr_chrom, gr_cent)  # non-centromeric mask
seqlens <- setNames(end(gr_chrom), as.character(seqnames(gr_chrom)))  # per-chrom length

keep_to_nc <- function(gr){
  common <- intersect(seqlevels(gr), seqlevels(gr_nc))
  gr     <- keepSeqlevels(gr, common, pruning.mode = "coarse")
  ov     <- findOverlaps(gr, gr_nc, ignore.strand=TRUE)
  
  q <- gr[queryHits(ov)]
  s <- gr_nc[subjectHits(ov)]
  out <- pintersect(q, s)
  
  # preserve original metadata (event_id etc.) for each intersected piece
  mcols(out) <- mcols(q)
  out
}

# -------------------------------
# 3) Load datasets (trim to non-centromeric)
# -------------------------------
gr_te_full <- gff3_to_gr(file_te)
gr_te_nc   <- keep_to_nc(gr_te_full)

gr_small <- keep_to_nc(bed3_to_gr(file_small))
gr_med   <- keep_to_nc(bed3_to_gr(file_med))
gr_large <- keep_to_nc(bed3_to_gr(file_large))

safe_read_nc <- function(p){ if (file.exists(p)) keep_to_nc(bed3_to_gr(p)) else GRanges() }

gr_co_pos   <- safe_read_nc(file_co_pos)
gr_co_neg   <- safe_read_nc(file_co_neg)
gr_mlh3_pos <- safe_read_nc(file_mlh3_pos)
gr_mlh3_neg <- safe_read_nc(file_mlh3_neg)
gr_dsb_pos  <- safe_read_nc(file_dsb_pos)
gr_dsb_neg  <- safe_read_nc(file_dsb_neg)

# -------------------------------
# 4) Circular permutation (FIXED)
#    - permutes WITHIN non-centromeric (NC) space per chromosome
#    - preserves event identity even if a shifted interval spans NC segment edges
#    - preserves widths and within-chr clustering (single random shift per chr)
# -------------------------------

# Build per-chr NC "linearized coordinate" maps once (uses global gr_nc)
build_nc_map <- function(gr_nc_chr){
  if (!length(gr_nc_chr)) return(NULL)
  gr_nc_chr <- sort(gr_nc_chr)
  segs <- data.table(
    seg_start = start(gr_nc_chr),
    seg_end   = end(gr_nc_chr)
  )
  segs[, seg_len := seg_end - seg_start + 1L]
  segs[, cum0 := c(0L, cumsum(seg_len)[- .N])]  # 0-based start along NC coordinate
  segs[, cum1 := cum0 + seg_len - 1L]           # 0-based end along NC coordinate
  segs
}

# NC maps per chromosome (call after gr_nc exists)
nc_by_chr <- split(gr_nc, seqnames(gr_nc))
nc_map <- lapply(nc_by_chr, build_nc_map)

# Convert a genomic position -> NC coordinate (0-based); returns NA if outside NC
genome_pos_to_nc <- function(chr, pos, nc_map){
  segs <- nc_map[[chr]]
  if (is.null(segs) || !nrow(segs)) return(NA_integer_)
  hit <- which(segs$seg_start <= pos & pos <= segs$seg_end)
  if (!length(hit)) return(NA_integer_)
  i <- hit[1]
  as.integer(segs$cum0[i] + (pos - segs$seg_start[i]))
}

# Convert an NC coordinate (0-based) -> genomic position (1-based)
nc_pos_to_genome <- function(chr, nc_pos, nc_map){
  segs <- nc_map[[chr]]
  stopifnot(!is.null(segs) && nrow(segs))
  hit <- which(segs$cum0 <= nc_pos & nc_pos <= segs$cum1)
  i <- hit[1]
  as.integer(segs$seg_start[i] + (nc_pos - segs$cum0[i]))
}

# Total NC length per chr
nc_total_len <- function(chr, nc_map){
  segs <- nc_map[[chr]]
  if (is.null(segs) || !nrow(segs)) return(0L)
  as.integer(sum(segs$seg_len))
}

# Given (chr, start_nc, width), emit 1+ genomic ranges that may cross NC segment edges
nc_interval_to_genome_ranges <- function(chr, start_nc0, w, nc_map){
  segs <- nc_map[[chr]]
  stopifnot(!is.null(segs) && nrow(segs))
  L <- sum(segs$seg_len)
  if (L <= 0) return(IRanges())
  
  # normalize start into [0, L-1]
  s0 <- as.integer(start_nc0 %% L)
  rem <- as.integer(w)
  out <- IRanges()
  
  # walk forward through NC coordinate, wrapping across the concatenated NC space
  cur <- s0
  while (rem > 0L) {
    # find segment containing cur
    hit <- which(segs$cum0 <= cur & cur <= segs$cum1)
    i <- hit[1]
    # how much room left in this segment (NC coords)
    room <- as.integer(segs$cum1[i] - cur + 1L)
    take <- min(rem, room)
    
    # convert cur (NC) -> genomic start
    g_start <- nc_pos_to_genome(chr, cur, nc_map)
    g_end   <- g_start + take - 1L
    out <- c(out, IRanges(g_start, g_end))
    
    rem <- rem - take
    cur <- cur + take
    if (cur >= L) cur <- as.integer(cur %% L)  # wrap
  }
  out
}

# Main permuter: shift all events on each chromosome by one random k (in NC space)
circ_permute_nc <- function(gr, nc_map, seed = NULL){
  if (!is.null(seed)) set.seed(seed)
  if (!length(gr)) return(gr)
  
  # ensure stable event_id
  if (is.null(mcols(gr)$event_id)) mcols(gr)$event_id <- seq_along(gr)
  
  sp <- split(gr, seqnames(gr))
  out <- GRanges()
  
  for (chr in names(sp)) {
    gchr <- sp[[chr]]
    Lnc  <- nc_total_len(chr, nc_map)
    if (!length(gchr) || Lnc <= 0L) next
    
    # one random shift per chr preserves clustering/gaps
    k <- sample.int(Lnc, 1L) - 1L  # 0..Lnc-1
    
    # map each event start to NC coordinate, shift, then map back (may split)
    # Note: by construction your gr are already NC-trimmed, so mapping should succeed.
    s_nc <- vapply(start(gchr), \(p) genome_pos_to_nc(chr, p, nc_map), integer(1))
    w    <- width(gchr)
    
    # build permuted ranges with event_id preserved
    for (j in seq_along(gchr)) {
      if (is.na(s_nc[j])) next
      s2 <- as.integer((s_nc[j] + k) %% Lnc)
      ir <- nc_interval_to_genome_ranges(chr, s2, w[j], nc_map)
      if (!length(ir)) next
      
      grj <- GRanges(seqnames = chr, ranges = ir)
      mcols(grj)$event_id <- mcols(gchr)$event_id[j]
      out <- c(out, grj)
    }
  }
  
  out
}

# -------------------------------
# 5) Enrichment: observed vs null (fraction of indels overlapping feature)
# -------------------------------
frac_indels_overlapping_eventwise <- function(indels, feature){
  if (!length(indels)) return(NA_real_)
  if (!length(feature)) return(0)
  
  if (is.null(mcols(indels)$event_id)) mcols(indels)$event_id <- seq_along(indels)
  ids_all <- unique(mcols(indels)$event_id)
  
  hits <- findOverlaps(indels, feature, ignore.strand=TRUE)
  ids_hit <- unique(mcols(indels)$event_id[queryHits(hits)])
  
  length(ids_hit) / length(ids_all)
}


# Optional: two-sided empirical p around null center (recommended)
emp_p_two_sided <- function(null, obs){
  if (!length(null) || is.na(obs)) return(NA_real_)
  center <- median(null, na.rm=TRUE)
  dev_obs <- abs(obs - center)
  dev_null <- abs(null - center)
  (sum(dev_null >= dev_obs, na.rm=TRUE) + 1) / (length(dev_null) + 1)
}

emp_p_two_sided_center <- function(null, obs){
  center <- median(null, na.rm=TRUE)
  dev_obs <- abs(obs - center)
  dev_null <- abs(null - center)
  (sum(dev_null >= dev_obs, na.rm=TRUE) + 1) / (length(dev_null) + 1)
}

perm_enrichment_circular <- function(indels, feature, B=1000, seed=1L,
                                     two_sided = TRUE){
  set.seed(seed)
  
  obs <- frac_indels_overlapping_eventwise(indels, feature)
  if (is.na(obs)) return(list(obs=NA, null=numeric(0), p_emp=NA, ci=c(NA,NA)))
  
  null <- numeric(B)
  for (b in seq_len(B)){
    grb <- circ_permute_nc(indels, nc_map)  # <-- FIX: permute in NC space + preserve event_id
    null[b] <- frac_indels_overlapping_eventwise(grb, feature)
  }
  
  p_emp <- if (two_sided) emp_p_two_sided(null, obs) else {
    (sum(null >= obs) + 1) / (B + 1)
  }
  ci <- quantile(null, c(.025, .975), na.rm=TRUE, names=FALSE)
  list(obs=obs, null=null, p_emp=p_emp, ci=ci)
}

# Block bootstrap CI for the fraction (10 kb blocks)
block_bootstrap_enrichment <- function(indels, feature, block_bp=10000L, B=1000, seed=2L){
  set.seed(seed)
  if (!length(indels)) return(list(obs=NA, boot=numeric(0), ci=c(NA,NA)))
  nc_by_chr <- split(gr_nc, seqnames(gr_nc))
  block_tbl <- rbindlist(lapply(names(nc_by_chr), function(chr){
    segs <- nc_by_chr[[chr]]
    if (!length(segs)) return(NULL)
    tiles <- unlist(tile(segs, width = block_bp), use.names = FALSE)
    tiles <- tiles[width(tiles) == block_bp]
    if (!length(tiles)) return(NULL)
    c_indel  <- countOverlaps(tiles, indels,  ignore.strand=TRUE)
    c_hit    <- countOverlaps(tiles,
                              indels[unique(queryHits(findOverlaps(indels, feature)))],
                              ignore.strand=TRUE)
    data.table(chr=as.character(seqnames(tiles)),
               n_indel = c_indel,
               n_hit   = c_hit)
  }))
  if (is.null(block_tbl) || !nrow(block_tbl)) return(list(obs=NA, boot=numeric(0), ci=c(NA,NA)))
  obs <- sum(block_tbl$n_hit) / max(1L, sum(block_tbl$n_indel))
  by_chr <- split(block_tbl, block_tbl$chr)
  boot <- numeric(B)
  for (b in seq_len(B)){
    acc_indel <- 0L; acc_hit <- 0L
    for (chr in names(by_chr)){
      dt <- by_chr[[chr]]
      if (!nrow(dt)) next
      idx <- sample.int(nrow(dt), size = nrow(dt), replace = TRUE)
      acc_indel <- acc_indel + sum(dt$n_indel[idx])
      acc_hit   <- acc_hit   + sum(dt$n_hit[idx])
    }
    boot[b] <- if (acc_indel>0) acc_hit/acc_indel else 0
  }
  ci <- quantile(boot, c(.025, .975), na.rm=TRUE, names=FALSE)
  list(obs=obs, boot=boot, ci=ci)
}

# -------------------------------
# (NEW) Plotting helper: permutation null histogram
# -------------------------------
plot_perm_hist <- function(null_vals, obs_val, title, xlab, two_sided = TRUE){
  dens_df <- data.frame(x = null_vals)
  p_emp <- if (two_sided) {
    center <- median(null_vals, na.rm=TRUE)
    dev_obs <- abs(obs_val - center)
    dev_null <- abs(null_vals - center)
    (sum(dev_null >= dev_obs, na.rm=TRUE) + 1) / (length(dev_null) + 1)
  } else {
    (sum(null_vals >= obs_val, na.rm=TRUE) + 1) / (length(null_vals) + 1)
  }
  
  ggplot(dens_df, aes(x)) +
    geom_histogram(fill="grey70", colour="grey40", bins = 40) +
    geom_vline(xintercept = obs_val, colour = "red", linewidth = 1) +
    labs(title = title, x = xlab, y = "Count",
         subtitle = sprintf("Empirical P = %.3g", p_emp)) +
    theme_pub()
}

# -------------------------------
# (NEW) Odds ratio vs NEG (block bootstrap CI)
# OR = (p_pos/(1-p_pos)) / (p_neg/(1-p_neg))
# -------------------------------
or_vs_neg_block <- function(indels, pos_win, neg_win, block_bp=10000L, B=2000, seed=41L){
  set.seed(seed)
  if (!length(indels) || !length(pos_win) || !length(neg_win))
    return(list(or=NA, ci=c(NA,NA), p_emp=NA))
  
  if (is.null(mcols(indels)$event_id)) mcols(indels)$event_id <- seq_along(indels)
  
  # Observed event-wise probabilities
  ids_all <- unique(mcols(indels)$event_id)
  
  ids_pos <- unique(mcols(indels)$event_id[queryHits(findOverlaps(indels, pos_win, ignore.strand=TRUE))])
  ids_neg <- unique(mcols(indels)$event_id[queryHits(findOverlaps(indels, neg_win, ignore.strand=TRUE))])
  
  ppos <- mean(ids_all %in% ids_pos)
  pneg <- mean(ids_all %in% ids_neg)
  
  clamp <- function(p) pmin(pmax(p, 1e-6), 1-1e-6)
  logit <- function(p) log(p/(1-p))
  obs_delta <- logit(clamp(ppos)) - logit(clamp(pneg))
  
  # Assign each event_id to a single block by its minimum start (stable even if split)
  dt <- data.table(
    chr = as.character(seqnames(indels)),
    start = start(indels),
    event_id = mcols(indels)$event_id
  )
  evt_anchor <- dt[, .(anchor_start = min(start)), by=.(chr, event_id)]
  
  # Build NC blocks per chr and map events to block index
  nc_by_chr <- split(gr_nc, seqnames(gr_nc))
  boot_delta <- numeric(B)
  
  # Precompute blocks + event lists per chr
  blocks_by_chr <- list()
  events_in_block <- list()
  
  for (chr in names(nc_by_chr)){
    segs <- nc_by_chr[[chr]]
    tiles <- unlist(tile(segs, width = block_bp), use.names = FALSE)
    tiles <- tiles[width(tiles) == block_bp]
    if (!length(tiles)) next
    
    blocks_by_chr[[chr]] <- tiles
    
    # map events to block by overlap of anchor_start with tiles
    ev_chr <- evt_anchor[chr == as.character(chr)]
    if (!nrow(ev_chr)) next
    
    # fast interval join: find tile containing anchor_start
    # (anchor_start is 1-based genomic position)
    block_id <- findInterval(ev_chr$anchor_start, start(tiles))
    block_id[block_id < 1L] <- NA_integer_
    block_id[block_id > length(tiles)] <- NA_integer_
    # ensure anchor actually falls within tile range
    ok <- !is.na(block_id) & ev_chr$anchor_start <= end(tiles)[block_id]
    ev_chr <- ev_chr[ok]
    block_id <- block_id[ok]
    
    # list of event_ids per block
    events_in_block[[chr]] <- split(ev_chr$event_id, block_id)
  }
  
  # Bootstrap: sample blocks with replacement; count event_id draws with multiplicity
  for (b in seq_len(B)){
    sampled_ids <- integer(0)
    
    for (chr in names(blocks_by_chr)){
      tiles <- blocks_by_chr[[chr]]
      E <- events_in_block[[chr]]
      if (is.null(E) || !length(tiles)) next
      
      idx <- sample.int(length(tiles), size = length(tiles), replace = TRUE)
      for (ii in idx){
        ids <- E[[as.character(ii)]]
        if (!is.null(ids) && length(ids)) sampled_ids <- c(sampled_ids, ids)
      }
    }
    
    if (!length(sampled_ids)){
      boot_delta[b] <- NA_real_
      next
    }
    
    ppos_b <- mean(sampled_ids %in% ids_pos)
    pneg_b <- mean(sampled_ids %in% ids_neg)
    boot_delta[b] <- logit(clamp(ppos_b)) - logit(clamp(pneg_b))
  }
  
  boot_delta <- boot_delta[is.finite(boot_delta)]
  ci <- quantile(boot_delta, c(.025, .975), na.rm=TRUE, names=FALSE)
  
  # two-sided around 0
  p_emp <- 2 * min(mean(boot_delta <= 0), mean(boot_delta >= 0))
  p_emp <- min(p_emp, 1)
  
  list(or = exp(obs_delta), ci = exp(ci), p_emp = p_emp,
       delta = obs_delta, boot_delta = boot_delta,
       ppos = ppos, pneg = pneg)
}

# -------------------------------
# 6) Correlations with blocked nulls
# -------------------------------
make_tiles <- function(bin_bp){
  seqv <- setNames(end(gr_chrom), as.character(seqnames(gr_chrom)))
  tiles <- tileGenome(seqlengths = seqv, tilewidth = bin_bp, cut.last.tile.in.chrom=TRUE)
  if (is(tiles,"GRangesList")) tiles <- unlist(tiles, use.names=FALSE)
  ov <- findOverlaps(tiles, gr_nc)
  win <- pintersect(tiles[queryHits(ov)], gr_nc[subjectHits(ov)])
  win[width(win) == bin_bp]
}
counts_in_tiles <- function(tiles, gr){
  if (!length(tiles)) return(integer(0))
  as.integer(countOverlaps(tiles, gr, ignore.strand=TRUE))
}
corr_with_blocked_null <- function(tiles, indel_counts, site_counts, B=1000, seed=3L){
  set.seed(seed)
  ch <- as.character(seqnames(tiles))
  split_idx <- split(seq_along(ch), ch)
  indel_by  <- lapply(split_idx, function(ix) indel_counts[ix])
  site_by   <- lapply(split_idx, function(ix) site_counts[ix])
  pear <- suppressWarnings(cor(log1p(indel_counts), log1p(site_counts), method="pearson"))
  spear<- suppressWarnings(cor(indel_counts, site_counts, method="spearman"))
  pear_null <- numeric(B); spear_null <- numeric(B)
  for (b in seq_len(B)){
    site_perm <- integer(0); indel_cat <- integer(0)
    for (chr in names(site_by)){
      v  <- site_by[[chr]]; uL <- length(v)
      k  <- if (uL<=1) 0L else sample.int(uL, 1L) - 1L
      vp <- if (k == 0L) v else c(v[(k+1):uL], v[1:k])  # true circular rotation
      site_perm <- c(site_perm, vp)
      indel_cat <- c(indel_cat, indel_by[[chr]])
    }
    pear_null[b]  <- suppressWarnings(cor(log1p(indel_cat), log1p(site_perm), method="pearson"))
    spear_null[b] <- suppressWarnings(cor(indel_cat, site_perm, method="spearman"))
  }
  list(
    obs_pear  = pear,  obs_spear = spear,
    null_pear = pear_null, null_spear = spear_null,
    p_pear  = emp_p_two_sided_center(pear_null,  pear),
    p_spear = emp_p_two_sided_center(spear_null, spear),
    ci_pear  = quantile(pear_null,  c(.025,.975), na.rm=TRUE, names=FALSE),
    ci_spear = quantile(null_spear, c(.025,.975), na.rm=TRUE, names=FALSE)
  )
}

# -------------------------------
# (NEW) Robust models for correlations (1 Mb)
#   - GLS/LME: log1p(Indel) ~ log1p(Site), AR1|Chr + random intercept
#   - GAM:     log1p(Indel) ~ s(mid_mb) + log1p(Site) + s(Chr, bs="re")
# -------------------------------
fit_gls_ar1 <- function(df){
  # df: Chr (factor), idx (within-Chr index), mid_mb, indel, site
  tryCatch({
    nlme::lme(
      fixed = log1p(indel) ~ log1p(site),
      random = ~1 | Chr,
      correlation = nlme::corAR1(form = ~ idx | Chr),
      data   = df,
      method = "REML",
      na.action = na.omit,
      control = nlme::lmeControl(msMaxIter = 100, msVerbose = FALSE)
    )
  }, error=function(e) NULL)
}
fit_gam <- function(df){
  # smooth over position + random intercept for Chr; linear effect of site
  tryCatch({
    mgcv::gam(
      log1p(indel) ~ s(mid_mb, k = 10) + s(Chr, bs="re") + log1p(site),
      data = df, method = "REML"
    )
  }, error=function(e) NULL)
}

extract_effect <- function(fit, term){
  if (is.null(fit)) return(list(beta=NA, se=NA, p=NA))
  if (inherits(fit, "lme")){
    sm <- summary(fit)$tTable
    if (term %in% rownames(sm)) {
      c(beta=unname(sm[term,"Value"]),
        se  =unname(sm[term,"Std.Error"]),
        p   =unname(sm[term,"p-value"]))
    } else c(beta=NA, se=NA, p=NA)
  } else if (inherits(fit, "gam")){
    sm <- summary(fit)$p.table
    if (term %in% rownames(sm)) {
      c(beta=unname(sm[term,1]),
        se  =unname(sm[term,2]),
        p   =unname(sm[term,4]))
    } else c(beta=NA, se=NA, p=NA)
  } else c(beta=NA, se=NA, p=NA)
}

# -------------------------------
# 7) Run analyses
# -------------------------------
sizes <- list(Small=gr_small, Medium=gr_med, Large=gr_large)
sites_pos <- list(CO=gr_co_pos, MLH3=gr_mlh3_pos, DSB=gr_dsb_pos)
sites_neg <- list(CO=gr_co_neg, MLH3=gr_mlh3_neg, DSB=gr_dsb_neg)

# --- 7A) Enrichment: circular permutation & block bootstrap ------------------
B_perm   <- 1000
B_boot   <- 1000
block_bp <- 10000L  # 10 kb blocks

dir.create("supp_figs", showWarnings = FALSE)

enrich_rows <- list()

for (sz in names(sizes)){
  indels <- sizes[[sz]]
  
  feat_list <- c(
    list(TE = gr_te_nc),
    lapply(names(sites_pos), \(nm) setNames(list(sites_pos[[nm]]), paste0(nm,"_Pos"))),
    lapply(names(sites_neg), \(nm) setNames(list(sites_neg[[nm]]), paste0(nm,"_Neg")))
  )
  feat_list <- do.call(c, feat_list)
  
  for (feat_name in names(feat_list)){
    feat <- feat_list[[feat_name]]
    if (!length(feat)) next
    
    # unique, deterministic seeds per (Size, Feature) to avoid coupled nulls
    sz_i   <- match(sz, names(sizes))
    feat_i <- match(feat_name, names(feat_list))
    seed_perm <- 10000L + 100L * sz_i + feat_i
    seed_boot <- 20000L + 100L * sz_i + feat_i
    
    pe <- perm_enrichment_circular(indels, feat, B = B_perm, seed = seed_perm, two_sided = TRUE)
    bb <- block_bootstrap_enrichment(indels, feat, block_bp = block_bp, B = B_boot, seed = seed_boot)
    
    enrich_rows[[length(enrich_rows)+1]] <- data.table(
      Size     = sz,
      Feature  = feat_name,
      n_indels = length(indels),
      obs_frac = pe$obs,
      null_mean= if (length(pe$null)) mean(pe$null) else NA_real_,
      null_sd  = if (length(pe$null)) sd(pe$null) else NA_real_,
      emp_p    = pe$p_emp,
      ci_perm_lo = pe$ci[1],
      ci_perm_hi = pe$ci[2],
      ci_boot_lo = bb$ci[1],
      ci_boot_hi = bb$ci[2],
      enr_ratio  = if (!is.na(pe$obs) && length(pe$null)) pe$obs / mean(pe$null) else NA_real_
    )
    
    # Save permutation null figure (two-sided p in subtitle)
    if (length(pe$null)){
      p <- plot_perm_hist(
        null_vals = pe$null,
        obs_val   = pe$obs,
        title     = sprintf("%s – %s", sz, feat_name),
        xlab      = "Fraction of indels overlapping feature",
        two_sided = TRUE
      )
      out <- file.path(
        "supp_figs",
        sprintf("Supp_perm_%s_%s.png", sz, gsub("[^A-Za-z0-9]+","_",feat_name))
      )
      ggsave(out, p, width = 6, height = 4, dpi = 300, bg = "white")
    }
  }
}

enrich_dt <- rbindlist(enrich_rows, use.names = TRUE, fill = TRUE)
enrich_dt[, emp_p_fdr := p.adjust(emp_p, method = "BH"), by = Size]
fwrite(enrich_dt, "v5_enrichment_circperm_blockboot.tsv", sep = "\t")
cat("✓ Saved: v5_enrichment_circperm_blockboot.tsv and individual null plots in supp_figs/\n")

# --- 7A′) Odds ratio vs NEG (POS vs NEG windows) + forest plot ---------------
or_rows <- list()
for (sz in names(sizes)){
  indels <- sizes[[sz]]
  for (reg in names(sites_pos)){
    pos <- sites_pos[[reg]]; neg <- sites_neg[[reg]]
    if (!length(pos) || !length(neg)) next
    or_res <- or_vs_neg_block(indels, pos, neg, block_bp=block_bp, B=2000, seed=41)
    or_rows[[length(or_rows)+1]] <- data.table(
      Size = sz, Region = reg,
      OR = or_res$or,
      CI_lo = or_res$ci[1], CI_hi = or_res$ci[2],
      p_emp = or_res$p_emp
    )
  }
}
or_dt <- rbindlist(or_rows, use.names=TRUE, fill=TRUE)
if (nrow(or_dt)){
  or_dt[, p_emp_fdr := p.adjust(p_emp, method="BH"), by=.(Region)]
  fwrite(or_dt, "v5_or_pos_vs_neg.tsv", sep="\t")
  
  # Forest plot
  or_dt[, Size := factor(Size, levels=c("Small","Medium","Large"))]
  p_for <- ggplot(or_dt, aes(x = Size, y = OR)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour="grey40") +
    geom_pointrange(aes(ymin=CI_lo, ymax=CI_hi), position=position_dodge(width=0.4)) +
    facet_wrap(~ Region, nrow=1) +
    scale_y_log10("Odds ratio (POS vs NEG)", labels = number_format(accuracy=0.1)) +
    xlab(NULL) + theme_pub() +
    labs(title = "POS vs NEG window enrichment (block-bootstrap CI)")
  ggsave(file.path("supp_figs","Supp_forest_OR_pos_vs_neg.png"),
         p_for, width=10, height=4, dpi=300, bg="white")
  cat("✓ Saved: v5_or_pos_vs_neg.tsv and supp_figs/Supp_forest_OR_pos_vs_neg.png\n")
}

# --- 7B) Correlations with blocked nulls (0.5/1/2 Mb); null plots for 1 Mb ---
bin_set <- c(`0.5Mb`=5e5L, `1Mb`=1e6L, `2Mb`=2e6L)
corr_rows <- list()

for (bin_lab in names(bin_set)){
  tiles <- make_tiles(bin_set[[bin_lab]])
  # midpoints and indices
  mid_mb <- (start(tiles)+end(tiles))/2/1e6
  df_chr <- as.character(seqnames(tiles))
  idx_within <- ave(mid_mb, df_chr, FUN = function(v) seq_along(v))
  
  indel_counts <- lapply(sizes, \(gr) counts_in_tiles(tiles, gr))
  
  for (site_nm in names(sites_pos)){
    site_gr <- sites_pos[[site_nm]]
    if (!length(site_gr)) next
    site_counts <- counts_in_tiles(tiles, site_gr)
    
    for (sz in names(sizes)){
      ic <- indel_counts[[sz]]
      if (length(ic) != length(site_counts)) next
      cr <- corr_with_blocked_null(tiles, ic, site_counts, B=B_perm, seed=21)
      corr_rows[[length(corr_rows)+1]] <- data.table(
        Bin      = bin_lab,
        Region   = site_nm,
        Size     = sz,
        pear_obs = cr$obs_pear, pear_lo  = cr$ci_pear[1],  pear_hi = cr$ci_pear[2],
        pear_p   = cr$p_pear,
        spear_obs= cr$obs_spear, spear_lo = cr$ci_spear[1], spear_hi = cr$ci_spear[2],
        spear_p  = cr$p_spear,
        n_tiles  = length(site_counts)
      )
      
      # Supplement null hist (1 Mb only): Pearson & Spearman side-by-side
      if (bin_lab == "1Mb"){
        p1 <- plot_perm_hist(cr$null_pear,  cr$obs_pear,
                             sprintf("Pearson (log1p): %s – %s – %s", site_nm, sz, bin_lab),
                             "Correlation under blocked null")
        p2 <- plot_perm_hist(cr$null_spear, cr$obs_spear,
                             sprintf("Spearman: %s – %s – %s", site_nm, sz, bin_lab),
                             "Correlation under blocked null")
        comb <- p1 | p2
        out  <- file.path("supp_figs",
                          sprintf("Supp_corr_null_%s_%s_%s.png", site_nm, sz, bin_lab))
        ggsave(out, comb, width=10, height=4, dpi=300, bg="white")
      }
    }
  }
}

corr_dt <- rbindlist(corr_rows, use.names=TRUE, fill=TRUE)
corr_dt[, pear_p_fdr  := p.adjust(pear_p,  method="BH"), by=.(Bin)]
corr_dt[, spear_p_fdr := p.adjust(spear_p, method="BH"), by=.(Bin)]
fwrite(corr_dt, "v5_correlations_blocked_null.tsv", sep="\t")
cat("✓ Saved: v5_correlations_blocked_null.tsv and null plots for 1 Mb in supp_figs/\n")

# --- 7C) Robust GLS & GAM (1 Mb only), effect tables + compact figure --------
# Build the 1 Mb tile dataframe once
tiles_1mb <- make_tiles(1e6L)
mid_mb_1  <- (start(tiles_1mb)+end(tiles_1mb))/2/1e6
Chr_1     <- factor(as.character(seqnames(tiles_1mb)), levels = paste0("chr",1:10))
idx_1     <- ave(mid_mb_1, Chr_1, FUN = function(v) seq_along(v))

rob_rows <- list()
rob_plot_list <- list()

for (site_nm in names(sites_pos)){
  site_gr <- sites_pos[[site_nm]]
  if (!length(site_gr)) next
  site_counts <- counts_in_tiles(tiles_1mb, site_gr)
  
  for (sz in names(sizes)){
    ind_counts <- counts_in_tiles(tiles_1mb, sizes[[sz]])
    if (length(ind_counts) != length(site_counts)) next
    df <- data.frame(
      Chr   = Chr_1,
      idx   = as.numeric(idx_1),
      mid_mb= as.numeric(mid_mb_1),
      indel = as.numeric(ind_counts),
      site  = as.numeric(site_counts)
    )
    
    fit1 <- fit_gls_ar1(df)
    fit2 <- fit_gam(df)
    
    eff1 <- extract_effect(fit1, "log1p(site)")
    eff2 <- extract_effect(fit2, "log1p(site)")
    
    rob_rows[[length(rob_rows)+1]] <- data.table(
      Region = site_nm, Size = sz, Model = "GLS_AR1",
      beta = eff1["beta"], se = eff1["se"], p = eff1["p"], n = nrow(df)
    )
    rob_rows[[length(rob_rows)+1]] <- data.table(
      Region = site_nm, Size = sz, Model = "GAM",
      beta = eff2["beta"], se = eff2["se"], p = eff2["p"], n = nrow(df)
    )
    
    # small scatter (log1p) with lm smooth just for visualization (supplement)
    G <- ggplot(df, aes(log1p(site), log1p(indel))) +
      geom_point(alpha=.3, size=.8) +
      geom_smooth(method="lm", se=FALSE, colour="black") +
      labs(title = sprintf("%s – %s (1 Mb)  β_GLS=%.2f, β_GAM=%.2f",
                           site_nm, sz, as.numeric(eff1["beta"]), as.numeric(eff2["beta"])),
           x = "log1p(site count)", y = "log1p(indel count)") +
      theme_pub()
    rob_plot_list[[length(rob_plot_list)+1]] <- G
  }
}

rob_dt <- rbindlist(rob_rows, use.names=TRUE, fill=TRUE)
if (nrow(rob_dt)){
  # BH within Region × Model
  rob_dt[, p_fdr := p.adjust(p, method="BH"), by=.(Region, Model)]
  fwrite(rob_dt, "v5_gls_gam_effects_1Mb.tsv", sep="\t")
  
  # Compact effect plot (points ±1.96*SE on beta)
  rob_dt[, Size := factor(Size, levels=c("Small","Medium","Large"))]
  eff_plot <- ggplot(rob_dt, aes(x=Size, y=beta, colour=Model)) +
    geom_hline(yintercept=0, linetype="dashed", colour="grey50") +
    geom_pointrange(aes(ymin=beta-1.96*se, ymax=beta+1.96*se),
                    position=position_dodge(width=.4)) +
    facet_wrap(~ Region, nrow=1) +
    ylab("Slope for log1p(site) → log1p(indel)") + xlab(NULL) +
    theme_pub()
  ggsave(file.path("supp_figs","Supp_gls_gam_effects_1Mb.png"),
         eff_plot, width=10, height=4, dpi=300, bg="white")
  
  # Save the small scatters in a grid
  if (length(rob_plot_list)){
    comb_sc <- wrap_plots(rob_plot_list, ncol=3)
    ggsave(file.path("supp_figs","Supp_gls_gam_scatter_panels.png"),
           comb_sc, width=12, height=10, dpi=300, bg="white")
  }
  cat("✓ Saved: v5_gls_gam_effects_1Mb.tsv and supplement figures in supp_figs/\n")
}

# --- 7D) Compact console summary --------------------------------------------
cat("\n== Enrichment (fraction of indels overlapping feature) ==\n")
print(enrich_dt[, .(Size, Feature, n_indels,
                    obs_frac = round(obs_frac,4),
                    null_mean = round(null_mean,4),
                    enr_ratio = round(enr_ratio,3),
                    emp_p = signif(emp_p,3),
                    emp_p_fdr = signif(emp_p_fdr,3),
                    ci_perm = sprintf('[%.3f, %.3f]', ci_perm_lo, ci_perm_hi),
                    ci_boot = sprintf('[%.3f, %.3f]', ci_boot_lo, ci_boot_hi)
)][order(Size, Feature)])

if (nrow(or_dt)){
  cat("\n== POS vs NEG Odds Ratios ==\n")
  print(or_dt[, .(Region, Size,
                  OR = signif(OR,3),
                  CI = sprintf('[%.2f, %.2f]', CI_lo, CI_hi),
                  p_emp = signif(p_emp,3),
                  p_emp_fdr = signif(p_emp_fdr,3))][order(Region, Size)])
}

cat("\n== Correlations (blocked nulls) ==\n")
print(corr_dt[, .(Bin, Region, Size,
                  pear_obs = round(pear_obs,3),
                  pear_ci  = sprintf('[%.3f, %.3f]', pear_lo, pear_hi),
                  pear_p   = signif(pear_p,3),
                  pear_p_fdr = signif(pear_p_fdr,3),
                  spear_obs= round(spear_obs,3),
                  spear_ci = sprintf('[%.3f, %.3f]', spear_lo, spear_hi),
                  spear_p  = signif(spear_p,3),
                  spear_p_fdr = signif(spear_p_fdr,3),
                  n_tiles)][order(Bin, Region, Size)])

if (nrow(rob_dt)){
  cat("\n== Robust models (1 Mb) – slopes for log1p(site) ==\n")
  print(rob_dt[, .(Region, Size, Model,
                   beta = round(as.numeric(beta),3),
                   se   = round(as.numeric(se),3),
                   p    = signif(as.numeric(p),3),
                   p_fdr= signif(as.numeric(p_fdr),3))][order(Region, Size, Model)])
}

cat("\n✓ All outputs written. Supplement PNGs in supp_figs/ .\n")