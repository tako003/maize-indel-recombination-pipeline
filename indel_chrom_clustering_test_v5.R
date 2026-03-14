#!/usr/bin/env Rscript
# =============================================================================
# Indel spacing, clustering, and chromosome-allocation analysis (v5, INDels only)
#   Inputs:
#     • Small:  indels_1-50bp_all_v5_3col.bed
#     • Medium: medium_indels_cleaned_v5.bed   (100–500 bp)
#     • Large:  large_indels_cleaned_v5.bed    (>500 bp)
#     • Chromosome lengths: B73_chr1-10_size_v5.bed (chr, start0, end)
#
#   Outputs (key):
#     • Fig2_gap_violins_v5.png               (forward-gap violins, log10 scale)
#     • Supp_gap_QQ_envelopes_*.png           (QQ with parametric bootstrap envelopes)
#     • Supp_VMR_windows_*.png                (VMR per-chrom, with MC p-values)
#     • Supp_downsampling_*.png               (null histograms of Δ median log10 gaps)
#     • Tables: *_summary.tsv with p-values, effect sizes, residuals, etc.
#
#   Notes:
#     - BED interpreted as 0-based, half-open; converted to 1-based closed.
#     - Each event represented by midpoint = floor((start1 + end1)/2).
#     - Exact duplicates removed; likely complex events collapsed within ≤3 bp.
#     - Forward gaps d_i = x_{i+1} - x_i (no double counting).
#     - Clustering tests: (A) gap test vs Poisson via parametric bootstrap;
#                         (B) window over-dispersion (VMR) with MC p-values.
#     - Chromosome allocation: χ² GOF per size (Cohen’s w) + 3×10 independence
#                              (Cramér’s V); standardized residuals reported.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(GenomicRanges)
  library(IRanges)
  library(scales)
  library(patchwork)
})

# -------------------------
# 0) User parameters
# -------------------------
set.seed(20250301)

# File paths (v5)
bed_small  <- "indels_1-50bp_all_v5_3col.bed"
bed_medium <- "medium_indels_cleaned_v5.bed"
bed_large  <- "large_indels_cleaned_v5.bed"
chr_sizes  <- "B73_chr1-10_size_v5.bed"  # chr, start0, end

# Collapsing radius for likely complex events (bp)
collapse_r_main <- 3L           # main analysis
collapse_r_sens <- c(1L, 5L)    # sensitivity (supplement)

# Monte-Carlo settings
B_boot   <- 999L   # gap bootstrap reps
B_vmr    <- 999L   # VMR MC reps
w_list   <- c(1e4, 2.5e4, 5e4)   # window sizes (10/25/50 kb)

# Downsampling settings
R_down   <- 1000L  # replicates
pairs_ds <- list(c("small","medium"), c("small","large"))

# Chromosomes to keep
keep_chrs <- paste0("chr", 1:10)

# -------------------------
# Output format options
# -------------------------
save_pdf <- TRUE   # set FALSE if you only want PNGs

save_plot <- function(plot, stem, width, height, dpi = 300, bg = "white") {
  ggsave(paste0(stem, ".png"),
         plot, width = width, height = height,
         units = "in", dpi = dpi, bg = bg, limitsize = FALSE)
  if (isTRUE(save_pdf)) {
    ggsave(paste0(stem, ".pdf"),
           plot, width = width, height = height,
           units = "in", device = "pdf", bg = bg, limitsize = FALSE)
  }
}

# -------------------------
# 1) Helpers
# -------------------------

read_bed_midpoints <- function(path, keep_chrs){
  # BED: 0-based start, half-open end
  dt <- fread(path, col.names = c("chr","start0","end1"))
  dt <- dt[chr %in% keep_chrs]
  dt[, `:=`(start1 = start0 + 1L,
            end    = end1,
            mid    = floor((start0 + 1L + end1)/2))]
  dt[, .(chr, mid)]
}

collapse_midpoints <- function(dt, radius = 3L){
  # collapse midpoints within <= radius on each chr (median of cluster)
  if (nrow(dt) == 0L) return(dt)
  dt <- dt[order(chr, mid)]
  out_list <- lapply(split(dt$mid, dt$chr), function(v){
    if (length(v) == 0L) return(integer())
    v <- sort(unique(v))
    grp <- cumsum(c(0L, diff(v) > radius))
    as.integer(round(tapply(v, grp, median)))
  })
  data.table(chr = rep(names(out_list), lengths(out_list)),
             mid = unlist(out_list, use.names = FALSE))
}

forward_gaps <- function(pos){
  pos <- sort(unique(pos))
  if (length(pos) < 2L) return(numeric(0))
  as.numeric(diff(pos))
}

gap_test_bootstrap <- function(pos, L, B = 999L, max_gaps_eval = 100000){
  # Rescale gaps by λ̂ = n/L and test vs Exp(1) using KS + parametric bootstrap
  n <- length(pos)
  m <- n - 1L
  if (m < 2L) return(list(p = NA_real_, Tobs = NA_real_, Tb = numeric(0)))
  
  g_obs <- diff(sort(pos)) * (n / L)         # rescaled to Exp(1) under CSR
  
  # For very large m, sub-sample gaps for the KS grid (preserves power but is fast)
  if (m > max_gaps_eval) {
    idx <- sample.int(m, max_gaps_eval)
    g_eval <- sort(g_obs[idx])
  } else {
    g_eval <- sort(g_obs)
  }
  
  F0   <- 1 - exp(-g_eval)                   # CDF of Exp(1) at eval points
  Fn   <- ecdf(g_obs)
  Tobs <- max(abs(Fn(g_eval) - F0))
  
  # Parametric bootstrap: sample Exp(1) gaps directly (size = length(g_eval))
  Tb <- replicate(B, {
    gb <- rexp(length(g_eval))
    Fb <- ecdf(gb)
    max(abs(Fb(g_eval) - F0))
  })
  
  p <- (1 + sum(Tb >= Tobs)) / (B + 1)
  list(p = p, Tobs = Tobs, Tb = Tb)
}

gap_QQ_envelope <- function(pos, L, B = 999L, probs = seq(0.02, 0.98, by = 0.02), m_cap = 2e5){
  n <- length(pos); m <- n - 1L
  if (m < 2L) return(NULL)
  
  g_obs    <- diff(sort(pos)) * (n / L)      # rescaled gaps
  q_theory <- qexp(probs)
  q_obs    <- as.numeric(quantile(g_obs, probs, names = FALSE))
  
  # cap m used for bootstrap quantiles to keep memory/time bounded
  m_eff <- as.integer(min(m, m_cap))
  
  # Bootstrap quantiles from Exp(1) directly (size m_eff each)
  Qb <- replicate(B, as.numeric(quantile(rexp(m_eff), probs, names = FALSE)))
  env_low  <- apply(Qb, 1, quantile, probs = 0.025)
  env_high <- apply(Qb, 1, quantile, probs = 0.975)
  
  data.frame(q_theory, q_obs, env_low, env_high, probs)
}

vmr_test <- function(pos, L, w = 1e4, B = 999L){
  n <- length(pos)
  if (n == 0L) return(list(VMR = NA_real_, p_upper = NA_real_, p_lower = NA_real_, p_two = NA_real_))
  M <- floor(L / w)
  if (M < 2L) return(list(VMR = NA_real_, p_upper = NA_real_, p_lower = NA_real_, p_two = NA_real_))
  
  # Observed counts by window
  breaks <- seq(0, M * w, by = w)
  obs_counts <- tabulate(findInterval(pos, breaks, rightmost.closed = TRUE), nbins = M)
  vmr_obs <- var(obs_counts) / mean(obs_counts)
  
  # Fast MC under CSR: one multinomial draw per replicate (n balls, M boxes)
  sim_vmr <- replicate(B, {
    cnt <- as.vector(rmultinom(1, size = n, prob = rep(1/M, M)))
    var(cnt) / mean(cnt)
  })
  
  p_up   <- (1 + sum(sim_vmr >= vmr_obs)) / (B + 1)
  p_low  <- (1 + sum(sim_vmr <= vmr_obs)) / (B + 1)
  p_two  <- min(1, 2 * min(p_up, p_low))
  list(VMR = vmr_obs, p_upper = p_up, p_lower = p_low, p_two = p_two, sim = sim_vmr)
}

nice_theme <- function(base = 14){
  theme_classic(base_size = base) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.position = "right",
      legend.key.size = unit(0.4, "cm")
    )
}

# --- Collectors for panels (must be defined before the loops) ---
qq_panels  <- list()    # "small", "medium", "large"
vmr_panels <- list()    # "10000", "25000", "50000"
ds_panels  <- list()    # "small_vs_medium", "small_vs_large"

# --- Helper: save a single-row supplemental figure from ggplot objects ---
save_sup_row <- function(plots, labels, stem,
                         width = 16, height = 5.5, dpi = 300, bg = "white") {
  stopifnot(length(plots) == length(labels))
  if (any(vapply(plots, is.null, logical(1)))) {
    bad <- which(vapply(plots, is.null, logical(1)))
    stop("One or more panels are NULL: indices ", paste(bad, collapse = ", "))
  }
  
  tagged <- Map(function(p, L) p + labs(tag = L), plots, labels)
  combined <- patchwork::wrap_plots(tagged, nrow = 1, ncol = length(tagged)) &
    theme(plot.tag.position = c(0.012, 0.98),
          plot.tag = element_text(face = "bold", size = 18))
  
  # always PNG
  ggsave(paste0(stem, ".png"),
         combined, width = width, height = height,
         units = "in", dpi = dpi, bg = bg, limitsize = FALSE)
  
  # optional PDF
  if (isTRUE(save_pdf)) {
    ggsave(paste0(stem, ".pdf"),
           combined, width = width, height = height,
           units = "in", device = "pdf", bg = bg, limitsize = FALSE)
  }
  
  invisible(combined)
}

# ============ NEW: Option-1 violin plotter (raw small for display) ============
# Inputs:
#   dt_small_raw  = raw small indels (de-duplicated, NOT collapsed)
#   dt_medium_c   = collapsed medium (your medium_c)
#   dt_large_c    = collapsed large   (your large_c)
#   keep_chrs     = factor order for chr1..chr10
#   out_file      = optional filename to save (PNG). If NULL, just returns the plot.
# ==============================================================================
plot_gap_violins_option1 <- function(dt_small_raw, dt_medium_c, dt_large_c,
                                     keep_chrs, out_file = "Fig2_gap_violins_v5.png",
                                     width = 16, height = 5.5, dpi = 300) {
  # per-chromosome palette
  chr_pal <- setNames(viridis::viridis(10, option = "plasma", begin = 0.1, end = 0.9), keep_chrs)
  
  theme_violin <- function(base=14){
    theme_minimal(base_size = base) +
      theme(
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(size = 0.3, colour = "grey80"),
        axis.title.x       = element_text(margin = margin(t = 6)),
        axis.title.y       = element_text(margin = margin(r = 6)),
        plot.title         = element_text(face = "bold", hjust = 0.5)
      )
  }
  
  # helper: compute forward gaps per chr for one size class
  gaps_one <- function(dt, size_lab){
    sp <- split(dt$mid, dt$chr)
    data.table::rbindlist(lapply(names(sp), function(chr){
      pos <- sp[[chr]]
      if (length(pos) < 2L) return(NULL)
      g <- diff(sort(unique(pos)))
      g <- g[g > 0]                # safety: drop any zero gaps
      if (!length(g)) return(NULL)
      data.table::data.table(size = size_lab, chr = chr, gap = g)
    }), use.names = TRUE, fill = TRUE)
  }
  
  # raw small for figure; collapsed medium/large
  by_size_fig <- list(
    small  = dt_small_raw,
    medium = dt_medium_c,
    large  = dt_large_c
  )
  
  gap_dt <- data.table::rbindlist(list(
    gaps_one(by_size_fig$small,  "small"),
    gaps_one(by_size_fig$medium, "medium"),
    gaps_one(by_size_fig$large,  "large")
  ), use.names = TRUE, fill = TRUE)
  
  # log10 transform + factor order; drop non-finite safely
  gap_dt[, log10_gap := log10(gap)]
  gap_dt <- gap_dt[is.finite(log10_gap)]
  gap_dt[, chr  := factor(chr,  levels = keep_chrs)]
  gap_dt[, size := factor(size, levels = c("small","medium","large"))]
  
  # panel builder (log10 y with power-of-10 human labels)
  make_panel <- function(dt, title, break_powers, ylim_powers){
    brks <- 10^break_powers
    ggplot(dt, aes(x = chr, y = log10_gap, fill = chr)) +
      geom_violin(scale = "width", trim = TRUE, colour = NA) +
      geom_boxplot(width = 0.15, fill = "white", colour = "black", alpha = 1,
                   outlier.size = 0.4) +
      stat_summary(fun = median, geom = "point", size = 1.8, colour = "black") +
      scale_fill_manual(values = chr_pal, guide = "none") +
      scale_x_discrete(drop = FALSE, limits = keep_chrs) +
      scale_y_continuous(breaks = log10(brks), labels = scales::comma(brks)) +
      coord_cartesian(ylim = c(min(ylim_powers), max(ylim_powers))) +
      labs(title = title,
           x = "Chromosome",
           y = expression("Nearest-neighbour distance (bp, log"[10]*")")) +
      theme_violin(14)
  }
  
  p_small  <- make_panel(gap_dt[size=="small"],  "Small (1–50 bp)",
                         break_powers = 0:4,  ylim_powers = c(0, 4))
  p_medium <- make_panel(gap_dt[size=="medium"], "Medium (100–500 bp)",
                         break_powers = 0:6,  ylim_powers = c(0, 6))
  p_large  <- make_panel(gap_dt[size=="large"],  "Large (0.5–50 kb)",
                         break_powers = 1:6,  ylim_powers = c(1, 6))
  
  p <- (p_small  + labs(tag = "A")) |
    (p_medium + labs(tag = "B")) |
    (p_large  + labs(tag = "C"))
  p <- p & theme(plot.tag = element_text(face = "bold", size = 18),
                 plot.tag.position = c(0.01, 0.98))
  
  if (!is.null(out_file)) {
    save_plot(p, sub("\\.png$", "", out_file), width = width, height = height, dpi = dpi, bg = "white")
  }
  return(p)
}

# -------------------------
# 2) Load data & preprocess
# -------------------------
# Chromosome lengths
cs <- fread(chr_sizes, col.names = c("chr","start0","end"))
cs <- cs[chr %in% keep_chrs]
chr_len <- setNames(cs$end, cs$chr)

# Indels → midpoints
dt_small  <- read_bed_midpoints(bed_small,  keep_chrs)
dt_medium <- read_bed_midpoints(bed_medium, keep_chrs)
dt_large  <- read_bed_midpoints(bed_large,  keep_chrs)

# De-duplicate exact (chr,mid)
dt_small  <- unique(dt_small)
dt_medium <- unique(dt_medium)
dt_large  <- unique(dt_large)

# Collapse likely complex events (≤3 bp)
small_c  <- collapse_midpoints(dt_small,  radius = collapse_r_main)
medium_c <- collapse_midpoints(dt_medium, radius = collapse_r_main)
large_c  <- collapse_midpoints(dt_large,  radius = collapse_r_main)

sizes <- c("small","medium","large")
by_size <- list(
  small  = small_c,
  medium = medium_c,
  large  = large_c
)

# -------------------------
# 3) Primary spacing metric (figure only; raw small for display)
# -------------------------
p_violin <- plot_gap_violins_option1(
  dt_small_raw = dt_small,   # RAW small (de-duplicated, NOT collapsed)
  dt_medium_c  = medium_c,   # collapsed medium
  dt_large_c   = large_c,    # collapsed large
  keep_chrs    = keep_chrs,
  out_file     = "Fig2_gap_violins_v5.png"
)

# -------------------------
# 4) Clustering tests
# -------------------------
# A) Exponential gap test (parametric bootstrap)
gap_res <- rbindlist(lapply(names(by_size), function(sz){
  dt <- by_size[[sz]]
  sp <- split(dt$mid, dt$chr)
  rbindlist(lapply(names(sp), function(chr){
    pos <- sp[[chr]]
    L   <- chr_len[[chr]]
    gt  <- gap_test_bootstrap(pos, L, B = B_boot)
    data.table(size = sz, chr = chr, n = length(pos),
               p_gap = gt$p, Tobs = gt$Tobs)
  }), fill = TRUE, use.names = TRUE)
}), fill = TRUE)
gap_res[, p_gap_adj := p.adjust(p_gap, method = "BH")]
fwrite(gap_res, "gap_bootstrap_summary.tsv", sep = "\t")

# QQ + envelope plots (one per size class, faceted by chromosome) — roomier facets + larger aggregate
for (sz in names(by_size)) {
  dt <- by_size[[sz]]
  sp <- split(dt$mid, dt$chr)
  
  qq_list <- lapply(names(sp), function(chr_name) {
    pos <- sp[[chr_name]]
    if (length(pos) < 3L) return(NULL)   # need at least 3 points to have 2 gaps
    L   <- chr_len[[chr_name]]
    qq  <- gap_QQ_envelope(pos, L, B = B_boot)
    if (is.null(qq)) return(NULL)
    qq$chr <- chr_name
    qq
  })
  
  qq_df <- data.table::rbindlist(qq_list, fill = TRUE)
  if (nrow(qq_df) == 0L) next
  
  p_qq <- ggplot(qq_df, aes(x = q_theory, y = q_obs)) +
    geom_ribbon(aes(ymin = env_low, ymax = env_high, fill = chr),
                alpha = 0.15, show.legend = FALSE) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_point(size = 0.9) +
    facet_wrap(~ chr, scales = "free", ncol = 5) +  # force 5×2 grid so facets are larger
    labs(
      title = paste0("QQ of rescaled gaps vs Exp(1) with bootstrap envelopes — ", sz),
      x = "Theoretical quantiles (Exp(1))",
      y = "Observed rescaled gap quantiles"
    ) +
    nice_theme(13) +
    theme(
      strip.text    = element_text(size = 11),
      axis.text     = element_text(size = 9),
      panel.spacing = unit(0.9, "lines"),
      plot.margin   = margin(10, 12, 10, 12)
    )
  
  # Saving per-size panel larger helps if you also export these standalone
  save_plot(p_qq, paste0("Supp_gap_QQ_envelopes_", sz), width = 22, height = 12, dpi = 300, bg = "white")
  
  qq_panels[[sz]] <- p_qq  # store for aggregation
}

# Aggregate S1 (A=small, B=medium, C=large)
save_sup_row(
  plots  = list(qq_panels[["small"]], qq_panels[["medium"]], qq_panels[["large"]]),
  labels = c("A", "B", "C"),
  stem   = "Supp_Fig_S1_QQ_envelopes",
  width  = 25,
  height = 9,
  dpi    = 300
)

# B) Window over-dispersion (VMR) with MC p-values at multiple window sizes
vmr_tab <- rbindlist(lapply(names(by_size), function(sz){
  dt <- by_size[[sz]]
  sp <- split(dt$mid, dt$chr)   # pre-split once
  rbindlist(lapply(names(chr_len), function(chr_name){
    pos <- sp[[chr_name]]
    L   <- chr_len[[chr_name]]
    rbindlist(lapply(w_list, function(w){
      vt <- vmr_test(pos, L, w = w, B = B_vmr)
      data.table(size = sz, chr = chr_name, w = w, VMR = vt$VMR,
                 p_upper = vt$p_upper, p_lower = vt$p_lower, p_two = vt$p_two)
    }))
  }), use.names = TRUE)
}))
# Adjust per window size across 3*10 tests
vmr_tab <- vmr_tab %>% group_by(w) %>%
  mutate(p_upper_adj = p.adjust(p_upper, "BH"),
         p_lower_adj = p.adjust(p_lower, "BH"),
         p_two_adj   = p.adjust(p_two,   "BH")) %>% ungroup()
fwrite(vmr_tab, "vmr_summary.tsv", sep = "\t")


# ---- Simple VMR figure: clearer spacing & larger combined output ----
for (w in w_list){
  sub <- vmr_tab %>%
    dplyr::filter(w == .env$w) %>%
    dplyr::mutate(
      chr  = factor(chr, levels = keep_chrs),
      size = factor(size, levels = c("small","medium","large")),
      sig  = dplyr::case_when(
        p_upper_adj < 0.001 ~ "***",
        p_upper_adj < 0.01  ~ "**",
        p_upper_adj < 0.05  ~ "*",
        TRUE ~ ""
      )
    )
  
  # dodge with padding so grouped bars don't collide
  pd <- position_dodge2(width = 0.85, preserve = "single", padding = 0.25)
  
  ymax <- max(2, max(sub$VMR, na.rm = TRUE) + 0.4)
  
  p_v <- ggplot(sub, aes(x = chr, y = VMR, fill = size)) +
    geom_col(position = pd, width = 0.7) +
    geom_hline(yintercept = 1, linetype = "dashed") +
    geom_text(aes(label = sig, y = VMR + 0.05),
              position = pd, size = 3.6, vjust = 0) +
    scale_x_discrete(
      limits = keep_chrs,
      labels = function(x) sub("^chr", "", x),            # shorter labels
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    scale_fill_manual(
      values = c(small="#e41a1c", medium="#ff7f00", large="#377eb8"),
      name = "Size class"
    ) +
    labs(
      title = paste0("Index of dispersion (VMR) at window = ", scales::comma(w), " bp"),
      x = "Chromosome", y = "VMR (var/mean)"
    ) +
    coord_cartesian(ylim = c(0, ymax), clip = "off") +
    nice_theme(14) +
    theme(
      legend.position  = "top",
      legend.margin    = margin(b = 4),
      plot.margin      = margin(t = 8, r = 18, b = 8, l = 8),
      axis.text.x      = element_text(size = 11),
      axis.text.y      = element_text(size = 11),
      axis.title.x     = element_text(margin = margin(t = 6)),
      axis.title.y     = element_text(margin = margin(r = 6))
    )
  
  # Save single-panel files (units explicit; don't limit device size)
  save_plot(p_v, paste0("Supp_VMR_windows_", w), width = 10, height = 4.6, dpi = 300, bg = "white")
  
  vmr_panels[[as.character(w)]] <- p_v  # store for aggregation
}

# ---- Aggregate S2 (A=10 kb, B=25 kb, C=50 kb) with a wider canvas ----
save_sup_row(
  plots  = list(vmr_panels[["10000"]], vmr_panels[["25000"]], vmr_panels[["50000"]]),
  labels = c("A", "B", "C"),
  stem   = "Supp_Fig_S2_VMR",
  width  = 27,
  height = 6.0,
  dpi    = 300
)

# -------------------------
# 5) Downsampling comparisons (Small vs Medium / Large)
# -------------------------
downsample_compare <- function(dt_big, dt_ref, chr_len, R = 1000L){
  # Pre-split once per set
  sp_big <- split(dt_big$mid, dt_big$chr)
  sp_ref <- split(dt_ref$mid, dt_ref$chr)
  
  obs_med <- function(pos) {
    g <- forward_gaps(pos); if (length(g) == 0) return(NA_real_)
    median(log10(g), na.rm = TRUE)
  }
  
  # Observed per-chr medians
  med_big <- med_ref <- numeric(length(chr_len)); names(med_big) <- names(med_ref) <- names(chr_len)
  for (chr in names(chr_len)) {
    med_big[chr] <- obs_med(sp_big[[chr]])
    med_ref[chr] <- obs_med(sp_ref[[chr]])
  }
  obs_delta_genome <- median(med_big - med_ref, na.rm = TRUE)
  
  # Null replicates
  reps <- numeric(R)
  for (r in seq_len(R)) {
    deltas <- numeric(length(chr_len))
    for (chr in names(chr_len)) {
      pos_big <- sp_big[[chr]]; pos_ref <- sp_ref[[chr]]
      nb <- length(pos_big);   nr <- length(pos_ref)
      if (nr < 2L || nb < 2L) { deltas[chr] <- NA_real_; next }
      k <- min(nr, nb)
      samp <- sort(sample(pos_big, size = k, replace = FALSE))
      deltas[chr] <- obs_med(samp) - obs_med(pos_ref)
    }
    reps[r] <- median(deltas, na.rm = TRUE)
  }
  p  <- (1 + sum(abs(reps) >= abs(obs_delta_genome))) / (R + 1)
  ci <- quantile(reps, c(0.025, 0.975), na.rm = TRUE)
  list(obs = obs_delta_genome, reps = reps, p = p, ci = ci)
}

ds_results <- list()

for (pr in pairs_ds){
  a <- pr[1]; b <- pr[2]
  dt_a <- by_size[[a]]
  dt_b <- by_size[[b]]
  res  <- downsample_compare(dt_a, dt_b, chr_len, R = R_down)
  ds_results[[paste0(a,"_vs_",b)]] <- res
  
  df <- data.frame(delta = res$reps)
  
  # X-limits must include BOTH the null reps and the observed value
  xr   <- range(c(df$delta, res$obs), na.rm = TRUE)
  xpad <- if (diff(xr) == 0) 0.1 else diff(xr) * 0.06
  xlims <- c(xr[1] - xpad, xr[2] + xpad)
  
  # Build once to learn ggplot's actual bin counts (so y headroom is correct)
  p_base <- ggplot(df, aes(x = delta)) +
    geom_histogram(bins = 40, fill = "grey85", color = "grey50", linewidth = 0.3) +
    labs(
      title = paste0("Downsampling null: \u0394 median log\u2081\u2080-gaps (", a, " – ", b, ")"),
      x = expression(Delta~" median(log"[10]*" gap)"),
      y = "Replicates"
    ) +
    scale_x_continuous(limits = xlims, expand = expansion(mult = c(0.02, 0.02))) +
    # give generous top expand for the annotation
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.30))) +
    nice_theme(13) +
    theme(
      plot.margin = margin(16, 22, 12, 18),
      plot.title  = element_text(margin = margin(b = 6)),
      axis.title.x = element_text(margin = margin(t = 6)),
      axis.title.y = element_text(margin = margin(r = 6))
    )
  
  gb <- ggplot_build(p_base)
  y_max <- max(gb$data[[1]]$count, na.rm = TRUE)
  
  # Final plot: add the red observed line and an unclipped label above bars
  p <- p_base +
    geom_vline(xintercept = res$obs, color = "#E41A1C", linewidth = 1) +
    annotate("text",
             x = res$obs, y = y_max * 1.10, vjust = 0,
             label = paste0("obs=", sprintf("%.3f", res$obs),
                            "\nMC p=", sprintf("%.3g", res$p)),
             color = "#E41A1C", size = 3.6)

  save_plot(p, paste0("Supp_downsampling_", a, "_vs_", b), width = 9, height = 5.2, dpi = 300, bg = "white")
  
  ds_panels[[paste0(a,"_vs_",b)]] <- p
}

# Aggregate S3 (A=small vs medium, B=small vs large) — wider canvas
save_sup_row(
  plots  = list(ds_panels[["small_vs_medium"]], ds_panels[["small_vs_large"]]),
  labels = c("A", "B"),
  stem   = "Supp_Fig_S3_Downsampling",
  width  = 14,
  height = 5.2,
  dpi    = 300
)

# -------------------------
# 6) Chromosome-allocation tests
# -------------------------
counts_list <- lapply(by_size, function(dt){
  as.integer(table(factor(dt$chr, levels = keep_chrs)))
})
names(counts_list) <- names(by_size)

# Goodness-of-fit per size class
p_exp <- chr_len / sum(chr_len)

gof_test <- function(counts, p_exp){
  obs <- counts
  N   <- sum(obs)
  gt  <- suppressWarnings(chisq.test(obs, p = p_exp))  # GOF
  E   <- N * p_exp
  # standardized residuals (Haberman z)
  std_resid <- (obs - E) / sqrt(E * (1 - p_exp))
  pvals     <- 2 * pnorm(-abs(std_resid))
  w <- sqrt(unname(gt$statistic) / N)      # Cohen's w
  tab <- data.frame(chr = names(chr_len),
                    observed = obs,
                    expected = E,
                    std_resid = round(std_resid, 2),
                    p_value   = signif(pvals, 3),
                    enriched  = ifelse(std_resid >  2, "over",
                                       ifelse(std_resid < -2, "under", "ns")))
  list(test = gt, table = tab, w = w)
}

gof_results <- lapply(counts_list, gof_test, p_exp = p_exp)

# Save GOF tables
for(sz in names(gof_results)){
  fwrite(as.data.table(gof_results[[sz]]$table),
         paste0("gof_posthoc_", sz, ".tsv"), sep = "\t")
}
cat("\n--- A) χ² goodness-of-fit per size class (expected ∝ chromosome length) ---\n")
for (sz in names(gof_results)){
  gt <- gof_results[[sz]]$test
  w  <- gof_results[[sz]]$w
  cat(sprintf("  %8s: χ²=%.1f, df=%d, p=%s,  Cohen's w=%.3f\n",
              sz, unname(gt$statistic), unname(gt$parameter),
              format.pval(unname(gt$p.value), digits = 3), w))
}

# Independence (3×10)
ctab <- do.call(rbind, counts_list)
rownames(ctab) <- names(by_size); colnames(ctab) <- keep_chrs
ti <- suppressWarnings(chisq.test(ctab))
chi2 <- unname(ti$statistic)
df   <- unname(ti$parameter)
pval <- unname(ti$p.value)
Ntot <- sum(ctab)
V    <- sqrt(chi2 / (Ntot * min(nrow(ctab)-1, ncol(ctab)-1)))
cat("\n--- B) χ² test of independence (size × chromosome) ---\n")
cat(sprintf("  χ²=%.1f, df=%d, p=%s,  Cramér's V=%.3f\n",
            chi2, df, format.pval(pval, digits = 3), V))

stdres_df <- as.data.frame(as.table(ti$stdres)) %>%
  dplyr::rename(size = Var1, chr = Var2, std_resid = Freq) %>%
  dplyr::mutate(p_value = 2 * pnorm(-abs(std_resid)),
                enriched = dplyr::case_when(
                  std_resid >  2 ~ "over",
                  std_resid < -2 ~ "under",
                  TRUE ~ "ns"
                ))
fwrite(as.data.table(stdres_df), "independence_stdresiduals.tsv", sep = "\t")

# -------------------------
# 7) Sensitivity: collapse radii 1 & 5 bp (tables only)
# -------------------------
sens_tab <- rbindlist(lapply(collapse_r_sens, function(r){
  ss  <- collapse_midpoints(dt_small,  radius = r)
  mm  <- collapse_midpoints(dt_medium, radius = r)
  ll  <- collapse_midpoints(dt_large,  radius = r)
  cnt <- list(
    small  = as.integer(table(factor(ss$chr, levels = keep_chrs))),
    medium = as.integer(table(factor(mm$chr, levels = keep_chrs))),
    large  = as.integer(table(factor(ll$chr, levels = keep_chrs)))
  )
  gof <- lapply(cnt, gof_test, p_exp = p_exp)
  rbindlist(lapply(names(gof), function(sz){
    data.table(radius = r, size = sz,
               chisq = unname(gof[[sz]]$test$statistic),
               df    = unname(gof[[sz]]$test$parameter),
               p     = unname(gof[[sz]]$test$p.value),
               w     = gof[[sz]]$w)
  }))
}))
fwrite(sens_tab, "sensitivity_collapse_radius_gof.tsv", sep = "\t")

cat("\nAll analyses completed.\n")

