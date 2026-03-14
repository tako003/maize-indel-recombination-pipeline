#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
})

cat("\n=== InDel chromosome-distribution tests (v5) ===\n")

# --------------------------
# 0) File paths (v5)
# --------------------------
chrom_size_file <- "B73_chr1-10_size_v5.bed"          # either 2-col (chr, len) or 3-col (chr, 0, end)
indel_files <- list(
  small  = "indels_1-50bp_all_v5_3col.bed",
  medium = "medium_indels_cleaned_v5.bed",
  large  = "large_indels_cleaned_v5.bed"
)

# --------------------------
# 1) Load chromosome sizes
# --------------------------
cs <- fread(chrom_size_file, header = FALSE)
if (ncol(cs) == 3) {
  setnames(cs, c("chr","start0","end"))
  cs[, len := as.numeric(end) - as.numeric(start0)]
} else if (ncol(cs) == 2) {
  setnames(cs, c("chr","len"))
} else {
  stop("chrom_size_file must be 2 or 3 columns.")
}
cs[, chr := as.character(chr)]
# keep only chr1..chr10 in the order given by the file
keep_chrs <- cs$chr
chr_len   <- setNames(cs$len, cs$chr)

cat(sprintf("Loaded chromosome lengths for %d chromosomes: %s\n",
            length(keep_chrs), paste(keep_chrs, collapse=", ")))

# --------------------------
# 2) Load InDels and make counts per chromosome
# --------------------------
read_bed_counts <- function(path, keep_chrs){
  dt <- fread(path, header = FALSE, col.names = c("chr","start0","end1"))
  dt[, chr := as.character(chr)]
  # if needed, add "chr" prefix
  if (!all(str_detect(dt$chr, "^chr"))) dt[, chr := paste0("chr", chr)]
  dt <- dt[chr %in% keep_chrs]
  # counts on keep_chrs (including zeros)
  as.integer(table(factor(dt$chr, levels = keep_chrs)))
}

counts_list <- lapply(indel_files, read_bed_counts, keep_chrs = keep_chrs)
# sanity
sizes <- names(counts_list)
for (sz in sizes) {
  cat(sprintf("Loaded %s InDels: N = %s\n", sz, format(sum(counts_list[[sz]]), big.mark=",")))
}

# --------------------------
# 3) Helper: GOF per size
# --------------------------
gof_test <- function(counts, chr_len) {
  stopifnot(length(counts) == length(chr_len))
  N <- sum(counts)
  p <- chr_len / sum(chr_len)
  # chisq GOF with specified expected proportions
  gt <- suppressWarnings(chisq.test(counts, p = p, rescale.p = TRUE))
  # Cohen's w
  w  <- sqrt(unname(gt$statistic) / N)
  # expected & standardized residuals (z)
  E  <- N * p
  r  <- (counts - E) / sqrt(N * p * (1 - p))
  pz <- 2 * pnorm(-abs(r))
  out_tbl <- data.frame(
    chr        = names(chr_len),
    observed   = counts,
    expected   = round(E, 1),
    std_resid  = round(r, 2),
    p_value    = signif(pz, 3),
    enriched   = ifelse(r >  2, "over",
                        ifelse(r < -2, "under", "ns")),
    row.names  = NULL,
    check.names = FALSE
  )
  list(test = gt, w = w, table = out_tbl)
}

# --------------------------
# 4) Run GOF for each size
# --------------------------
cat("\n--- A) χ² goodness-of-fit per size class (expected ∝ chromosome length) ---\n")
gof_results <- lapply(counts_list, gof_test, chr_len = chr_len)

for (sz in sizes) {
  gt <- gof_results[[sz]]$test
  w  <- gof_results[[sz]]$w
  cat(sprintf("  %8s: χ²=%.1f, df=%d, p=%s,  Cohen's w=%.3f\n",
              sz,
              unname(gt$statistic),
              unname(gt$parameter),
              format.pval(gt$p.value, digits = 3),
              w))
  cat(sprintf("\nPost-hoc standardized residuals for %s InDels:\n", sz))
  print(gof_results[[sz]]$table, row.names = FALSE)
  cat("\n")
}

# --------------------------
# 5) χ² independence (3×10)
# --------------------------
cat("\n--- B) χ² test of independence (size × chromosome) ---\n")
ctab <- do.call(rbind, counts_list)
rownames(ctab) <- sizes
colnames(ctab) <- keep_chrs

ti <- suppressWarnings(chisq.test(ctab))  # 3x10
chi2 <- unname(ti$statistic)
df   <- unname(ti$parameter)
pval <- unname(ti$p.value)
Ntot <- sum(ctab)
V    <- sqrt(chi2 / (Ntot * min(nrow(ctab) - 1, ncol(ctab) - 1)))

cat(sprintf("  χ²=%.1f, df=%d, p=%s,  Cramér's V=%.3f\n",
            chi2, df, format.pval(pval, digits = 3), V))

# Standardized residuals per cell (z-scores)
stdres_df <- as.data.frame(as.table(ti$stdres)) |>
  dplyr::rename(size = Var1, chr = Var2, std_resid = Freq) |>
  dplyr::mutate(p_value = 2 * pnorm(-abs(std_resid)),
                enriched = dplyr::case_when(
                  std_resid >  2 ~ "over",
                  std_resid < -2 ~ "under",
                  TRUE           ~ "ns"
                ))

cat("\nTop drivers (|std_resid| ≥ 2):\n")
print(stdres_df %>% filter(abs(std_resid) >= 2) %>%
        arrange(desc(abs(std_resid))) %>% head(20), row.names = FALSE)

# --------------------------
# 6) (Optional) write tables
# --------------------------
fwrite(stdres_df, file = "independence_stdres_3x10.tsv", sep = "\t")
for (sz in sizes) {
  fwrite(gof_results[[sz]]$table,
         file = sprintf("gof_by_chr_%s.tsv", sz), sep = "\t")
}

cat("\nDone. Wrote: independence_stdres_3x10.tsv and gof_by_chr_{small,medium,large}.tsv\n")