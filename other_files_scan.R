# Do the other five spreadsheets of the S1 Dataset follow R's rnorm() stream like the cytokine
# sheet does?  For each numeric column, each group of 10 mice (in sheet order) is fitted as
# a + b * z against every 10-draw window of rnorm() after set.seed(s), for common seeds s.
# A window "fits" when the root-mean-square residual is below half the column's last printed
# digit (the coarsest in the block).  The cytokine sheet is included as a positive control.
#
# Input: the transcriptions in s1_dataset/ (written by s1_dataset_extract.py) and, as the
# positive control, inflammatory_cytokines_data.csv.
# Run:   Rscript other_files_scan.R   (writes screen/other_files_scan.csv)

seeds <- c(1, 42, 123, 1234, 12345, 2023, 2024, 2025, 2026, 100, 0, 7, 10, 2020)
n_draws <- 5000
windows <- list()
for (s in seeds) {
  set.seed(s)
  z <- rnorm(n_draws)
  Z <- embed(z, 10)[, 10:1]                     # row k = draws k-1 .. k+8 (0-based start k-1)
  Zc <- Z - rowMeans(Z)
  windows[[as.character(s)]] <- list(Zc = Zc, ss = rowSums(Zc^2))
}

decimals <- function(v) {
  s <- format(v, scientific = FALSE, digits = 15, trim = TRUE)
  max(nchar(sub("^[^.]*\\.?", "", s)))
}

res <- data.frame()
files <- c("inflammatory_cytokines_data.csv", list.files("s1_dataset", pattern = "\\.csv$", full.names = TRUE))
for (f in files) {
  x <- read.csv(f, check.names = FALSE)
  for (cn in names(x)) {
    v <- x[[cn]]
    if (!is.numeric(v) || cn %in% c("sheet_row", "Replicate")) next
    for (g in seq(1, length(v) - 9, by = 10)) {
      y <- v[g:(g + 9)]
      if (any(is.na(y)) || sd(y) == 0) next
      yc <- y - mean(y)
      half <- 0.5 * 10^(-min(sapply(y, decimals)))   # half the coarsest printed step in the block
      best <- c(Inf, NA, NA)
      for (s in names(windows)) {
        w <- windows[[s]]
        cr <- as.vector(w$Zc %*% yc)
        sse <- sum(yc^2) - cr^2 / w$ss
        k <- which.min(sse)
        rms <- sqrt(max(sse[k], 0) / 10)
        if (rms < best[1]) best <- c(rms, as.numeric(s), k - 1)
      }
      res <- rbind(res, data.frame(file = basename(f), column = cn, rows = sprintf("%d-%d", g, g + 9),
                                   best_rms = signif(best[1], 3), half_step = half,
                                   seed = best[2], first_draw = best[3],
                                   fits = best[1] < half))
    }
  }
}
dir.create("screen", showWarnings = FALSE)
write.csv(res, "screen/other_files_scan.csv", row.names = FALSE)
for (f in unique(res$file)) {
  r <- res[res$file == f, ]
  cat(sprintf("%-34s %3d blocks of 10, %3d fit a window\n", f, nrow(r), sum(r$fits)))
}
cat(sprintf("%d of %d blocks fit (draws 0-%d of %d seeds)\n", sum(res$fits), nrow(res), n_draws - 1,
            length(seeds)))
