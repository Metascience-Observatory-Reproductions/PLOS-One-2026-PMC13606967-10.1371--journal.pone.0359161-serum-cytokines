# Regenerate the reproduced cells of the S1 Dataset of Bai et al. 2026 (PLOS One e0359161)
# with base R and compare them with the transcriptions.
# Each sheet restarts set.seed(123); block (column j, group g) is rnorm(10, mean, sd) at
# draws 40*(j-1) + 10*(g-1) + 0..9.
# Run:  Rscript replay.R   (exits non-zero if any cell other than the three listed lipid
#                           cells fails to reproduce)

groups <- c("NC", "MC", "LD", "HD")

# 7 significant digits, at most 6 decimal places (cytokine sheet)
sig7 <- function(x) round(x, pmin(6, 6 - floor(log10(abs(x)))))
dec2 <- function(x) round(x, 2)

# sheet, transcription, number of columns, stored precision, and blocks:
# column number, column name, group number, mean, sd
sheets <- list(
  list(name = "inflammatory_cytokines_data.xlsx", csv = "inflammatory_cytokines_data.csv",
       ncol = 4, stored = sig7,
       blocks = data.frame(
         j = rep(1:4, each = 4),
         col = rep(c("IL1\u03b2(pg/mL)", "IL18(pg/mL)", "TNF-\u03b1(pg/mL)", "CRP(mg/L)"), each = 4),
         g = rep(1:4, 4),
         mean = c(50, 150, 100, 60, 30, 100, 70, 40, 20, 80, 60, 35, 1, 5, 3, 1.5),
         sd = c(5, 10, 8, 6, 3, 8, 5, 4, 2, 5, 4, 3, 0.1, 0.4, 0.3, 0.2))),
  list(name = "weight_data.xlsx", csv = "s1_dataset/weight_data.csv", ncol = 3, stored = dec2,
       blocks = data.frame(j = 1, col = "Initial_Weight", g = 1:4,
                           mean = c(22.5, 22.6, 22.7, 22.8), sd = c(1.2, 1.1, 1.0, 1.1))),
  list(name = "lipid_data.xlsx", csv = "s1_dataset/lipid_data.csv", ncol = 4, stored = dec2,
       blocks = data.frame(j = c(1, 2, 3, 4, 4),
                           col = c("TC(mmol/L)", "TG(mmol/L)", "LDL(mmol/L)", "HDL(mmol/L)", "HDL(mmol/L)"),
                           g = c(1, 1, 1, 1, 4),
                           mean = c(4.5, 1.2, 2.0, 1.2, 1.2), sd = c(0.3, 0.2, 0.2, 0.1, 0.2)))
)
expected_misses <- c("lipid_data.xlsx NC-01 LDL(mmol/L)", "lipid_data.xlsx HD-04 HDL(mmol/L)",
                     "lipid_data.xlsx HD-10 HDL(mmol/L)")

misses <- c()
n_all <- 0
for (s in sheets) {
  pub <- read.csv(s$csv, check.names = FALSE, encoding = "UTF-8", stringsAsFactors = FALSE)
  set.seed(123)
  z <- rnorm(40 * s$ncol)
  for (k in seq_len(nrow(s$blocks))) {
    b <- s$blocks[k, ]
    first <- 40 * (b$j - 1) + 10 * (b$g - 1)
    gen <- b$mean + b$sd * z[first + 1:10]
    rows <- 10 * (b$g - 1) + 1:10
    ok <- s$stored(gen) == pub[[b$col]][rows]
    cat(sprintf("%-33s %-14s %s  draws %3d-%3d  %d of 10\n", s$name, b$col, groups[b$g],
                first, first + 9, sum(ok)))
    if (any(!ok)) misses <- c(misses, paste(s$name, pub[["Sample-ID"]][rows][!ok], b$col))
    n_all <- n_all + 10
  }
}
n_claimed <- n_all - length(expected_misses)
cat(sprintf("%d of %d claimed cells reproduced in R\n", n_all - length(misses), n_claimed))
quit(status = if (setequal(misses, expected_misses)) 0 else 1)
