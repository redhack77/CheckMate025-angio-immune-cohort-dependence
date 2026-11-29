# Regenerate the revised main Fig 2 from the 60-row subset summary (S1 Table).
# R 4.5.3, Cairo with TIFF/LZW support and Arial were used for the candidate.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript redraw_Fig2_20261120.R subsets.csv Fig2.tif")
}
if (file.exists(args[2L])) stop("Choose a new output file.")
subsets <- read.csv(args[1L], stringsAsFactors = FALSE)
cohorts <- c("JAVELIN", "Braun", "CM025")
retained <- c(JAVELIN = 580L, Braun = 248L, CM025 = 200L)
stopifnot(nrow(subsets) == 60L, setequal(subsets$cohort, cohorts))

values <- list()
labels <- character()
for (cohort in cohorts) {
  s <- subsets[subsets$cohort == cohort, ]
  s <- s[order(s$rep), ]
  stopifnot(identical(s$rep, 0:19), all(s$n == retained[[cohort]]),
            all(s$C3_boundary_changes <= s$changed), all(s$changed <= s$n),
            all(s$C3_boundary_changes >= 0),
            all(abs(s$overall_change_rate - s$changed / s$n) < 1e-12),
            all(abs(s$C3_boundary_change_rate - s$C3_boundary_changes / s$n) < 1e-12))
  values <- c(values, list(100 * s$overall_change_rate,
                           100 * s$C3_boundary_change_rate))
  labels <- c(labels, paste(cohort, "Any change", sep = "\n"),
              paste(cohort, "Crossed C3", sep = "\n"))
}
stopifnot(max(unlist(values)) <= 35)

grDevices::tiff(args[2L], width = 2250, height = 1500, res = 300, type = "cairo",
                compression = "lzw", pointsize = 10, family = "Arial", bg = "white")
par(mar = c(5, 5, 2, 2))
boxplot(values, names = labels, col = rep(c("#4477AA", "#EE9944"), 3),
        ylab = "Patients with change / all retained patients (%)",
        outline = FALSE, ylim = c(0, 35))
for (i in seq_along(values)) {
  k <- seq_along(values[[i]])
  points(i + 0.06 * sin(k), values[[i]], pch = 16, cex = 0.5)
}
invisible(dev.off())
