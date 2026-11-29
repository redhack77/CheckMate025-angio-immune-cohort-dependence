# Post hoc distribution of three previously selected archived scores within original C2.
# Usage: Rscript --vanilla c2_destinations.R BASE_RUN NEW_AGGREGATE_TSV
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2]))
inputs <- file.path(args[1], "extended", "analysis", "inputs")
scores <- read.delim(file.path(inputs, "Enrichment-Angio-Immune-Clusters-Braun.txt"),
                     header = FALSE, colClasses = "character", quote = "",
                     comment.char = "", check.names = FALSE)
ids <- unlist(scores[1, -1], use.names = FALSE)
inherited <- as.integer(sub("^C", "", unlist(scores[2, -1], use.names = FALSE)))
score_names <- scores[-(1:7), 1]
values <- as.matrix(data.frame(lapply(scores[-(1:7), -1], as.numeric), check.names = FALSE))
rownames(values) <- score_names
bridge <- read.csv(file.path(inputs, "identity_bridge.csv"), stringsAsFactors = FALSE)
stopifnot(identical(dim(values), c(91L, 311L)), !anyDuplicated(score_names),
          all(is.finite(values)), !anyDuplicated(ids), !anyDuplicated(bridge$author_column),
          setequal(bridge$author_column, ids), all(inherited %in% 1:3))
trial <- which(bridge$Cohort[match(ids, bridge$author_column)] == "CM-025")
stopifnot(length(trial) == 250L)
trial_profiles <- cor(values[, trial, drop = FALSE], method = "pearson")
cut_labels <- cutree(hclust(dist(trial_profiles), method = "complete"), k = 3)
# Name the three trial groups by maximum overlap on these same 250 patients.
maps <- as.matrix(expand.grid(1:3, 1:3, 1:3))
maps <- maps[apply(maps, 1, function(x) !anyDuplicated(x)), , drop = FALSE]
matches <- apply(maps, 1, function(x) sum(x[cut_labels] == inherited[trial]))
stopifnot(nrow(maps) == 6L, sum(matches == max(matches)) == 1L,
          max(matches) == 194L)
restricted <- maps[which.max(matches), ][cut_labels]
original_c2 <- inherited[trial] == 2L
counts <- tabulate(restricted[original_c2], nbins = 3)
stopifnot(sum(original_c2) == 94L, identical(counts, c(28L, 42L, 24L)))
signatures <- c("AngiogenesisSignature", "HALLMARK_ANGIOGENESIS", "GO_T_CELL_ACTIVATION")
stopifnot(all(signatures %in% score_names))
result <- list()
for (label in 1:3) {
  take <- trial[original_c2 & restricted == label]
  for (signature in signatures) {
    q <- quantile(values[signature, take], c(.25, .50, .75), type = 7, names = FALSE)
    result[[length(result) + 1L]] <- data.frame(
      inherited_group = "C2", restricted_group = paste0("C", label),
      n = length(take), signature = signature, q1 = sprintf("%.10f", q[1]),
      median = sprintf("%.10f", q[2]), q3 = sprintf("%.10f", q[3])
    )
  }
}
write.table(do.call(rbind, result), file = args[2], sep = "\t",
            quote = FALSE, row.names = FALSE)
