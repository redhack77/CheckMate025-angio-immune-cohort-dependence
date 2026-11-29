# Base-R cross-implementation check; writes aggregate measurements only.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2]))
input_dir <- file.path(args[1], "extended", "analysis", "inputs")
score_file <- file.path(input_dir, "Enrichment-Angio-Immune-Clusters-Braun.txt")
tab <- read.delim(score_file, header = FALSE, check.names = FALSE, stringsAsFactors = FALSE,
                  quote = "", comment.char = "", colClasses = "character")
ids <- unlist(tab[1L, -1L], use.names = FALSE)
archive_labels <- as.integer(sub("^C", "", as.character(unlist(tab[2L, -1L]))))
features <- data.matrix(as.data.frame(lapply(tab[-(1:7), -1L], as.numeric), check.names = FALSE))
bridge <- read.csv(file.path(input_dir, "identity_bridge.csv"), stringsAsFactors = FALSE)
stopifnot(identical(dim(features), c(91L, 311L)), all(is.finite(features)), !anyNA(archive_labels),
          !anyDuplicated(ids), !anyDuplicated(bridge$author_column), setequal(bridge$author_column, ids))
keep <- which(bridge$Cohort[match(ids, bridge$author_column)] == "CM-025")
n <- length(keep)
stopifnot(n == 250L)
scores_cor <- cor(features, method = "pearson")
d_tree <- hclust(dist(scores_cor[keep, keep]), method = "complete")
f_tree <- hclust(as.dist(as.matrix(dist(scores_cor))[keep, keep]), method = "complete")
align <- function(tree) {
  cut <- cutree(tree, k = 3L)
  perms <- as.matrix(expand.grid(rep(list(1:3), 3)))
  perms <- perms[apply(perms, 1, function(x) length(unique(x)) == 3L), , drop = FALSE]
  matching <- apply(perms, 1, function(p) sum(p[cut] == archive_labels[keep]))
  stopifnot(sum(matching == max(matching)) == 1L)
  unname(perms[which.max(matching), ][cut])
}
d_classes <- align(d_tree)
f_classes <- align(f_tree)
clades <- function(tree) {
  joins <- vector("list", n - 1L)
  keys <- function(node) if (node < 0L) -node else joins[[node]]
  for (i in seq_len(n - 1L)) {
    joins[[i]] <- sort(c(keys(tree$merge[i, 1L]), keys(tree$merge[i, 2L])))
  }
  # Include the leaves; remove the root at full size n.
  all <- c(lapply(seq_len(n), identity), joins[-(n - 1L)])
  setNames(all, vapply(all, function(s) paste(s, collapse = ","), ""))
}
a <- clades(d_tree)
b <- clades(f_tree)
shared <- a[intersect(names(a), names(b))]
common_sizes <- lengths(shared)
# Count maximal eligible shared patient sets independently via proper containment.
blocks <- function(left, right) {
  target <- which(d_classes == left & f_classes == right)
  eligible <- shared[vapply(shared, function(s) all(s %in% target), FALSE)]
  maximal <- eligible[!vapply(eligible, function(s)
    any(vapply(eligible, function(t) length(t) > length(s) && all(s %in% t), FALSE)), FALSE)]
  stopifnot(setequal(unlist(maximal, use.names = FALSE), target), sum(lengths(maximal)) == length(target))
  unname(sort(lengths(maximal), decreasing = TRUE))
}
d2_f3 <- blocks(2L, 3L)
d3_f2 <- blocks(3L, 2L)
report <- c(
  checkmate025_n = n,
  n_proper_internal_clades_in_one_tree = n - 2L,
  n_exact_common_proper_clades = sum(common_sizes > 1L),
  largest_exact_common_proper_clade_size = max(common_sizes),
  dynamic_C2_fixed_C3 = sum(d2_f3),
  dynamic_C3_fixed_C2 = sum(d3_f2),
  n_common_blocks_dynamic_C2_fixed_C3 = length(d2_f3),
  n_common_blocks_dynamic_C3_fixed_C2 = length(d3_f2),
  largest_common_block_across_C3 = max(d2_f3, d3_f2),
  c3_disagreement_all = sum((f_classes == 3L) != (d_classes == 3L)),
  all_disagreements = sum(d_classes != f_classes),
  dynamic_vs_archive = sum(d_classes != archive_labels[keep]),
  fixed_vs_archive = sum(f_classes != archive_labels[keep])
)
write.table(data.frame(measure = names(report), value = unname(report)), file = args[2],
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
