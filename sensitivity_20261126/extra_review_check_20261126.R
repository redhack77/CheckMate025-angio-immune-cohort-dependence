# Independent base-R verification of the 26 November 2026 post hoc sensitivity analyses
# Usage: Rscript --vanilla extra_review_check_20261126.R <private_run_dir>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript --vanilla extra_review_check_20261126.R <private_run_dir>")
run_dir <- args[1]

raw_lines <- readLines(file.path(run_dir, "extended/analysis/inputs/Enrichment-Angio-Immune-Clusters-Braun.txt"), warn = FALSE)
parts <- strsplit(raw_lines, "\t", fixed = TRUE)
ids <- parts[[1]][-1]
raw_c <- parts[[2]][-1]
score_parts <- tail(parts, 91)
X <- t(do.call(rbind, lapply(score_parts, function(r) as.numeric(r[-1]))))
stopifnot(nrow(X) == 311, ncol(X) == 91)

y_braun <- match(raw_c, c("C1", "C2", "C3"))
stopifnot(all(table(y_braun) == c(105, 117, 89)))

bridge <- read.csv(file.path(run_dir, "extended/analysis/inputs/identity_bridge.csv"), stringsAsFactors = FALSE)
ord <- match(ids, bridge$author_column)
stopifnot(!any(is.na(ord)))
bridge_ord <- bridge[ord, ]
cm_idx <- which(grepl("025", bridge_ord$Cohort))
stopifnot(length(cm_idx) == 250)

best_align <- function(ref, new_lab) {
  perms <- list(c(1,2,3), c(1,3,2), c(2,1,3), c(2,3,1), c(3,1,2), c(3,2,1))
  best_ov <- -1L; best_map <- NULL
  for (p in perms) {
    m <- p[new_lab]
    ov <- sum(m == ref)
    if (ov > best_ov) { best_ov <- ov; best_map <- m }
  }
  list(labels = best_map, overlap = best_ov)
}

R311 <- cor(t(X))
D311 <- as.matrix(dist(R311, method = "euclidean"))
X250 <- X[cm_idx, ]
R250 <- cor(t(X250))
D250 <- as.matrix(dist(R250, method = "euclidean"))
y250 <- y_braun[cm_idx]

dyn250 <- best_align(y250, cutree(hclust(as.dist(D250), method = "complete"), k = 3))
fix250 <- best_align(y250, cutree(hclust(as.dist(D311[cm_idx, cm_idx]), method = "complete"), k = 3))
stopifnot(dyn250$overlap == 194, fix250$overlap == 216)

is_nivo <- grepl("nivo", bridge_ord$Arm[cm_idx], ignore.case = TRUE)
stopifnot(sum(is_nivo) == 120, sum(!is_nivo) == 130)
chg <- dyn250$labels != y250
c3_ent <- (y250 != 3) & (dyn250$labels == 3)
c3_ret <- (y250 == 3) & (dyn250$labels == 3)
cat("=== R CHECK 1: ARM BALANCE ===\n")
cat(sprintf("Changed 56: Nivo=%d Ever=%d | Unchanged 194: Nivo=%d Ever=%d | Fisher p=%.4f\n",
            sum(chg & is_nivo), sum(chg & !is_nivo), sum(!chg & is_nivo), sum(!chg & !is_nivo),
            fisher.test(matrix(c(sum(chg & is_nivo), sum(chg & !is_nivo), sum(!chg & is_nivo), sum(!chg & !is_nivo)), nrow=2))$p.value))
cat(sprintf("C3 Entrants 24: Nivo=%d Ever=%d | C3 Retained 72: Nivo=%d Ever=%d | Fisher p=%.4f\n",
            sum(c3_ent & is_nivo), sum(c3_ent & !is_nivo), sum(c3_ret & is_nivo), sum(c3_ret & !is_nivo),
            fisher.test(matrix(c(sum(c3_ent & is_nivo), sum(c3_ent & !is_nivo), sum(c3_ret & is_nivo), sum(c3_ret & !is_nivo)), nrow=2))$p.value))

sil_fn <- function(D, lab) {
  n <- length(lab)
  s <- numeric(n)
  u <- unique(lab)
  for (i in seq_len(n)) {
    same <- which(lab == lab[i] & seq_len(n) != i)
    a <- mean(D[i, same])
    b <- min(sapply(u[u != lab[i]], function(oc) mean(D[i, lab == oc])))
    s[i] <- (b - a) / max(a, b)
  }
  s
}
s_corr_euc <- sil_fn(D311, y_braun)
s_euc91 <- sil_fn(as.matrix(dist(X, method = "euclidean")), y_braun)
cat("=== R CHECK 2: SILHOUETTE MEDIANS (Braun 311) ===\n")
for (k in 1:3) {
  cat(sprintf("C%d (n=%d): corr-profile-Euc med=%.4f (neg=%.2f%%) | 91-score-Euc med=%.4f (neg=%.2f%%)\n",
              k, sum(y_braun == k), median(s_corr_euc[y_braun == k]), 100*mean(s_corr_euc[y_braun == k] < 0),
              median(s_euc91[y_braun == k]), 100*mean(s_euc91[y_braun == k] < 0)))
}

cat("=== R CHECK 3: ALTERNATIVE DISTANCES & LINKAGES (311 -> 250) ===\n")
run_v <- function(name, d311, d250, method) {
  l311 <- best_align(y_braun, cutree(hclust(as.dist(d311), method = method), k = 3))
  base250 <- l311$labels[cm_idx]
  l250 <- best_align(base250, cutree(hclust(as.dist(d250), method = method), k = 3))
  cat(sprintf("%-42s | 311_vs_pub=%3d/311 | 311->250 changed=%2d/250 (%.1f%%)\n",
              name, l311$overlap, 250 - l250$overlap, 100*(250 - l250$overlap)/250))
}
run_v("Published: Euc(cor) + complete", D311, D250, "complete")
run_v("Euc(cor) + average", D311, D250, "average")
run_v("Euc(cor) + ward.D2", D311, D250, "ward.D2")
run_v("Direct (1-r) + complete", 1 - R311, 1 - R250, "complete")
run_v("Direct (1-r) + average", 1 - R311, 1 - R250, "average")
run_v("Direct 91-Euc + complete", as.matrix(dist(X)), as.matrix(dist(X250)), "complete")
run_v("Direct 91-Euc + average", as.matrix(dist(X)), as.matrix(dist(X250)), "average")
run_v("Direct 91-Euc + ward.D2", as.matrix(dist(X)), as.matrix(dist(X250)), "ward.D2")
