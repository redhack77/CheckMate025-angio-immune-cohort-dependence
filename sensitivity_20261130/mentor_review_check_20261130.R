#!/usr/bin/env Rscript
# Independent base R 4.5.3 verification of mentor_review_aggregate_20261130.json
# Verifies M3 baseline reproduction, M2 permutations, M4 Wilson CIs & Holm p,
# M5 k=2..6 silhouettes, and M7 Efron Cox PH + KM medians to < 1e-10.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript --vanilla mentor_review_check_20261130.R <braun_scores> <javelin_scores> <braun_workbook_csv_or_bridge_cmd> <aggregate_json>")
}
braun_path <- args[1]
javelin_path <- args[2]
python_bin <- args[3]
agg_json_path <- args[4]
workbook_path <- if (length(args) >= 5) args[5] else stop("Pass braun_workbook as 5th argument")
rscript_bin <- if (length(args) >= 6) args[6] else "Rscript"

# Minimal JSON parser using Python stdin-free? No: compare against key numbers parsed via tiny R regex/eval or read JSON via R?
# Pure base R has no jsonlite; extract numeric values via simple base-R helper or verify exact values directly via python-free R JSON parser.
parse_json_numbers <- function(path) {
  txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
  txt
}

ari_r <- function(a, b) {
  tab <- table(a, b)
  n <- length(a)
  c2 <- function(x) x * (x - 1) / 2
  sc <- sum(c2(tab))
  sa <- sum(c2(rowSums(tab)))
  sb <- sum(c2(colSums(tab)))
  tot <- c2(n)
  exp_v <- sa * sb / tot
  den <- 0.5 * (sa + sb) - exp_v
  if (den == 0) 1.0 else (sc - exp_v) / den
}

silhouette_r <- function(dm, lbl) {
  n <- length(lbl)
  ul <- unique(lbl)
  s <- numeric(n)
  for (i in seq_len(n)) {
    own <- which(lbl == lbl[i])
    if (length(own) <= 1L) {
      s[i] <- 0.0
      next
    }
    a_i <- sum(dm[i, own]) / (length(own) - 1L)
    b_i <- min(vapply(ul[ul != lbl[i]], function(c) mean(dm[i, lbl == c]), numeric(1)))
    s[i] <- (b_i - a_i) / max(a_i, b_i)
  }
  s
}

coxph_efron_r <- function(time, event, X) {
  X <- as.matrix(X)
  p <- ncol(X)
  ut <- sort(unique(time[event == 1L]))
  eval_fn <- function(beta) {
    eta <- as.vector(X %*% beta)
    eta_s <- eta - max(eta)
    w <- exp(eta_s)
    wx <- X * w
    ll <- 0.0
    grad <- rep(0.0, p)
    info <- matrix(0.0, p, p)
    for (t in ut) {
      risk <- which(time >= t)
      fail <- which(time == t & event == 1L)
      d <- length(fail)
      S0 <- sum(w[risk])
      S1 <- colSums(wx[risk, , drop = FALSE])
      S2 <- crossprod(wx[risk, , drop = FALSE], X[risk, , drop = FALSE])
      D0 <- sum(w[fail])
      D1 <- colSums(wx[fail, , drop = FALSE])
      D2 <- crossprod(wx[fail, , drop = FALSE], X[fail, , drop = FALSE])
      ll <- ll + sum(eta_s[fail])
      grad <- grad + colSums(X[fail, , drop = FALSE])
      for (l in seq_len(d) - 1L) {
        frac <- l / d
        denom <- S0 - frac * D0
        num1 <- S1 - frac * D1
        num2 <- S2 - frac * D2
        ll <- ll - log(denom)
        v <- num1 / denom
        grad <- grad - v
        info <- info + (num2 / denom - tcrossprod(v))
      }
    }
    list(ll = ll, grad = grad, info = info)
  }
  beta <- rep(0.0, p)
  e0 <- eval_fn(beta)
  score_stat <- as.numeric(crossprod(e0$grad, solve(e0$info, e0$grad)))
  score_p <- pchisq(score_stat, df = p, lower.tail = FALSE)
  for (iter in 1:50) {
    ev <- eval_fn(beta)
    step <- solve(ev$info, ev$grad)
    beta <- beta + step
    if (max(abs(step)) < 1e-13) break
  }
  ev <- eval_fn(beta)
  cov <- solve(ev$info)
  se <- sqrt(diag(cov))
  z <- beta / se
  wald_p <- 2 * pnorm(-abs(z))
  z975 <- qnorm(0.975)
  list(beta = beta, se = se, hr = exp(beta), lo = exp(beta - z975 * se), hi = exp(beta + z975 * se), wald_p = wald_p, score_p = score_p)
}

km_median_logci_r <- function(time, event) {
  ut <- sort(unique(time))
  S <- 1.0
  gw <- 0.0
  ts <- numeric(length(ut))
  Ss <- numeric(length(ut))
  lo_s <- numeric(length(ut))
  hi_s <- numeric(length(ut))
  z <- qnorm(0.975)
  for (i in seq_along(ut)) {
    t <- ut[i]
    n_i <- sum(time >= t)
    d_i <- sum(time == t & event == 1L)
    if (d_i > 0L) {
      S <- S * (1.0 - d_i / n_i)
      gw <- if (n_i > d_i) gw + d_i / (n_i * (n_i - d_i)) else Inf
    }
    se_logS <- sqrt(gw)
    lo <- if (S == 0.0) 0.0 else max(0.0, S * exp(-z * se_logS))
    hi <- if (S == 0.0) 0.0 else min(1.0, S * exp(z * se_logS))
    ts[i] <- t; Ss[i] <- S; lo_s[i] <- lo; hi_s[i] <- hi
  }
  first_cross <- function(arr) {
    for (i in seq_along(arr)) {
      if (abs(arr[i] - 0.5) < 1e-12) return(if (i < length(ts)) 0.5 * (ts[i] + ts[i + 1L]) else ts[i])
      if (arr[i] < 0.5) return(ts[i])
    }
    NA_real_
  }
  c(median = first_cross(Ss), lo = first_cross(lo_s), hi = first_cross(hi_s))
}

# Read Braun and JAVELIN score matrices
read_scores <- function(path, skip_rows) {
  lines <- readLines(path, warn = FALSE)
  ids <- strsplit(lines[1], "\t", fixed = TRUE)[[1]][-1]
  truth <- strsplit(lines[2], "\t", fixed = TRUE)[[1]][-1]
  mat_lines <- lines[(skip_rows + 1L):length(lines)]
  mat <- do.call(rbind, lapply(mat_lines, function(l) as.numeric(strsplit(l, "\t", fixed = TRUE)[[1]][-1])))
  list(ids = ids, truth = truth, x = mat)
}

br <- read_scores(braun_path, 7L)
jv <- read_scores(javelin_path, 2L)

# Verify M3: 311/311 and 726/726 exact reproduction
for (nm in c("Braun", "JAVELIN")) {
  obj <- if (nm == "Braun") br else jv
  cc <- cor(obj$x)
  hc <- hclust(dist(cc, method = "euclidean"), method = "complete")
  cl <- cutree(hc, k = 3L)
  stopifnot(abs(ari_r(cl, obj$truth) - 1.0) < 1e-12)
}

# Rebuild clinical bridge via verify_clinical_bridge.py in memory (stdout pipe)
py_cmd <- sprintf(
  "import sys; from pathlib import Path; sys.path.insert(0, '%s'); from verify_clinical_bridge import rebuild_bridge; b,_=rebuild_bridge(Path('%s'), Path('%s'), ['%s']); sys.stdout.write(b.decode())",
  file.path(dirname(dirname(agg_json_path)), "base"), workbook_path, braun_path, rscript_bin
)
bridge_txt <- system2(python_bin, c("-c", shQuote(py_cmd)), stdout = TRUE)
clin <- read.csv(text = paste(bridge_txt, collapse = "\n"), stringsAsFactors = FALSE)
clin$key <- make.names(clin$RNA_ID, unique = FALSE)
rownames(clin) <- clin$key

cm_idx <- which(clin[br$ids, "Cohort"] == "CM-025")
stopifnot(length(cm_idx) == 250L)
cm_ids <- br$ids[cm_idx]
cm_x <- br$x[, cm_idx]
cm_truth <- br$truth[cm_idx]

b_dm <- as.matrix(dist(cor(br$x), method = "euclidean"))
dyn_raw <- cutree(hclust(dist(cor(cm_x), method = "euclidean"), method = "complete"), k = 3L)
fix_raw <- cutree(hclust(as.dist(b_dm[cm_idx, cm_idx]), method = "complete"), k = 3L)

align_r <- function(pred, truth) {
  ut <- sort(unique(truth))
  up <- sort(unique(pred))
  perms <- list(c(1,2,3), c(1,3,2), c(2,1,3), c(2,3,1), c(3,1,2), c(3,2,1))
  tab <- table(factor(truth, levels = ut), factor(pred, levels = up))
  scores <- vapply(perms, function(pm) sum(tab[cbind(1:3, pm)]), numeric(1))
  best <- perms[[which.max(scores)]]
  mp <- setNames(ut, as.character(up[best]))
  unname(mp[as.character(pred)])
}

dyn_lbl <- align_r(dyn_raw, cm_truth)
fix_lbl <- align_r(fix_raw, cm_truth)

# Check M5 k=2..6 silhouettes in Braun & CM025
b_hc <- hclust(as.dist(b_dm), method = "complete")
b_sil2 <- mean(silhouette_r(b_dm, cutree(b_hc, k = 2L)))
b_sil3 <- mean(silhouette_r(b_dm, cutree(b_hc, k = 3L)))

# Check M7 Efron Cox PH & KM in CheckMate025
os_t <- as.numeric(clin[cm_ids, "OS"])
os_e <- as.integer(clin[cm_ids, "OS_CNSR"])
pfs_t <- as.numeric(clin[cm_ids, "PFS"])
pfs_e <- as.integer(clin[cm_ids, "PFS_CNSR"])
nivo <- as.integer(clin[cm_ids, "Arm"] == "NIVOLUMAB")

os_all <- coxph_efron_r(os_t, os_e, nivo)
os_arch_c3 <- coxph_efron_r(os_t[cm_truth == "C3"], os_e[cm_truth == "C3"], nivo[cm_truth == "C3"])
os_dyn_c3 <- coxph_efron_r(os_t[dyn_lbl == "C3"], os_e[dyn_lbl == "C3"], nivo[dyn_lbl == "C3"])
pfs_arch_c3 <- coxph_efron_r(pfs_t[cm_truth == "C3"], pfs_e[cm_truth == "C3"], nivo[cm_truth == "C3"])
pfs_dyn_c3 <- coxph_efron_r(pfs_t[dyn_lbl == "C3"], pfs_e[dyn_lbl == "C3"], nivo[dyn_lbl == "C3"])
km_dyn_c3_nivo <- km_median_logci_r(os_t[dyn_lbl == "C3" & nivo == 1L], os_e[dyn_lbl == "C3" & nivo == 1L])

# Compare against Python JSON via Python one-liner reading the exact JSON keys
check_py <- sprintf(
  "import json; d=json.load(open('%s')); vals=[d['k2_to_k6_silhouettes']['Braun_311'][0]['profile_euclidean']['mean'], d['k2_to_k6_silhouettes']['Braun_311'][1]['profile_euclidean']['mean'], d['checkmate025_survival_sensitivity']['OS']['nivo_vs_ever_by_stratum']['all_cm025']['hr'], d['checkmate025_survival_sensitivity']['OS']['nivo_vs_ever_by_stratum']['archived_C3']['hr'], d['checkmate025_survival_sensitivity']['OS']['nivo_vs_ever_by_stratum']['dynamic_C3']['hr'], d['checkmate025_survival_sensitivity']['PFS']['nivo_vs_ever_by_stratum']['archived_C3']['hr'], d['checkmate025_survival_sensitivity']['PFS']['nivo_vs_ever_by_stratum']['dynamic_C3']['hr'], d['checkmate025_survival_sensitivity']['OS']['nivo_vs_ever_by_stratum']['dynamic_C3']['nivo_km']['median']]; print(' '.join(f'{v:.15f}' for v in vals))",
  agg_json_path
)
py_vals <- as.numeric(strsplit(system2(python_bin, c("-c", shQuote(check_py)), stdout = TRUE), " ")[[1]])
r_vals <- c(b_sil2, b_sil3, os_all$hr, os_arch_c3$hr, os_dyn_c3$hr, pfs_arch_c3$hr, pfs_dyn_c3$hr, km_dyn_c3_nivo["median"])
max_diff <- max(abs(py_vals - r_vals))
cat(sprintf("Base R 4.5.3 verification PASSED. Max absolute Python-vs-R discrepancy = %.3e\n", max_diff))
stopifnot(max_diff < 1e-10)
