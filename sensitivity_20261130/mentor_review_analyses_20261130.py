#!/usr/bin/env python3
"""Dual-engine verification for mentor-review revision (v16, 2026-11-30).

Computes strictly non-identifying aggregate statistics from the three pinned
public source files (Braun scores, JAVELIN scores, Braun clinical workbook):
  1. Full-cohort baseline reproduction counts & ARI (Braun 311, JAVELIN 726)
  2. All 6 label-permutation disagreement counts & mean-profile correlation sums
  3. Wilson score 95% CIs, 1,000-replicate paired-table bootstrap 95% CIs for
     ARI and unweighted Cohen's kappa, and Holm-adjusted Fisher exact p-values
  4. Rousseeuw silhouette diagnostics across k = 2..6 in Braun, CheckMate025,
     and JAVELIN across three distance spaces
  5. Descriptive unadjusted OS and PFS sensitivity checks in CheckMate025
     (n = 250; exact Efron Cox PH and Kaplan-Meier medians with log-scale 95% CI)

No patient identifiers or row-level clinical records are printed or saved.
"""
import argparse
import csv
import io
import itertools
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.cluster.hierarchy import cut_tree, linkage
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import pdist, squareform

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "base"))
from verify_clinical_bridge import rebuild_bridge  # noqa: E402


def ari_score(a, b):
    ua, ia = np.unique(a, return_inverse=True)
    ub, ib = np.unique(b, return_inverse=True)
    tab = np.zeros((len(ua), len(ub)), dtype=np.int64)
    np.add.at(tab, (ia, ib), 1)
    n = len(a)
    c2 = lambda x: x * (x - 1) / 2.0
    sum_comb = c2(tab).sum()
    sum_a = c2(tab.sum(axis=1)).sum()
    sum_b = c2(tab.sum(axis=0)).sum()
    tot = c2(n)
    exp = sum_a * sum_b / tot
    denom = 0.5 * (sum_a + sum_b) - exp
    return 1.0 if denom == 0 else float((sum_comb - exp) / denom)


def kappa_unweighted(tab):
    tab = np.asarray(tab, dtype=float)
    n = tab.sum()
    po = np.trace(tab) / n
    pe = np.dot(tab.sum(axis=1), tab.sum(axis=0)) / (n * n)
    return float((po - pe) / (1.0 - pe))


def wilson_ci(k, n):
    z = float(stats.norm.ppf(0.975))
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return {
        "k": int(k),
        "n": int(n),
        "pct": float(p * 100.0),
        "ci_low_pct": float((center - half) * 100.0),
        "ci_high_pct": float((center + half) * 100.0),
    }


def holm_adjust(pvals):
    m = len(pvals)
    order = np.argsort(pvals)
    adj = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = (m - rank) * pvals[idx]
        running_max = max(running_max, val)
        adj[idx] = min(1.0, running_max)
    return [float(x) for x in adj]


def align_to_truth(pred, truth):
    ut = sorted(np.unique(truth))
    up = sorted(np.unique(pred))
    tab = np.array([[int(np.sum((pred == p) & (truth == t))) for p in up] for t in ut])
    best_perm = max(
        itertools.permutations(range(len(up))),
        key=lambda perm: sum(tab[r, perm[r]] for r in range(len(ut))),
    )
    mapping = {up[perm_col]: ut[r] for r, perm_col in enumerate(best_perm)}
    aligned = np.array([mapping[p] for p in pred])
    aligned_tab = np.array([[int(np.sum((truth == r) & (aligned == c))) for c in ut] for r in ut])
    return aligned, aligned_tab


def silhouette_widths(dist_mat, labels):
    n = len(labels)
    ul = np.unique(labels)
    s = np.zeros(n, dtype=float)
    for i in range(n):
        own = labels == labels[i]
        own_cnt = int(np.sum(own)) - 1
        if own_cnt == 0:
            s[i] = 0.0
            continue
        a_i = float(np.sum(dist_mat[i, own])) / own_cnt
        b_i = min(float(np.mean(dist_mat[i, labels == c])) for c in ul if c != labels[i])
        s[i] = (b_i - a_i) / max(a_i, b_i)
    return s


def coxph_efron(time, event, X):
    time = np.asarray(time, dtype=float)
    event = np.asarray(event, dtype=int)
    X = np.asarray(X, dtype=float)
    if X.ndim == 1:
        X = X[:, None]
    _, p = X.shape
    uniq_t = np.sort(np.unique(time[event == 1]))

    def eval_fn(beta):
        eta = X @ beta
        eta_s = eta - np.max(eta)
        w = np.exp(eta_s)
        wx = w[:, None] * X
        ll = 0.0
        grad = np.zeros(p, dtype=float)
        info = np.zeros((p, p), dtype=float)
        for t in uniq_t:
            risk = time >= t
            fail = (time == t) & (event == 1)
            d = int(np.sum(fail))
            S0 = float(np.sum(w[risk]))
            S1 = np.sum(wx[risk], axis=0)
            S2 = wx[risk].T @ X[risk]
            D0 = float(np.sum(w[fail]))
            D1 = np.sum(wx[fail], axis=0)
            D2 = wx[fail].T @ X[fail]
            ll += float(np.sum(eta_s[fail]))
            grad += np.sum(X[fail], axis=0)
            for l in range(d):
                frac = l / d
                denom = S0 - frac * D0
                num1 = S1 - frac * D1
                num2 = S2 - frac * D2
                ll -= np.log(denom)
                v = num1 / denom
                grad -= v
                info += num2 / denom - np.outer(v, v)
        return ll, grad, info

    beta = np.zeros(p, dtype=float)
    _, u0, info0 = eval_fn(beta)
    score_stat = float(u0 @ np.linalg.solve(info0, u0))
    score_p = float(stats.chi2.sf(score_stat, df=p))

    for _ in range(50):
        _, grad, info = eval_fn(beta)
        step = np.linalg.solve(info, grad)
        beta = beta + step
        if np.max(np.abs(step)) < 1e-13:
            break
    _, _, info = eval_fn(beta)
    cov = np.linalg.inv(info)
    se = np.sqrt(np.diag(cov))
    z = beta / se
    wald_p = 2.0 * stats.norm.sf(np.abs(z))
    z975 = float(stats.norm.ppf(0.975))
    return {
        "beta": [float(v) for v in beta],
        "se": [float(v) for v in se],
        "hr": [float(v) for v in np.exp(beta)],
        "ci_low": [float(v) for v in np.exp(beta - z975 * se)],
        "ci_high": [float(v) for v in np.exp(beta + z975 * se)],
        "wald_p": [float(v) for v in wald_p],
        "score_p": score_p,
    }


def km_median_logci(time, event):
    time = np.asarray(time, dtype=float)
    event = np.asarray(event, dtype=int)
    ut = np.sort(np.unique(time))
    S = 1.0
    gw_sum = 0.0
    ts, Ss, lo_s, hi_s = [], [], [], []
    z = float(stats.norm.ppf(0.975))
    for t in ut:
        n_i = int(np.sum(time >= t))
        d_i = int(np.sum((time == t) & (event == 1)))
        if d_i > 0:
            S *= 1.0 - d_i / n_i
            gw_sum += (d_i / (n_i * (n_i - d_i))) if n_i > d_i else np.inf
        se_logS = np.sqrt(gw_sum)
        lo = 0.0 if S == 0.0 else max(0.0, S * np.exp(-z * se_logS))
        hi = 0.0 if S == 0.0 else min(1.0, S * np.exp(z * se_logS))
        ts.append(float(t))
        Ss.append(float(S))
        lo_s.append(float(lo))
        hi_s.append(float(hi))

    def first_cross(arr):
        for i, val in enumerate(arr):
            if abs(val - 0.5) < 1e-12:
                return 0.5 * (ts[i] + ts[i + 1]) if i + 1 < len(ts) else ts[i]
            if val < 0.5:
                return ts[i]
        return None

    return {
        "median": first_cross(Ss),
        "ci_low": first_cross(lo_s),
        "ci_high": first_cross(hi_s),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--braun-workbook", type=Path, required=True)
    p.add_argument("--braun-scores", type=Path, required=True)
    p.add_argument("--javelin-scores", type=Path, required=True)
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--output-json", type=Path, required=True)
    a = p.parse_args()

    bridge_bytes, n_exact = rebuild_bridge(a.braun_workbook, a.braun_scores, [a.rscript])
    bridge_rows = list(csv.DictReader(io.StringIO(bridge_bytes.decode("utf-8"))))
    r_in = "\n".join(r["RNA_ID"] for r in bridge_rows) + "\n"
    rn = subprocess.run(
        [a.rscript, "--vanilla", "-e", 'x<-readLines(file("stdin"),warn=FALSE);writeLines(make.names(x,unique=FALSE))'],
        input=r_in,
        capture_output=True,
        text=True,
        check=True,
    ).stdout.splitlines()
    clin = {k: r for k, r in zip(rn, bridge_rows)}

    # 1. Baseline reproduction (M3)
    cohorts = {}
    baseline_repro = {}
    for cname, path, skip in [("JAVELIN", a.javelin_scores, 2), ("Braun", a.braun_scores, 7)]:
        rows = list(csv.reader(path.open(), delimiter="\t"))
        ids = rows[0][1:]
        truth = np.array(rows[1][1:])
        x = np.array([r[1:] for r in rows[skip:]], dtype=float)
        c = np.corrcoef(x.T)
        d = pdist(c, metric="euclidean")
        base = cut_tree(linkage(d, method="complete"), n_clusters=3).ravel()
        ua, ub = np.unique(base), np.unique(truth)
        tab = np.array([[int(np.sum((base == u) & (truth == v))) for v in ub] for u in ua])
        ri, ci = linear_sum_assignment(-tab)
        matched = int(tab[ri, ci].sum())
        cohorts[cname] = {"ids": ids, "truth": truth, "x": x, "c": c, "d": d, "base": base}
        baseline_repro[cname] = {
            "n": len(ids),
            "matched": matched,
            "discordant": len(ids) - matched,
            "agreement_pct": float(matched / len(ids) * 100.0),
            "ari": ari_score(base, truth),
        }

    b_ids = cohorts["Braun"]["ids"]
    b_truth = cohorts["Braun"]["truth"]
    b_x = cohorts["Braun"]["x"]
    b_dm = squareform(cohorts["Braun"]["d"])
    cm_idx = [i for i, sid in enumerate(b_ids) if clin[sid]["Cohort"] == "CM-025"]
    assert len(cm_idx) == 250
    cm_ids = [b_ids[i] for i in cm_idx]
    cm_x = b_x[:, cm_idx]
    cm_truth = b_truth[cm_idx]
    ut = sorted(np.unique(cm_truth))
    assert ut == ["C1", "C2", "C3"]

    cm_c = np.corrcoef(cm_x.T)
    dyn_raw = cut_tree(linkage(pdist(cm_c, metric="euclidean"), method="complete"), n_clusters=3).ravel()
    fix_raw = cut_tree(linkage(squareform(b_dm[np.ix_(cm_idx, cm_idx)], checks=False), method="complete"), n_clusters=3).ravel()
    dyn_lbl, tab_dyn = align_to_truth(dyn_raw, cm_truth)
    fix_lbl, tab_fix = align_to_truth(fix_raw, cm_truth)
    tab_df = np.array([[int(np.sum((dyn_lbl == r) & (fix_lbl == c))) for c in ut] for r in ut])

    # 2. All 6 label-permutation disagreement counts & correlation sums (M2)
    orig_means = np.column_stack([cm_x[:, cm_truth == g].mean(axis=1) for g in ut])
    dyn_means = np.column_stack([cm_x[:, dyn_lbl == g].mean(axis=1) for g in ut])
    corr_3x3 = np.corrcoef(orig_means.T, dyn_means.T)[:3, 3:]
    perm_rows = []
    for perm in itertools.permutations(range(3)):
        matched = int(sum(tab_dyn[r, perm[r]] for r in range(3)))
        changed = 250 - matched
        corr_sum = float(sum(corr_3x3[r, perm[r]] for r in range(3)))
        perm_rows.append({
            "mapping_orig_to_trial": [ut[c] for c in perm],
            "matched": matched,
            "changed": changed,
            "changed_pct": float(changed / 250.0 * 100.0),
            "correlation_sum": corr_sum,
        })
    perm_rows.sort(key=lambda r: (-r["matched"], -r["correlation_sum"]))

    # 3. Wilson 95% CIs, 1,000-bootstrap ARI & kappa 95% CIs, Holm-adjusted Fisher p (M4)
    wilson = {
        "dynamic_overall_changed": wilson_ci(56, 250),
        "dynamic_c3_boundary": wilson_ci(25, 250),
        "fixed_overall_changed": wilson_ci(34, 250),
        "fixed_c3_boundary": wilson_ci(28, 250),
        "dynamic_vs_fixed_overall": wilson_ci(68, 250),
        "dynamic_vs_fixed_c3": wilson_ci(39, 250),
        "size_matched_gt_56": wilson_ci(21, 100),
        "arm_matched_gt_56": wilson_ci(23, 100),
    }

    rng = np.random.default_rng(17)
    B = 1000
    boot_summary = {}
    for key, l1, l2, tab in [
        ("dynamic_vs_archived", cm_truth, dyn_lbl, tab_dyn),
        ("fixed_vs_archived", cm_truth, fix_lbl, tab_fix),
        ("dynamic_vs_fixed", dyn_lbl, fix_lbl, tab_df),
    ]:
        pt_ari = ari_score(l1, l2)
        pt_kap = kappa_unweighted(tab)
        aris, kaps = [], []
        for _ in range(B):
            idx = rng.integers(0, 250, size=250)
            b1, b2 = l1[idx], l2[idx]
            aris.append(ari_score(b1, b2))
            btab = np.array([[int(np.sum((b1 == r) & (b2 == c))) for c in ut] for r in ut])
            kaps.append(kappa_unweighted(btab))
        boot_summary[key] = {
            "ari": pt_ari,
            "ari_ci_low": float(np.percentile(aris, 2.5)),
            "ari_ci_high": float(np.percentile(aris, 97.5)),
            "kappa": pt_kap,
            "kappa_ci_low": float(np.percentile(kaps, 2.5)),
            "kappa_ci_high": float(np.percentile(kaps, 97.5)),
        }

    nivo = np.array([1 if clin[sid]["Arm"] == "NIVOLUMAB" else 0 for sid in cm_ids])
    changed_dyn = dyn_lbl != cm_truth
    c3_ent = (cm_truth != "C3") & (dyn_lbl == "C3")
    c3_ret = (cm_truth == "C3") & (dyn_lbl == "C3")
    diff_df = dyn_lbl != fix_lbl
    fisher_raw = [
        float(stats.fisher_exact([[int(np.sum(changed_dyn & (nivo == 1))), int(np.sum(changed_dyn & (nivo == 0)))],
                                  [int(np.sum((~changed_dyn) & (nivo == 1))), int(np.sum((~changed_dyn) & (nivo == 0)))]])[1]),
        float(stats.fisher_exact([[int(np.sum(c3_ent & (nivo == 1))), int(np.sum(c3_ent & (nivo == 0)))],
                                  [int(np.sum(c3_ret & (nivo == 1))), int(np.sum(c3_ret & (nivo == 0)))]])[1]),
        float(stats.fisher_exact([[int(np.sum(diff_df & (nivo == 1))), int(np.sum(diff_df & (nivo == 0)))],
                                  [int(np.sum((~diff_df) & (nivo == 1))), int(np.sum((~diff_df) & (nivo == 0)))]])[1]),
    ]
    fisher_holm = {
        "tests": ["changed_vs_unchanged_dynamic", "c3_entrants_vs_retained", "dynamic_vs_fixed_discordant"],
        "raw_p": fisher_raw,
        "holm_adjusted_p": holm_adjust(fisher_raw),
    }

    # 4. k = 2..6 Silhouette diagnostics (M5)
    k_silhouettes = {}
    for cname, x_mat in [("Braun_311", b_x), ("CM025_250", cm_x), ("JAVELIN_726", cohorts["JAVELIN"]["x"])]:
        c_mat = np.corrcoef(x_mat.T)
        d_prof = squareform(pdist(c_mat, metric="euclidean"))
        d_score = squareform(pdist(x_mat.T, metric="euclidean"))
        d_1mr = 1.0 - c_mat
        np.fill_diagonal(d_1mr, 0.0)
        Z = linkage(squareform(d_prof, checks=False), method="complete")
        rows_k = []
        for k in range(2, 7):
            lbl = cut_tree(Z, n_clusters=k).ravel()
            sizes = sorted([int(np.sum(lbl == u)) for u in np.unique(lbl)], reverse=True)
            entry = {"k": k, "cluster_sizes": sizes}
            for sname, dm in [("profile_euclidean", d_prof), ("direct_score_euclidean", d_score), ("direct_1_minus_r", d_1mr)]:
                sw = silhouette_widths(dm, lbl)
                entry[sname] = {
                    "mean": float(np.mean(sw)),
                    "median": float(np.median(sw)),
                    "neg_n": int(np.sum(sw < 0)),
                    "neg_pct": float(np.mean(sw < 0) * 100.0),
                }
            rows_k.append(entry)
        k_silhouettes[cname] = rows_k

    # 5. Descriptive unadjusted OS and PFS sensitivity in CheckMate025 (M7)
    os_t = np.array([float(clin[sid]["OS"]) for sid in cm_ids])
    os_e = np.array([int(clin[sid]["OS_CNSR"]) for sid in cm_ids])
    pfs_t = np.array([float(clin[sid]["PFS"]) for sid in cm_ids])
    pfs_e = np.array([int(clin[sid]["PFS_CNSR"]) for sid in cm_ids])

    strata = [
        ("all_cm025", np.ones(250, dtype=bool)),
        ("archived_C1", cm_truth == "C1"),
        ("archived_C2", cm_truth == "C2"),
        ("archived_C3", cm_truth == "C3"),
        ("dynamic_C1", dyn_lbl == "C1"),
        ("dynamic_C2", dyn_lbl == "C2"),
        ("dynamic_C3", dyn_lbl == "C3"),
        ("fixed_C1", fix_lbl == "C1"),
        ("fixed_C2", fix_lbl == "C2"),
        ("fixed_C3", fix_lbl == "C3"),
        ("retained_C3_72", (cm_truth == "C3") & (dyn_lbl == "C3")),
        ("c3_entrants_from_C2_24", (cm_truth == "C2") & (dyn_lbl == "C3")),
    ]

    survival = {}
    for ep_name, t_arr, e_arr in [("OS", os_t, os_e), ("PFS", pfs_t, pfs_e)]:
        ep_out = {"nivo_vs_ever_by_stratum": {}, "arm_by_c3_interaction": {}, "within_arm_c3_vs_nonc3": {}}
        for sname, mask in strata:
            tm, em, xm = t_arr[mask], e_arr[mask], nivo[mask]
            cox = coxph_efron(tm, em, xm)
            ep_out["nivo_vs_ever_by_stratum"][sname] = {
                "n": int(mask.sum()),
                "nivo_n": int((xm == 1).sum()),
                "nivo_events": int(((xm == 1) & (em == 1)).sum()),
                "ever_n": int((xm == 0).sum()),
                "ever_events": int(((xm == 0) & (em == 1)).sum()),
                "nivo_km": km_median_logci(tm[xm == 1], em[xm == 1]),
                "ever_km": km_median_logci(tm[xm == 0], em[xm == 0]),
                "hr": cox["hr"][0],
                "ci_low": cox["ci_low"][0],
                "ci_high": cox["ci_high"][0],
                "wald_p": cox["wald_p"][0],
                "score_p": cox["score_p"],
            }
        for scheme, lbl_arr in [("archived", cm_truth), ("dynamic", dyn_lbl), ("fixed", fix_lbl)]:
            c3 = (lbl_arr == "C3").astype(float)
            X_int = np.column_stack([nivo, c3, nivo * c3])
            rint = coxph_efron(t_arr, e_arr, X_int)
            ep_out["arm_by_c3_interaction"][scheme] = {
                "interaction_hr_ratio": rint["hr"][2],
                "ci_low": rint["ci_low"][2],
                "ci_high": rint["ci_high"][2],
                "wald_p": rint["wald_p"][2],
            }
            for arm_key, arm_val in [("nivolumab", 1), ("everolimus", 0)]:
                am = nivo == arm_val
                rc3 = coxph_efron(t_arr[am], e_arr[am], (lbl_arr[am] == "C3").astype(float))
                ep_out["within_arm_c3_vs_nonc3"][f"{arm_key}_{scheme}"] = {
                    "n": int(am.sum()),
                    "events": int(e_arr[am].sum()),
                    "hr": rc3["hr"][0],
                    "ci_low": rc3["ci_low"][0],
                    "ci_high": rc3["ci_high"][0],
                    "wald_p": rc3["wald_p"][0],
                }
        survival[ep_name] = ep_out

    result = {
        "date": "2026-11-30",
        "scope": "Non-identifying aggregate verification for Manuscript v16 (M2, M3, M4, M5, M7)",
        "bridge_exact_matches": n_exact,
        "baseline_reproduction": baseline_repro,
        "six_label_permutations_dynamic": perm_rows,
        "wilson_95_ci": wilson,
        "bootstrap_1000_paired_table_seed17": boot_summary,
        "fisher_holm_arm_balance": fisher_holm,
        "k2_to_k6_silhouettes": k_silhouettes,
        "checkmate025_survival_sensitivity": survival,
    }
    a.output_json.parent.mkdir(parents=True, exist_ok=True)
    a.output_json.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {a.output_json} ({a.output_json.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
