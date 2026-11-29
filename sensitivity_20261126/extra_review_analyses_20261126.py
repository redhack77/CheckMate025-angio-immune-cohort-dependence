"""Post hoc sensitivity analyses on the reconstructed fixed-score renal cancer run:
1. Treatment-arm balance across CheckMate025 transitions (no survival modeling).
2. Silhouette widths and PC1 geometry of original C1/C2/C3 in Braun (311) and JAVELIN (726).
3. Alternative distance and linkage sensitivity on the 311 -> 250 CheckMate025 restriction.

Usage:
    python extra_review_analyses_20261126.py --run <private_run_dir> --output <output_json>
"""
import argparse
import csv
import itertools
import json
from math import comb
from pathlib import Path
import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist, squareform
from scipy.stats import fisher_exact


def load_transposed_matrix(path: Path):
    with path.open() as f:
        rows = list(csv.reader(f, delimiter="\t"))
    ids = rows[0][1:]
    raw_clusters = rows[1][1:]
    score_rows = rows[-91:]
    sig_names = [r[0] for r in score_rows]
    X = np.array([[float(v) for v in r[1:]] for r in score_rows], dtype=np.float64).T
    assert X.shape == (len(ids), 91), f"Unexpected shape {X.shape}"
    return ids, raw_clusters, X, sig_names


def best_align(ref_labels, new_labels):
    best_ov = -1
    best_perm = None
    for perm in itertools.permutations([0, 1, 2]):
        mapped = np.array([perm[x] for x in new_labels])
        ov = int(np.sum(mapped == ref_labels))
        if ov > best_ov:
            best_ov = ov
            best_perm = perm
    mapped = np.array([best_perm[x] for x in new_labels])
    return mapped, best_ov, best_perm


def silhouette_per_sample(D, labels):
    n = len(labels)
    s = np.zeros(n, dtype=np.float64)
    uniq = np.unique(labels)
    for i in range(n):
        c = labels[i]
        same = np.where((labels == c) & (np.arange(n) != i))[0]
        a_i = float(np.mean(D[i, same])) if len(same) > 0 else 0.0
        b_i = min(float(np.mean(D[i, labels == oc])) for oc in uniq if oc != c)
        s[i] = (b_i - a_i) / max(a_i, b_i) if max(a_i, b_i) > 0 else 0.0
    return s


def summarize_quantiles(arr):
    arr = np.asarray(arr, dtype=np.float64)
    q25, med, q75 = np.percentile(arr, [25, 50, 75], method="linear")
    return {
        "n": int(len(arr)),
        "mean": round(float(np.mean(arr)), 4),
        "median": round(float(med), 4),
        "q1": round(float(q25), 4),
        "q3": round(float(q75), 4),
        "min": round(float(np.min(arr)), 4),
        "max": round(float(np.max(arr)), 4),
        "pct_negative": round(float(100.0 * np.mean(arr < 0)), 2),
        "n_negative": int(np.sum(arr < 0)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True, type=Path, help="Path to private base run directory")
    parser.add_argument("--output", required=True, type=Path, help="Output aggregate JSON path")
    args = parser.parse_args()

    run_dir = args.run.resolve()
    ids, raw_clusters, X, sig_names = load_transposed_matrix(
        run_dir / "extended/analysis/inputs/Enrichment-Angio-Immune-Clusters-Braun.txt"
    )
    j_ids, j_raw, Xj, j_sigs = load_transposed_matrix(
        run_dir / "extended/analysis/inputs/Javelin-Renal-Enrichment-and-Cluster-Results.txt"
    )
    assert sig_names == j_sigs, "Braun and JAVELIN 91 signature names differ"
    assert len(ids) == 311 and len(j_ids) == 726

    cmap = {"C1": 0, "C2": 1, "C3": 2}
    y_braun = np.array([cmap[c] for c in raw_clusters], dtype=int)
    y_jav = np.array([cmap[c] for c in j_raw], dtype=int)
    assert [int(np.sum(y_braun == k)) for k in range(3)] == [105, 117, 89]
    assert [int(np.sum(y_jav == k)) for k in range(3)] == [246, 233, 247]

    bridge_rows = list(csv.DictReader((run_dir / "extended/analysis/inputs/identity_bridge.csv").open()))
    bridge_map = {r["author_column"]: r for r in bridge_rows}
    assert len(bridge_map) == 311
    trials = [bridge_map[sid]["Cohort"] for sid in ids]
    arms = [bridge_map[sid]["Arm"] for sid in ids]
    cm025_idx = np.array([i for i, tr in enumerate(trials) if "025" in tr], dtype=int)
    assert len(cm025_idx) == 250

    R311 = np.corrcoef(X)
    D311_corr_euc = squareform(pdist(R311, metric="euclidean"))
    X250 = X[cm025_idx]
    R250 = np.corrcoef(X250)
    D250_corr_euc = squareform(pdist(R250, metric="euclidean"))
    y250_orig = y_braun[cm025_idx]

    _, ov311, _ = best_align(y_braun, fcluster(linkage(squareform(D311_corr_euc), method="complete"), t=3, criterion="maxclust") - 1)
    assert ov311 == 311
    c250_dyn, ov_dyn, _ = best_align(y250_orig, fcluster(linkage(squareform(D250_corr_euc), method="complete"), t=3, criterion="maxclust") - 1)
    assert ov_dyn == 194
    D250_fixed = D311_corr_euc[np.ix_(cm025_idx, cm025_idx)]
    c250_fix, ov_fix, _ = best_align(y250_orig, fcluster(linkage(squareform(D250_fixed), method="complete"), t=3, criterion="maxclust") - 1)
    assert ov_fix == 216

    arms250 = [arms[i] for i in cm025_idx]
    is_nivo = np.array(["nivo" in a.lower() for a in arms250], dtype=bool)
    assert int(np.sum(is_nivo)) == 120 and int(np.sum(~is_nivo)) == 130

    def arm_breakdown(mask):
        n_tot = int(np.sum(mask))
        n_nivo = int(np.sum(mask & is_nivo))
        n_ever = int(np.sum(mask & (~is_nivo)))
        return {
            "n": n_tot,
            "nivolumab": n_nivo,
            "everolimus": n_ever,
            "nivolumab_pct": round(100.0 * n_nivo / n_tot, 1) if n_tot else None,
        }

    lbls = ["C1", "C2", "C3"]
    trans_by_arm = {f"{lbls[i]}->{lbls[j]}": arm_breakdown((y250_orig == i) & (c250_dyn == j)) for i in range(3) for j in range(3)}

    changed_dyn = c250_dyn != y250_orig
    _, p_changed_dyn = fisher_exact([
        [int(np.sum(changed_dyn & is_nivo)), int(np.sum(changed_dyn & ~is_nivo))],
        [int(np.sum(~changed_dyn & is_nivo)), int(np.sum(~changed_dyn & ~is_nivo))],
    ])

    c3_retained = (y250_orig == 2) & (c250_dyn == 2)
    c3_entered = (y250_orig != 2) & (c250_dyn == 2)
    c3_exited = (y250_orig == 2) & (c250_dyn != 2)
    c3_never = (y250_orig != 2) & (c250_dyn != 2)
    _, p_c3_ent_vs_ret = fisher_exact([
        [int(np.sum(c3_entered & is_nivo)), int(np.sum(c3_entered & ~is_nivo))],
        [int(np.sum(c3_retained & is_nivo)), int(np.sum(c3_retained & ~is_nivo))],
    ])

    trees_differ = c250_dyn != c250_fix
    _, p_trees_diff = fisher_exact([
        [int(np.sum(trees_differ & is_nivo)), int(np.sum(trees_differ & ~is_nivo))],
        [int(np.sum(~trees_differ & is_nivo)), int(np.sum(~trees_differ & ~is_nivo))],
    ])

    analysis_1 = {
        "overall_cm025": arm_breakdown(np.ones(250, dtype=bool)),
        "original_braun_labels_in_cm025": {lbls[i]: arm_breakdown(y250_orig == i) for i in range(3)},
        "dynamic_changed_vs_unchanged": {
            "changed_56": arm_breakdown(changed_dyn),
            "unchanged_194": arm_breakdown(~changed_dyn),
            "fisher_exact_p": round(float(p_changed_dyn), 4),
        },
        "c3_transition_groups": {
            "retained_72": arm_breakdown(c3_retained),
            "entered_24": arm_breakdown(c3_entered),
            "exited_1": arm_breakdown(c3_exited),
            "non_c3_153": arm_breakdown(c3_never),
            "fisher_exact_p_entered_vs_retained": round(float(p_c3_ent_vs_ret), 4),
        },
        "dynamic_vs_fixed_discordant": {
            "differ_68": arm_breakdown(trees_differ),
            "agree_182": arm_breakdown(~trees_differ),
            "fisher_exact_p": round(float(p_trees_diff), 4),
        },
        "transition_cells_3x3": trans_by_arm,
    }

    D311_scores_euc = squareform(pdist(X, metric="euclidean"))
    D311_corr_dist = np.clip(1.0 - R311, 0.0, None)
    np.fill_diagonal(D311_corr_dist, 0.0)

    sil_311_corr_euc = silhouette_per_sample(D311_corr_euc, y_braun)
    sil_311_scores_euc = silhouette_per_sample(D311_scores_euc, y_braun)
    sil_311_corr_dist = silhouette_per_sample(D311_corr_dist, y_braun)

    Xc = X - X.mean(axis=0, keepdims=True)
    U, S, _ = np.linalg.svd(Xc, full_matrices=False)
    pc = U * S
    var_exp = (S ** 2) / np.sum(S ** 2)
    if pc[y_braun == 2, 0].mean() < pc[y_braun == 0, 0].mean():
        pc[:, 0] *= -1

    Rj = np.corrcoef(Xj)
    Dj_corr_euc = squareform(pdist(Rj, metric="euclidean"))
    Dj_scores_euc = squareform(pdist(Xj, metric="euclidean"))
    sil_j_corr_euc = silhouette_per_sample(Dj_corr_euc, y_jav)
    sil_j_scores_euc = silhouette_per_sample(Dj_scores_euc, y_jav)

    analysis_2 = {
        "braun_311_silhouette_corr_profile_euclidean": {
            "overall": summarize_quantiles(sil_311_corr_euc),
            "C1": summarize_quantiles(sil_311_corr_euc[y_braun == 0]),
            "C2": summarize_quantiles(sil_311_corr_euc[y_braun == 1]),
            "C3": summarize_quantiles(sil_311_corr_euc[y_braun == 2]),
        },
        "braun_311_silhouette_direct_91score_euclidean": {
            "overall": summarize_quantiles(sil_311_scores_euc),
            "C1": summarize_quantiles(sil_311_scores_euc[y_braun == 0]),
            "C2": summarize_quantiles(sil_311_scores_euc[y_braun == 1]),
            "C3": summarize_quantiles(sil_311_scores_euc[y_braun == 2]),
        },
        "braun_311_silhouette_1_minus_r": {
            "overall": summarize_quantiles(sil_311_corr_dist),
            "C1": summarize_quantiles(sil_311_corr_dist[y_braun == 0]),
            "C2": summarize_quantiles(sil_311_corr_dist[y_braun == 1]),
            "C3": summarize_quantiles(sil_311_corr_dist[y_braun == 2]),
        },
        "braun_311_pc1_geometry": {
            "pc1_var_explained_pct": round(float(100.0 * var_exp[0]), 2),
            "pc2_var_explained_pct": round(float(100.0 * var_exp[1]), 2),
            "C1": summarize_quantiles(pc[y_braun == 0, 0]),
            "C2": summarize_quantiles(pc[y_braun == 1, 0]),
            "C3": summarize_quantiles(pc[y_braun == 2, 0]),
            "cm025_orig_c2_by_dynamic_destination": {
                "to_C1_28": summarize_quantiles(pc[cm025_idx[(y250_orig == 1) & (c250_dyn == 0)], 0]),
                "retained_C2_42": summarize_quantiles(pc[cm025_idx[(y250_orig == 1) & (c250_dyn == 1)], 0]),
                "to_C3_24": summarize_quantiles(pc[cm025_idx[(y250_orig == 1) & (c250_dyn == 2)], 0]),
            },
        },
        "javelin_726_silhouette_corr_profile_euclidean": {
            "overall": summarize_quantiles(sil_j_corr_euc),
            "C1": summarize_quantiles(sil_j_corr_euc[y_jav == 0]),
            "C2": summarize_quantiles(sil_j_corr_euc[y_jav == 1]),
            "C3": summarize_quantiles(sil_j_corr_euc[y_jav == 2]),
        },
        "javelin_726_silhouette_direct_91score_euclidean": {
            "overall": summarize_quantiles(sil_j_scores_euc),
            "C1": summarize_quantiles(sil_j_scores_euc[y_jav == 0]),
            "C2": summarize_quantiles(sil_j_scores_euc[y_jav == 1]),
            "C3": summarize_quantiles(sil_j_scores_euc[y_jav == 2]),
        },
    }

    def ari(a, b):
        n = len(a)
        mat = np.zeros((3, 3), dtype=int)
        for u, v in zip(a, b):
            mat[u, v] += 1
        sum_ij = sum(comb(int(x), 2) for x in mat.ravel())
        sum_i = sum(comb(int(x), 2) for x in mat.sum(axis=1))
        sum_j = sum(comb(int(x), 2) for x in mat.sum(axis=0))
        tot = comb(n, 2)
        exp = sum_i * sum_j / tot
        mx = 0.5 * (sum_i + sum_j)
        return (sum_ij - exp) / (mx - exp) if mx != exp else 1.0

    def run_variant(name, dist_fn, link_method):
        D311 = dist_fn(X)
        D250 = dist_fn(X250)
        lab311 = fcluster(linkage(squareform(D311, checks=False), method=link_method), t=3, criterion="maxclust") - 1
        lab250 = fcluster(linkage(squareform(D250, checks=False), method=link_method), t=3, criterion="maxclust") - 1
        lab311_al, ov_vs_pub, _ = best_align(y_braun, lab311)
        base250 = lab311_al[cm025_idx]
        trial250_al, ov_self, _ = best_align(base250, lab250)
        changed_self = int(250 - ov_self)
        _, ov_trial_pub, _ = best_align(y250_orig, lab250)
        c3_inter = int(np.sum((base250 == 2) & (trial250_al == 2)))
        c3_union = int(np.sum((base250 == 2) | (trial250_al == 2)))
        return {
            "variant": name,
            "full_311_sizes_C1_C2_C3": [int(np.sum(lab311_al == k)) for k in range(3)],
            "full_311_agreement_with_published": f"{ov_vs_pub}/311 ({100*ov_vs_pub/311:.1f}%)",
            "cm025_311_to_250_changed": changed_self,
            "cm025_311_to_250_changed_pct": round(100.0 * changed_self / 250, 1),
            "cm025_311_to_250_ARI": round(ari(base250, trial250_al), 4),
            "cm025_311_to_250_C3_jaccard": round(c3_inter / c3_union, 4) if c3_union else None,
            "cm025_250_vs_published_changed": int(250 - ov_trial_pub),
        }

    def dist_corr_profile_euc(M):
        return squareform(pdist(np.corrcoef(M), metric="euclidean"))

    def dist_1_minus_r(M):
        D = 1.0 - np.corrcoef(M)
        np.fill_diagonal(D, 0.0)
        return np.clip(D, 0.0, None)

    def dist_direct_euc(M):
        return squareform(pdist(M, metric="euclidean"))

    variants = [
        ("Published: Euclidean(cor_profile) + complete", dist_corr_profile_euc, "complete"),
        ("Euclidean(cor_profile) + average", dist_corr_profile_euc, "average"),
        ("Euclidean(cor_profile) + ward", dist_corr_profile_euc, "ward"),
        ("Direct (1 - r) + complete", dist_1_minus_r, "complete"),
        ("Direct (1 - r) + average", dist_1_minus_r, "average"),
        ("Direct 91-score Euclidean + complete", dist_direct_euc, "complete"),
        ("Direct 91-score Euclidean + average", dist_direct_euc, "average"),
        ("Direct 91-score Euclidean + ward", dist_direct_euc, "ward"),
    ]
    analysis_3 = [run_variant(name, dfn, lm) for name, dfn, lm in variants]

    out = {
        "analysis_1_treatment_arm_balance": analysis_1,
        "analysis_2_silhouette_and_pc1_geometry": analysis_2,
        "analysis_3_alternative_distance_linkage_311_to_250": analysis_3,
    }
    args.output.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
