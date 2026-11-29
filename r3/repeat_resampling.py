"""Post hoc Monte Carlo sensitivity analysis at 80% retention; aggregate output only."""
import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import cut_tree, linkage
from scipy.spatial.distance import pdist
from scipy.stats import rankdata

EXPECTED = {
    "JAVELIN_scores.csv": "4872a5da95b2e3732155956e2ec9edd9af78b57f5b9c9cdd7ea7916e99ea1305",
    "Braun_scores.csv": "8f5bc96b6aa70ea4496574d6a554db36c4ca0e9d7a6a4036b333c7d45309937a",
    "CM025_scores.csv": "fcefdfd7adcd33bf3ae1a79596b6dfb2e017f02a517526b53de277a26b5dcd8a",
    "Q4_legacy_cases.json": "d92373d78607e477a63902716892efd57ba979cc545fd2fe83b71039747da2cc",
}
SEEDS = [2026112501, 2026112502]
FEATURES = ["AngiogenesisSignature", "HALLMARK_ANGIOGENESIS", "GO_T_CELL_ACTIVATION"]
COLLECTIONS = {"JAVELIN": (726, 64), "Braun": (311, 50), "CM025": (250, 27)}
PERMUTATIONS = np.array(list(itertools.permutations(range(3))))


def group_labels(correlations, baseline, indices):
    distances = pdist(correlations[np.ix_(indices, indices)], metric="euclidean")
    raw = cut_tree(linkage(distances, method="complete"), n_clusters=3).ravel()
    comparisons = PERMUTATIONS[:, raw] == baseline[indices]
    matched = comparisons.sum(axis=1)
    best = np.flatnonzero(matched == matched.max())
    # Permutations are in lexicographic order as in the base archive.
    return PERMUTATIONS[best[0]][raw], len(best) > 1


def one_series(correlations, baseline, seed, repeats, legacy=None):
    rng = np.random.Generator(np.random.PCG64(seed))
    included = np.zeros((repeats, len(baseline)), dtype=bool)
    changed = np.zeros_like(included)
    ties = 0
    for draw in range(repeats):
        indices = np.sort(rng.choice(len(baseline), int(0.8 * len(baseline)), replace=False))
        assigned, tied = group_labels(correlations, baseline, indices)
        if legacy is not None:
            case = legacy[draw]
            if not (np.array_equal(indices, case["indices"]) and np.array_equal(assigned, case["labels"])):
                raise ValueError(f"Archival seed 17 labels or membership differ in draw {draw}")
        included[draw, indices] = True
        changed[draw, indices] = assigned != baseline[indices]
        ties += int(tied)
    return included, changed, ties


def count(series, mask, draws=slice(None)):
    inc, changed, _ = series
    denom = inc[draws][:,mask].sum(axis=0)
    num = changed[draws][:,mask].sum(axis=0)
    if np.any(denom == 0):
        raise ValueError("Patient with zero coverage; inspect eligibility before comparing series")
    return num, denom


def pair_summary(first, second):
    first_count, first_coverage = first
    second_count, second_coverage = second
    a = first_count > 0
    b = second_count > 0
    freq_a = first_count / first_coverage
    freq_b = second_count / second_coverage
    rank_a = rankdata(freq_a, method="average")
    rank_b = rankdata(freq_b, method="average")
    rho = (float(np.corrcoef(rank_a, rank_b)[0, 1])
           if np.ptp(rank_a) and np.ptp(rank_b) else None)
    return {
        "n": len(a), "neither": int(np.sum(~a & ~b)), "first_only": int(np.sum(a & ~b)),
        "second_only": int(np.sum(~a & b)), "both": int(np.sum(a & b)),
        "binary_status_differs": int(np.sum(a != b)), "spearman_frequency": rho,
        "frequency_median_A_B": [float(np.median(freq)) for freq in (freq_a, freq_b)],
        "inclusion_range_A_B": [[int(x.min()), int(x.max())] for x in (first_coverage, second_coverage)],
    }


def grouped_signature_medians(data, columns, ever):
    result = {}
    for key, mask in [("ever", ever), ("never", ~ever)]:
        medians = (np.median(data[mask][:,columns], axis=0).tolist()
                   if mask.any() else [None] * len(columns))
        result[key] = {"n": int(mask.sum()), "medians": dict(zip(FEATURES, medians))}
    return result


def collection_result(path, size, expected_split, legacy):
    with path.open(newline="") as file:
        reader = csv.reader(file)
        header = next(reader)
        rows = list(reader)
    if header[:3] != ["sample_id", "publication_label", "baseline_label"]:
        raise ValueError("Unexpected score-file schema")
    baseline = np.array([row[2] for row in rows], dtype=int)
    scores = np.array([row[3:] for row in rows], dtype=float)
    if scores.shape != (size, 91) or not np.isfinite(scores).all():
        raise ValueError("Unexpected score matrix")
    feature_columns = [header[3:].index(name) for name in FEATURES]
    corr = np.corrcoef(scores)
    old = one_series(corr, baseline, 17, 20, legacy=legacy)
    all_members = np.ones(size, dtype=bool)
    old_split = pair_summary(count(old, all_members, slice(10)), count(old, all_members, slice(10,20)))
    if old_split["binary_status_differs"] != expected_split:
        raise ValueError("Archival split-half count failed")
    new = [one_series(corr, baseline, seed, 100) for seed in SEEDS]
    first, second = new
    summaries = {}
    for name, mask in [("all", all_members)] + [(f"C{i+1}", baseline == i) for i in range(3)]:
        summaries[name] = pair_summary(count(first, mask), count(second, mask))
    orig_count = count(old, all_members)
    a_count = count(first, all_members)
    b_count = count(second, all_members)
    pooled = (a_count[0]+b_count[0], a_count[1]+b_count[1])
    return {
        "subset_size": int(0.8 * size), "original_halves_10_each": old_split,
        "two_new_series_20_each": pair_summary(count(first, all_members, slice(20)),
                                               count(second, all_members, slice(20))),
        "two_new_series_100_each": summaries,
        "original_20_vs_new_pooled_200": pair_summary(orig_count, pooled),
        "mapping_ties_original_A_B": [old[2], first[2], second[2]],
        "three_input_signatures_by_ever_change_A_B": [
            grouped_signature_medians(scores, feature_columns, counts[0] > 0)
            for counts in [a_count, b_count]
        ]
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True, help="completed base-package private/run directory")
    parser.add_argument("--output", type=Path, required=True, help="new aggregate JSON")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    outputs = args.run / "extended" / "analysis" / "outputs"
    for name, digest in EXPECTED.items():
        if hashlib.sha256((outputs / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Input digest mismatch: {name}")
    legacy = json.loads((outputs / "Q4_legacy_cases.json").read_text())
    result = {
        "analysis": "Post hoc 80% retention Monte Carlo sensitivity; computed 25 November 2026",
        "scope": "The two 100-draw series reuse each collection's patients and baseline. CM025 is nested in Braun.",
        "input_sha256": EXPECTED, "generator": "PCG64, reset per collection and series",
        "legacy_seed": 17, "seeds_A_B": SEEDS, "draws_per_new_series": 100,
        "collections": {},
    }
    for name, (size, split) in COLLECTIONS.items():
        result["collections"][name] = collection_result(outputs / f"{name}_scores.csv", size, split, legacy[name])
    with args.output.open("x") as file:
        json.dump(result, file, ensure_ascii=False, indent=2, allow_nan=False)
        file.write("\n")


if __name__ == "__main__":
    main()
