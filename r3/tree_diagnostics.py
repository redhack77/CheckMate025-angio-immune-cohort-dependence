"""Compare the two CheckMate025 complete-linkage trees in a completed base run.

Reads only the Braun score archive, reconstructed identity bridge, and saved Q2
partitions. Emits aggregate counts and hashes. Each cut is for the same 250 patients.
"""
import argparse
import csv
import hashlib
import itertools
import json
from collections import Counter
from math import comb
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import linkage, cut_tree
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import pdist, squareform


SCORE_FILE = "Enrichment-Angio-Immune-Clusters-Braun.txt"
SCORE_SHA = "615d55b5c42caa2e010af3532b07b388d833ff040e00b92a13b483858f5f6398"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def counts(left, right, k):
    table = np.zeros((k, k), dtype=int)
    np.add.at(table, (left, right), 1)
    return table


def adjusted_rand(table):
    """Adjusted Rand index of two cuts, using only intersection counts."""
    total = comb(int(table.sum()), 2)
    a = sum(comb(int(n), 2) for n in table.sum(axis=1))
    b = sum(comb(int(n), 2) for n in table.sum(axis=0))
    overlap = sum(comb(int(n), 2) for n in table.flat)
    return 2 * (overlap * total - a * b) / ((a + b) * total - 2 * a * b)


def align(raw, original):
    mappings = sorted((int((np.array(p)[raw] == original).sum()), p)
                      for p in itertools.permutations(range(3)))
    require(mappings[-1][0] > mappings[-2][0], "Tied historical label correspondence")
    return np.array(mappings[-1][1])[raw]


def clades(tree, n):
    """Leaf membership of every node, including singleton leaves and the root."""
    members = [frozenset([i]) for i in range(n)]
    for left, right, _, size in tree:
        node = members[int(left)] | members[int(right)]
        require(len(node) == int(size), "Invalid child membership")
        members.append(node)
    return set(members)


def maximal_blocks(shared, mask):
    """Partition selected leaves into maximal sets forming a clade in both trees."""
    selected = frozenset(np.flatnonzero(mask))
    covered = set()
    sizes = []
    for clade in sorted(shared, key=len, reverse=True):
        if clade <= selected and clade.isdisjoint(covered):
            covered.update(clade)
            sizes.append(len(clade))
    require(covered == selected, "Uncovered leaves")
    return sizes


def run(base_run):
    input_dir = base_run / "extended" / "analysis" / "inputs"
    score_file = input_dir / SCORE_FILE
    bridge_file = input_dir / "identity_bridge.csv"
    case_file = base_run / "extended" / "analysis" / "outputs" / "Q2_cases.json"
    score_digest = hashlib.sha256(score_file.read_bytes()).hexdigest()
    require(score_digest == SCORE_SHA, "Unexpected fixed Braun score archive")
    with score_file.open(encoding="utf-8", newline="") as handle:
        score_rows = list(csv.reader(handle, delimiter="\t"))
    ids = score_rows[0][1:]
    labels = np.array([int(v[1:]) - 1 for v in score_rows[1][1:]])
    matrix = np.array([row[1:] for row in score_rows[7:]], dtype=float).T
    require(matrix.shape == (311, 91) and np.isfinite(matrix).all(), "Score schema differs")
    require(len(set(ids)) == 311 and len({row[0] for row in score_rows[7:]}) == 91,
            "Duplicate score identifiers")
    with bridge_file.open(encoding="utf-8", newline="") as handle:
        records = list(csv.DictReader(handle))
    cohort = {row["author_column"]: row["Cohort"] for row in records}
    require(len(records) == 311 and set(ids) == set(cohort), "Identity-bridge mismatch")
    ix = np.flatnonzero([cohort[key] == "CM-025" for key in ids])
    n = len(ix)
    require(n == 250, "Wrong trial subset")
    correlations = np.corrcoef(matrix)
    all_distances = squareform(pdist(correlations))
    dynamic = linkage(pdist(correlations[np.ix_(ix, ix)]), method="complete")
    fixed = linkage(squareform(all_distances[np.ix_(ix, ix)], checks=True), method="complete")
    original = labels[ix]
    paths = {}
    c3_disagreement = {}
    primary_metrics = {}
    actual = json.loads(case_file.read_text(encoding="utf-8"))["actual"]
    require(len(actual) == 2, "Expected both Q2 paths")
    for name, tree, record in zip(("dynamic", "fixed"), (dynamic, fixed), actual):
        aligned = align(cut_tree(tree, n_clusters=3).ravel(), original)
        require(record["mode"] == name and record["sample_ids"] == [ids[i] for i in ix]
                and np.array_equal(record["reference_labels"], original)
                and np.array_equal(record["labels"], aligned), "Saved primary path disagrees")
        paths[name] = aligned
        c3_disagreement[name] = (aligned == 2) != (original == 2)
        primary_metrics[name] = {"changed": int((aligned != original).sum()),
                                 "c3_crossings": int(c3_disagreement[name].sum())}
    d, f = paths["dynamic"], paths["fixed"]
    shared = clades(dynamic, n) & clades(fixed, n)
    proper = [c for c in shared if 1 < len(c) < n]
    pairs = counts(d, f, 3)
    discordant_blocks = []
    for left in range(3):
        for right in range(3):
            if left != right and pairs[left, right]:
                sizes = maximal_blocks(shared, (d == left) & (f == right))
                discordant_blocks.append({"dynamic": left + 1, "fixed": right + 1,
                                          "total_n": sum(sizes), "common_clade_sizes": sizes})
    cuts = []
    for k in range(2, 11):
        dcut, fcut = (cut_tree(tree, n_clusters=k).ravel() for tree in (dynamic, fixed))
        table = counts(dcut, fcut, k)
        rows, cols = linear_sum_assignment(table, maximize=True)
        cuts.append({"k": k, "adjusted_rand": round(adjusted_rand(table), 8),
                     "direct_minimum_disagreements": n - int(table[rows, cols].sum())})
    def paired(a, b):
        return {"neither": int((~a & ~b).sum()), "dynamic_only": int((a & ~b).sum()),
                "fixed_only": int((~a & b).sum()), "both": int((a & b).sum())}
    return {
        "input_braun_score_sha256": score_digest, "n": n, "table2a": primary_metrics,
        "table2b_three_class": paired(d != original, f != original),
        "table2b_c3": paired(c3_disagreement["dynamic"], c3_disagreement["fixed"]),
        "baseline_aligned_final_disagreements": int((d != f).sum()),
        "baseline_aligned_c3_disagreements": int(((d == 2) != (f == 2)).sum()),
        "three_group_cross_table_dynamic_rows_fixed_columns": pairs.tolist(),
        "proper_internal_clades_per_tree": n - 2, "shared_proper_internal_clades": len(proper),
        "common_proper_clades_size_histogram": dict(sorted(Counter(map(len, proper)).items())),
        "discordant_cells_maximal_common_clades_including_singletons": discordant_blocks,
        "cut_sensitivity_dynamic_vs_fixed": cuts,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True, type=Path, help="Completed base run directory")
    parser.add_argument("--output", type=Path, required=True, help="New aggregate JSON path")
    args = parser.parse_args()
    result = run(args.run)
    with args.output.open("x", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
