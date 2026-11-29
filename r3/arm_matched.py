"""Compare the trial restriction with 100 draws matching its two arm counts."""
import argparse
import json
from itertools import permutations
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import cut_tree, linkage
from scipy.spatial.distance import pdist

from post_review_analysis_20261120 import BRAUN_NAME, arm_lookup, read_scores


def cluster_counts(correlation, baseline, indices):
    within = correlation[np.ix_(indices, indices)]
    tree = linkage(pdist(within, metric="euclidean"), method="complete")
    raw = cut_tree(tree, n_clusters=3).ravel()
    old = baseline[indices]
    mappings = list(permutations(range(3)))
    scores = [int(np.sum(np.asarray(p)[raw] == old)) for p in mappings]
    new = np.asarray(mappings[scores.index(max(scores))])[raw]
    return (int(np.sum(old != new)), int(np.sum((old == 2) != (new == 2))),
            scores.count(max(scores)))


def summarize(values, observed):
    vals = np.asarray(values)
    return {"min": int(vals.min()), "median": float(np.median(vals)), "max": int(vals.max()),
            "below": int((vals < observed).sum()), "equal": int((vals == observed).sum()),
            "above": int((vals > observed).sum()), "trial": observed}


def calculate(run):
    analysis = run / "extended" / "analysis"
    scores = read_scores((analysis / "outputs/Braun_scores.csv").read_bytes(), 311)
    trial_scores = read_scores((analysis / "outputs/CM025_scores.csv").read_bytes(), 250)
    lookup = arm_lookup(analysis / "inputs" / BRAUN_NAME, scores["ids"])
    arms = np.asarray([lookup[key] for key in scores["ids"]])
    everolimus = np.flatnonzero(arms == "EVEROLIMUS")
    nivolumab = np.flatnonzero(arms == "NIVOLUMAB")
    trial = np.isin(scores["ids"], trial_scores["ids"])
    if (len(everolimus), len(nivolumab), trial[everolimus].sum(), trial[nivolumab].sum()) != (130, 181, 130, 120):
        raise ValueError("Unexpected sample or treatment-arm roster")
    baseline = np.asarray(scores["publication"])
    correlation = np.corrcoef(scores["values"])
    actual = cluster_counts(correlation, baseline, np.flatnonzero(trial))
    if actual != (56, 25, 1):
        raise ValueError("Trial restriction failed the published comparison")
    rng = np.random.Generator(np.random.PCG64(20261125))
    changes, crossings, others, ties = [], [], [], 0
    for _ in range(100):
        selected = np.sort(np.r_[everolimus, rng.choice(nivolumab, 120, replace=False)])
        changed, crossed, maps = cluster_counts(correlation, baseline, selected)
        changes.append(changed)
        crossings.append(crossed)
        others.append(int(np.sum(~trial[selected])))
        ties += int(maps > 1)
    return {"seed": 20261125, "draws": 100, "nivolumab": 120, "everolimus": 130,
            "tied_mappings": ties, "other_trial_participants": summarize(others, 0),
            "overall_changes": summarize(changes, actual[0]),
            "C3_crossings": summarize(crossings, actual[1])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = calculate(args.run)
    with args.output.open("x", encoding="utf-8") as stream:
        stream.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
