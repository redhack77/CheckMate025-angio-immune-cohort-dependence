"""Recalculate aggregate revision tables from the fixed-score renal study outputs.

Use --run RUN_DIRECTORY after running run_all.py with its three source inputs, or use the local
--archive CASE_ZIP with --braun-scores ORIGINAL_TSV. No patient rows are emitted.
"""
import argparse
import csv
import hashlib
import io
import json
from contextlib import nullcontext
from itertools import permutations
from math import comb
from pathlib import Path
from statistics import median
from zipfile import ZipFile

import numpy as np


COLLECTION_SIZES = {"JAVELIN": 726, "Braun": 311, "CM025": 250}
BRAUN_NAME = "Enrichment-Angio-Immune-Clusters-Braun.txt"
BRAUN_SHA256 = "615d55b5c42caa2e010af3532b07b388d833ff040e00b92a13b483858f5f6398"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_scores(content, n):
    reader = csv.reader(io.StringIO(content.decode("utf-8")))
    header = next(reader)
    require(header[:3] == ["sample_id", "publication_label", "baseline_label"]
            and len(set(header[3:])) == 91, "Unexpected score schema")
    rows = list(reader)
    ids = [row[0] for row in rows]
    values = np.asarray([row[3:] for row in rows], dtype=float)
    require(values.shape == (n, 91) and np.isfinite(values).all()
            and len(set(ids)) == n, "Unexpected score matrix")
    return {"ids": ids, "values": values, "features": header[3:],
            "publication": [int(row[1]) for row in rows],
            "baseline": [int(row[2]) for row in rows]}


def arm_lookup(path, braun_ids):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == BRAUN_SHA256, "Unexpected Braun score digest")
    reader = csv.reader(io.StringIO(data.decode("utf-8")), delimiter="\t")
    ids = next(reader)[1:]
    next(reader)  # archive label row
    arm = next(reader)
    require(ids == braun_ids and arm[0] == "Arm" and len(arm) == len(ids) + 1
            and set(arm[1:]) == {"NIVOLUMAB", "EVEROLIMUS"}, "Braun arm linkage failed")
    return dict(zip(ids, arm[1:]))


def cross_path_counts(baseline, dynamic, fixed):
    dyn_change = dynamic != baseline
    fix_change = fixed != baseline
    return {
        "neither": int((~dyn_change & ~fix_change).sum()),
        "dynamic_only": int((dyn_change & ~fix_change).sum()),
        "fixed_only": int((~dyn_change & fix_change).sum()),
        "both": int((dyn_change & fix_change).sum()),
        "dynamic_vs_fixed_different": int((dynamic != fixed).sum()),
    }


def adjusted_rand(table):
    t = np.asarray(table, dtype=int)
    total_pairs = comb(int(t.sum()), 2)
    common = sum(comb(int(n), 2) for n in t.flat)
    row = sum(comb(int(n), 2) for n in t.sum(axis=1))
    col = sum(comb(int(n), 2) for n in t.sum(axis=0))
    return 2 * (common * total_pairs - row * col) / ((row + col) * total_pairs - 2 * row * col)


def primary_results(cases, cm):
    dynamic, fixed = cases["actual"]
    require([dynamic["mode"], fixed["mode"]] == ["dynamic", "fixed"]
            and dynamic["sample_ids"] == fixed["sample_ids"] == cm["ids"]
            and dynamic["reference_labels"] == fixed["reference_labels"] == cm["publication"]
            and dynamic["labels"] == cm["baseline"], "Unpaired primary records")
    base = np.asarray(cm["publication"])
    dyn = np.asarray(dynamic["labels"])
    fix = np.asarray(fixed["labels"])
    permitted = list(permutations(range(3)))
    paths = {}
    for rec, labels in [(dynamic, dyn), (fixed, fix)]:
        table = np.zeros((3, 3), dtype=int)
        np.add.at(table, (base, labels), 1)
        require(np.array_equal(table, rec["table"]), "Archived contingency table differs")
        scores = sorted((sum(table[i, p[i]] for i in range(3)) for p in permitted), reverse=True)
        require(scores[0] > scores[1] and scores[0] == table.trace(), "Unexpected label alignment")
        paths[rec["mode"]] = {"old_by_new_counts": table.tolist(),
                              "best_membership_overlap": int(scores[0]),
                              "runner_up_membership_overlap": int(scores[1]),
                              "adjusted_rand_vs_original": round(adjusted_rand(table), 10)}
    means = []
    for labels in [base, dyn]:
        means.extend(cm["values"][labels == i].mean(axis=0) for i in range(3))
    correlation = np.corrcoef(means)[:3, 3:]
    rank = sorted(permitted, key=lambda p: sum(correlation[i, p[i]] for i in range(3)), reverse=True)
    retained = cm["values"][(base == 2) & (dyn == 2)]
    entrants = cm["values"][(base != 2) & (dyn == 2)]
    disjoint_correlation = np.corrcoef(retained.mean(axis=0), entrants.mean(axis=0))[0, 1]
    return {
        "n": len(base), "paths": paths,
        "three_class_paired": cross_path_counts(base, dyn, fix),
        "c3_paired": cross_path_counts(base == 2, dyn == 2, fix == 2),
        "mean_profile_correlations_original_rows_restricted_columns": correlation.round(10).tolist(),
        "profile_correspondence_ranked": [
            {"restricted_labels_in_order_of_original_C1_C2_C3": ["C" + str(i + 1) for i in p],
             "sum_of_correlations": round(float(sum(correlation[i, p[i]] for i in range(3))), 10)}
            for p in rank
        ],
        "disjoint_c3_groups": {"retained_n": len(retained), "entered_n": len(entrants),
                               "mean_profile_correlation": round(float(disjoint_correlation), 10)},
    }


def random_composition(cases, ids, trial_ids, arm):
    def counts(keys):
        keys = set(keys)
        require(len(keys) == 250, "Incorrect subset size")
        return {"CM025": len(keys & trial_ids), "other_trials": len(keys - trial_ids),
                "nivolumab": sum(arm[s] == "NIVOLUMAB" for s in keys),
                "everolimus": sum(arm[s] == "EVEROLIMUS" for s in keys)}

    require(len(cases) == 100, "Incorrect number of random subsets")
    results = []
    for case in cases:
        keys = [ids[i] for i in case["indices"]]
        require(keys == case["sample_ids"], "Random-subset linkage failed")
        results.append(counts(keys))
    actual = counts(trial_ids)
    random = {}
    for field in actual:
        a = [row[field] for row in results]
        random[field] = {"min": min(a), "median": median(a), "max": max(a)}
    return {"actual": actual, "random_draws": len(cases), "random": random}


def split_subsets(groups, scores):
    result = {}
    for name, cases in groups.items():
        require(len(cases) == 20, "Incorrect split-half input")
        included = [set(), set()]
        disagreed = [set(), set()]
        for j, case in enumerate(cases):
            half = j // 10
            keys = [scores[name]["ids"][i] for i in case["indices"]]
            expected = [scores[name]["baseline"][i] for i in case["indices"]]
            require(keys == case["sample_ids"] and expected == case["reference_labels"]
                    and len(keys) == len(case["labels"]), "Split-half linkage failed")
            included[half].update(keys)
            disagreed[half].update(k for k, left, right in zip(keys, expected, case["labels"])
                                   if left != right)
        require(included[0] == included[1] == set(scores[name]["ids"]),
                "Split halves have different eligible denominators")
        first, second = disagreed
        result[name] = {"observed_in_both_halves_n": len(included[0]),
                        "positive_first_only": len(first - second),
                        "positive_second_only": len(second - first),
                        "different_ever_observed_status": len(first ^ second)}
    return result


def frozen_comparisons(cases, scores):
    additions = {(k, i): [] for k in COLLECTION_SIZES for i in range(3)}
    for case in cases["additions"]:
        additions[case["cohort"], case["reference_id"]].append(case)
    corr = {key: np.corrcoef(group["values"]) for key, group in scores.items()}
    unique = {k: set() for k in scores}
    rows = []
    seen = set()
    for ref in cases["references"]:
        key, index = ref["cohort"], ref["reference_id"]
        require((key, index) not in seen, "Duplicate reference")
        seen.add((key, index))
        ix = np.asarray(ref["indices"])
        ids = scores[key]["ids"]
        require([ids[i] for i in ix] == ref["sample_ids"], "Reference linkage failed")
        profile = corr[key][np.ix_(ix, ix)]
        labels = np.asarray(ref["labels"])
        med = np.asarray(ref["medoid_local_indices"])
        require(np.array_equal(labels[med], [0, 1, 2]), "Medoid label order differs")
        prototypes = profile[med]
        # Each column is a distance to one medoid in the original reference coordinates.
        distances = np.column_stack([np.linalg.norm(profile - v, axis=1) for v in prototypes])
        assigned = distances.argmin(axis=1)
        tied = np.isclose(distances, distances.min(axis=1, keepdims=True), rtol=1e-12, atol=1e-12)
        queries = additions[key, index]
        query_ix = np.array([case["new_index"] for case in queries])
        require(sorted(query_ix) == sorted(set(range(len(ids))) - set(ix)),
                "Queries are not the complement of the reference")
        require([ids[i] for i in query_ix] == [case["new_sample_id"] for case in queries],
                "Query linkage failed")
        query_profiles = corr[key][np.ix_(query_ix, ix)]
        query_dist = np.column_stack([np.linalg.norm(query_profiles - v, axis=1) for v in prototypes])
        frozen = query_dist.argmin(axis=1)
        require(np.array_equal(frozen, [case["fixed_medoid_new_label"] for case in queries]),
                "Saved frozen query labels did not reproduce")
        unique[key].update(ids[i] for i in query_ix)
        rows.append({"collection": key, "reference_index": index, "reference_n": len(labels),
                     "tree_vs_nearest_medoid_different": int((labels != assigned).sum()),
                     "tree_vs_nearest_medoid_c3_different": int(((labels == 2) != (assigned == 2)).sum()),
                     "nearest_medoid_near_ties_n": int((tied.sum(axis=1) > 1).sum()),
                     "query_n": len(queries),
                     "query_dynamic_vs_frozen_different":
                         int((frozen != [case["dynamic_new_label"] for case in queries]).sum())})
    require(seen == set(additions), "Incomplete reference configurations")
    return {"references": rows, "unique_query_ids_within_collection": {k: len(v) for k, v in unique.items()},
            "shared_query_ids_Braun_CM025": len(unique["Braun"] & unique["CM025"]),
            "saved_query_assignments_verified": sum(row["query_n"] for row in rows)}


def calculate(read_member, braun_scores_path):
    def cases(name):
        return json.loads(read_member(name + ".json"))

    scores = {name: read_scores(read_member(name + "_scores.csv"), n)
              for name, n in COLLECTION_SIZES.items()}
    cm, braun = scores["CM025"], scores["Braun"]
    positions = {k: i for i, k in enumerate(braun["ids"])}
    cm_indices = [positions[k] for k in cm["ids"]]
    require(cm["features"] == braun["features"]
            and np.array_equal(cm["values"], braun["values"][cm_indices]),
            "CheckMate025 does not match the corresponding Braun columns")
    arms = arm_lookup(braun_scores_path, braun["ids"])
    return {
        "revision_date": "2026-11-20",
        "fixed_Braun_source_sha256": BRAUN_SHA256,
        "scope": "Aggregate diagnostics on saved fixed-score partitions; no reclustering or outcome modelling.",
        "primary": primary_results(cases("Q2_cases"), cm),
        "random250_composition": random_composition(cases("Q3_cases"), braun["ids"], set(cm["ids"]), arms),
        "first_ten_vs_last_ten": split_subsets(cases("Q4_legacy_cases"), scores),
        "frozen_rule": frozen_comparisons(cases("Q5_cases"), scores),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--run", type=Path, help="Directory produced by run_all.py")
    src.add_argument("--archive", type=Path, help="Local archived case ZIP")
    parser.add_argument("--braun-scores", type=Path, help="Original Braun score TSV (archive mode only)")
    parser.add_argument("--output", type=Path, help="New aggregate JSON file (default: stdout)")
    args = parser.parse_args()
    if bool(args.archive) != bool(args.braun_scores):
        parser.error("--braun-scores is required with --archive and unused with --run")
    with ZipFile(args.archive) if args.archive else nullcontext() as archive:
        if archive:
            def read_member(name):
                return archive.read("analysis/outputs/" + name)
            braun_scores_path = args.braun_scores
        else:
            analysis = args.run / "extended" / "analysis"
            def read_member(name):
                return (analysis / "outputs" / name).read_bytes()
            braun_scores_path = analysis / "inputs" / BRAUN_NAME
        values = calculate(read_member, braun_scores_path)
    content = json.dumps(values, indent=2, allow_nan=False) + "\n"
    if args.output:
        with args.output.open("x", encoding="utf-8") as out:
            out.write(content)
    else:
        print(content, end="")


if __name__ == "__main__":
    main()
