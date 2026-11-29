"""Post hoc CheckMate025 score distributions and reference-local naming checks."""
import argparse
import csv
import hashlib
import json
import math
from itertools import permutations
from pathlib import Path

BRAUN_FILE = "Enrichment-Angio-Immune-Clusters-Braun.txt"
BRAUN_SHA256 = "615d55b5c42caa2e010af3532b07b388d833ff040e00b92a13b483858f5f6398"
SIGNATURES = ("AngiogenesisSignature", "HALLMARK_ANGIOGENESIS", "GO_T_CELL_ACTIVATION")
MAPS = tuple(permutations(range(3)))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def quantile(values, probability):
    ordered = sorted(values)
    h = (len(ordered) - 1) * probability
    index = math.floor(h)
    upper = min(index + 1, len(ordered) - 1)
    return ordered[index] + (h - index) * (ordered[upper] - ordered[index])


def c3_correlation_components(values, inherited, restricted):
    old = [i for i, label in enumerate(inherited) if label == 2]
    new = [i for i, label in enumerate(restricted) if label == 2]
    shared = sorted(set(old) & set(new))

    def centered_mean(indices):
        mean = [math.fsum(values[i][j] for i in indices) / len(indices)
                for j in range(len(values[0]))]
        offset = math.fsum(mean) / len(mean)
        return [v - offset for v in mean]

    def dot(left, right):
        return math.fsum(a * b for a, b in zip(left, right))

    left, right, common = map(centered_mean, (old, new, shared))
    denominator = math.sqrt(dot(left, left) * dot(right, right))
    common_left = [v * len(shared) / len(old) for v in common]
    common_right = [v * len(shared) / len(new) for v in common]
    other_left = [a - b for a, b in zip(left, common_left)]
    other_right = [a - b for a, b in zip(right, common_right)]
    same = dot(common_left, common_right) / denominator
    rest = (dot(common_left, other_right) + dot(other_left, common_right)
            + dot(other_left, other_right)) / denominator
    rho = dot(left, right) / denominator
    require(math.isclose(same + rest, rho, abs_tol=1e-12), "C3 decomposition failed")
    return {"original_n": len(old), "restricted_n": len(new), "shared_n": len(shared),
            "observed_r": round(rho, 10),
            "weighted_shared_mean_self_product": round(same, 10),
            "remaining_normalized_cross_products": round(rest, 10)}


def score_summary(analysis):
    source = analysis / "inputs" / BRAUN_FILE
    require(hashlib.sha256(source.read_bytes()).hexdigest() == BRAUN_SHA256,
            "Source file digest differs")
    with source.open(encoding="utf-8", newline="") as stream:
        source_rows = list(csv.reader(stream, delimiter="\t"))
    with (analysis / "outputs" / "CM025_scores.csv").open(encoding="utf-8", newline="") as stream:
        scores = csv.reader(stream)
        header = next(scores)
        rows = list(scores)
    ids = [r[0] for r in rows]
    require(len(ids) == len(set(ids)) == 250, "Unexpected restricted score rows")
    features = header[3:]
    require(len(features) == len(set(features)) == 91
            and [r[0] for r in source_rows[7:]] == features,
            "Official Braun score feature names differ")
    source_ids = source_rows[0][1:]
    require(len(source_ids) == len(set(source_ids)) == 311, "Unexpected Braun columns")
    ids_to_col = {identifier: i + 1 for i, identifier in enumerate(source_ids)}
    values = [[float(v) for v in r[3:]] for r in rows]
    inherited = [int(r[1]) for r in rows]
    restricted = [int(r[2]) for r in rows]
    for i, identifier in enumerate(ids):
        col = ids_to_col[identifier]
        require(values[i] == [float(r[col]) for r in source_rows[7:]]
                and all(math.isfinite(v) for v in values[i])
                and source_rows[1][col] == "C" + str(inherited[i] + 1),
                "Restricted scores or inherited label differ from official Braun input")
    cases = json.loads((analysis / "outputs" / "Q2_cases.json").read_bytes())["actual"]
    dynamic = next(c for c in cases if c["mode"] == "dynamic")
    require(dynamic["sample_ids"] == ids and dynamic["labels"] == restricted
            and dynamic["reference_labels"] == inherited, "Unpaired dynamic results")
    counts = [[sum(x == i and y == j for x, y in zip(inherited, restricted))
               for j in range(3)] for i in range(3)]
    require(counts == dynamic["table"], "Rebuilt contingency differs from saved case")
    groups = {
        "C3_entrants": [i for i, (x, y) in enumerate(zip(inherited, restricted)) if x != 2 and y == 2],
        "C3_retained": [i for i, (x, y) in enumerate(zip(inherited, restricted)) if x == y == 2],
        "C2_inherited": [i for i, x in enumerate(inherited) if x == 1],
        "C2_restricted": [i for i, y in enumerate(restricted) if y == 1],
    }
    summaries = {}
    for group, members in groups.items():
        summary = {"n": len(members), "scores": {}}
        for feature in SIGNATURES:
            column = features.index(feature)
            sample = [values[i][column] for i in members]
            summary["scores"][feature] = {
                statistic: round(quantile(sample, probability), 10)
                for statistic, probability in (("q1", .25), ("median", .5), ("q3", .75))
            }
        summaries[group] = summary
    return {
        "dynamic_counts_original_rows_restricted_columns": counts,
        "groups": summaries,
        "c3_centered_mean_correlation": c3_correlation_components(values, inherited, restricted),
        "quantiles": "Linear interpolation, h=(n-1)*p, equivalent to R type 7",
    }


def naming_summary(analysis):
    cases = json.loads((analysis / "outputs" / "Q5_cases.json").read_bytes())
    references = {}
    for ref in cases["references"]:
        key = (ref["cohort"], ref["reference_id"])
        require(key not in references, "Duplicate reference")
        partition = ref["labels"]
        members = ref["sample_ids"]
        require(len(members) == len(set(members)) == len(partition), "Invalid reference members")
        # A neutral code uses only set membership and the smallest member ID in each set.
        groups = sorted(range(3), key=lambda g: min(s for s, label in zip(members, partition)
                                                   if label == g))
        to_neutral = {label: rank for rank, label in enumerate(groups)}
        labels = [to_neutral[g] for g in partition]
        medoid_labels = [labels[i] for i in ref["medoid_local_indices"]]
        require(set(medoid_labels) == {0, 1, 2}, "Invalid stored medoids")
        references[key] = (members, labels, medoid_labels, to_neutral)
    tallies = {key: {"n": 0, "disagreements_reference_local": 0, "disagreements_archived": 0,
                     "different_query_agreement_status": 0, "different_reference_change_count": 0}
               for key in references}
    for case in cases["additions"]:
        key = (case["cohort"], case["reference_id"])
        ref_ids, target, medoid_labels, to_neutral = references[key]
        raw = case["raw_labels"]
        require(case["sample_ids"][:-1] == ref_ids and len(raw) == len(target) + 1
                and case["sample_ids"][-1] == case["new_sample_id"]
                and case["new_sample_id"] not in ref_ids, "Invalid appended query")
        contingency = [[0] * 3 for _ in range(3)]
        for original, reference in zip(raw[:-1], target):
            contingency[original][reference] += 1
        ranked = sorted((sum(contingency[g][mapping[g]] for g in range(3)), mapping)
                        for mapping in MAPS)
        require(ranked[-1][0] > ranked[-2][0], "Ambiguous reference-only mapping")
        matched, mapping = ranked[-1]
        dynamic = mapping[raw[-1]]
        distances = case["medoid_distances"]
        closest = min(range(3), key=lambda j: distances[j])
        require(sum(math.isclose(v, distances[closest], rel_tol=1e-12, abs_tol=1e-12)
                    for v in distances) == 1, "Ambiguous query-to-medoid distance")
        frozen = medoid_labels[closest]
        require(dynamic == to_neutral[case["dynamic_new_label"]]
                and frozen == to_neutral[case["fixed_medoid_new_label"]],
                "Neutral and archived names fail one-to-one correspondence")
        current = dynamic != frozen
        previous = case["dynamic_new_label"] != case["fixed_medoid_new_label"]
        row = tallies[key]
        row["n"] += 1
        row["disagreements_reference_local"] += int(current)
        row["disagreements_archived"] += int(previous)
        row["different_query_agreement_status"] += int(current != previous)
        row["different_reference_change_count"] += int(len(target) - matched != case["changed"])
    expected = {"JAVELIN": 146, "Braun": 63, "CM025": 50}
    require(set(tallies) == {(name, index) for name in expected for index in range(3)}
            and all(row["n"] == expected[key[0]] for key, row in tallies.items()),
            "Incomplete set of additions")
    return [{"collection": key[0], "reference": key[1], **row}
            for key, row in sorted(tallies.items())]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True, type=Path, help="Base-package run_all.py output directory")
    parser.add_argument("--output", required=True, type=Path, help="New aggregate-only JSON")
    args = parser.parse_args()
    analysis = args.run / "extended" / "analysis"
    values = {"date": "2026-11-25", "source_Braun_sha256": BRAUN_SHA256,
              "profiles": score_summary(analysis), "reference_naming": naming_summary(analysis)}
    with args.output.open("x", encoding="utf-8") as file:
        json.dump(values, file, allow_nan=False, indent=2)
        file.write("\n")


if __name__ == "__main__":
    main()
