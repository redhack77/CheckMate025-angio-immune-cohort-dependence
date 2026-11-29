"""Write only transition counts and margins from a verified local renal rebuild."""
import argparse
import csv
import itertools
import json
from fractions import Fraction
from math import comb
from pathlib import Path


def ari(table):
    rows = [sum(row) for row in table]
    cols = [sum(col) for col in zip(*table)]
    a = sum(comb(x, 2) for x in rows)
    b = sum(comb(x, 2) for x in cols)
    c = sum(comb(x, 2) for row in table for x in row)
    expectation = Fraction(a * b, comb(sum(rows), 2))
    return (c - expectation) / (Fraction(a + b, 2) - expectation)


def table_from(ref, new):
    m = [[0, 0, 0] for _ in range(3)]
    for a, b in zip(ref, new):
        m[a][b] += 1
    return m


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('verified_run', type=Path)
    p.add_argument('output', type=Path, help='New and empty destination directory')
    args = p.parse_args()
    root = args.verified_run
    assert json.loads((root / 'VERIFICATION.json').read_bytes())['complete']
    d = json.loads((root / 'extended/analysis/outputs/Q2_summary.json').read_bytes())
    s1 = json.loads((root / 's1/reproducibility/analysis/results.json').read_bytes())
    result = {}
    wide = []
    spec = {'dynamic': (56, 25, 1, 24), 'fixed': (34, 28, 0, 28)}
    assert d['actual_dynamic']['reference_labels'] == d['actual_fixed']['reference_labels']
    for mode, want in spec.items():
        a = d['actual_' + mode]
        ref, raw, aligned = (a[k] for k in ['reference_labels', 'raw_labels', 'labels'])
        assert len(ref) == len(raw) == len(aligned) == 250
        assert all(set(x) == {0, 1, 2} for x in (ref, raw, aligned))
        scores = [(sum(i == perm[j] for i, j in zip(ref, raw)), perm)
                  for perm in itertools.permutations(range(3))]
        best = max(x for x, _ in scores)
        winners = [perm for n, perm in scores if n == best]
        assert len(winners) == a['ties'] == 1 and best == a['matched']
        assert list(winners[0]) == a['mapping'] and [winners[0][j] for j in raw] == aligned
        m = table_from(ref, aligned)
        assert m == a['table']
        if mode == 'dynamic':
            assert m == s1['CM025_transition_table']
        rows, cols = [sum(row) for row in m], [sum(col) for col in zip(*m)]
        exit3, enter3 = sum(m[2][:2]), m[0][2] + m[1][2]
        change = sum(rows) - sum(m[i][i] for i in range(3))
        assert (change, exit3 + enter3, exit3, enter3) == want
        assert change == a['changed'] and exit3 + enter3 == a['C3_boundary_changes']
        assert rows == [83, 94, 73] and sum(cols) == sum(rows) == 250
        label = 'dynamic_recomputed_profiles' if mode == 'dynamic' else 'fixed_full_distances'
        assert ari(m) == ari(table_from(ref, raw))
        wide.extend((label, 'C' + str(i + 1), *row, rows[i]) for i, row in enumerate(m))
        wide.append((label, 'Total', *cols, 250))
        result[label] = {'n':250, 'overall_changes':change, 'C3_boundary_crossings':exit3 + enter3,
                         'C3_exits':exit3, 'C3_entries':enter3,
                         'maximum_overlap_matches':best, 'optimum_unique':True,
                         'adjusted_rand_internal_only':float(ari(m))}
    dest = args.output
    dest.mkdir(exist_ok=False)
    with (dest / 'CM025_transition_counts.csv').open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['restriction_path','original_Braun_label','aligned_C1','aligned_C2','aligned_C3','row_total'])
        w.writerows(wide)
    (dest / 'aggregate_internal_check.json').write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
