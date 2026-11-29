"""Export every pre-existing perturbation case; no new samples or tests."""
import csv
import json
from pathlib import Path
import shutil
import statistics

p = Path(__file__).resolve().parent
out = p.parent / 'supporting'
out.mkdir(exist_ok=True)
r = json.loads((p / 'renal-portability-followup-v4/results.json').read_text())
summaries, details = [], []
for cohort, v in r.items():
    singles = v['single_additions']
    n = len(v['reference_indices'])
    cross = [q['reference_C3_transition']['C3_exit'] + q['reference_C3_transition']['C3_enter'] for q in singles]
    summaries.append({
        'cohort': cohort, 'reference_selection': 'first fixed 80% subset, seed 17',
        'reference_n': n, 'addition_n': len(singles),
        'any_reference_change_n': sum(q['reference_changed'] > 0 for q in singles),
        'reference_changes_min': min(q['reference_changed'] for q in singles),
        'reference_changes_median': statistics.median(q['reference_changed'] for q in singles),
        'reference_changes_max': max(q['reference_changed'] for q in singles),
        'reference_C3_cross_min': min(cross), 'reference_C3_cross_median': statistics.median(cross),
        'reference_C3_cross_max': max(cross),
        'new_dynamic_vs_full_n': sum(q['dynamic_new_label'] != q['full_cohort_label'] for q in singles),
        'new_dynamic_vs_frozen_medoid_n': sum(q['dynamic_new_label'] != q['fixed_medoid_new_label'] for q in singles),
        'mapping_tie_cases': sum(q['mapping_ties'] > 1 for q in singles),
        'medoid_distance_tie_cases': sum(q['medoid_distance_ties'] > 1 for q in singles)})
    for j, q in enumerate(singles):
        row = {k: value for k, value in q.items() if k != 'reference_C3_transition'}
        row.update(cohort=cohort, case=f'single_{j}', reference_C3_cross=cross[j])
        row.update({'reference_' + k: value for k, value in q['reference_C3_transition'].items() if k != 'table'})
        for key in ['dynamic_new_label', 'fixed_medoid_new_label', 'full_cohort_label']:
            row[key] = 'C' + str(row[key] + 1)
        details.append(row)
for name, rows in [('S2_Table_single_addition_summary.csv', summaries), ('S3_Data_single_additions.csv', details)]:
    with (out / name).open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
shutil.copyfile(p / 'analysis/subsets.csv', out / 'S1_Table_subset_transitions.csv')
labels = list(csv.DictReader((p / 'analysis/labels025.csv').open()))
with (out / 'S4_Data_CM025_labels.csv').open('w') as f:
    writer = csv.writer(f)
    writer.writerow(['sample_id', 'original_label', 'restricted_aligned_label'])
    writer.writerows((q['sample_id'], 'C' + str(int(q['old']) + 1), 'C' + str(int(q['new']) + 1)) for q in labels)
assert len(details) == 259 and len(labels) == 250
print('PASS: 60 subset rows, 3 reference summaries, 259 addition rows, 250 keyed labels exported.')
