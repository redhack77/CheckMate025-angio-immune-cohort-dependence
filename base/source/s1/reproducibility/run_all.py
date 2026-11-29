"""Regenerate the fixed-score analysis; no network or survival modelling.

Run with Python containing numpy/scipy and Rscript on PATH. If R needs an
activation wrapper, set RSCRIPT_COMMAND_JSON to a JSON list ending in Rscript.
"""
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time

import numpy as np
import scipy

p = Path(__file__).resolve().parent
v3 = p / 'renal-classifier-portability-v3'
v4 = p / 'renal-portability-followup-v4'
a = p / 'analysis'
logs = p / 'logs'
logs.mkdir(exist_ok=True)
rcommand = json.loads(os.environ.get('RSCRIPT_COMMAND_JSON', '["Rscript"]'))
if not isinstance(rcommand, list) or not rcommand or not shutil.which(rcommand[0]):
    raise RuntimeError('Rscript not available; set PATH or RSCRIPT_COMMAND_JSON.')
receipts = []

def execute(name, command, cwd):
    start = time.monotonic()
    proc = subprocess.run(command, cwd=cwd, capture_output=True, text=True, timeout=300)
    (logs / (name + '.log')).write_text(proc.stdout + '\nSTDERR:\n' + proc.stderr)
    receipt = {'step': name, 'exit_code': proc.returncode,
               'seconds': round(time.monotonic() - start, 3)}
    receipts.append(receipt)
    (logs / 'steps.json').write_text(json.dumps(receipts, indent=2))
    if proc.returncode:
        raise RuntimeError(f'{name} failed; see logs/{name}.log')
    print(name, 'PASS', flush=True)

execute('01_full_matrices_and_subsets', [sys.executable, str(v3 / 'run.py')], v3)
execute('02_identifier_transform', rcommand + [str(v4 / 'bridge.R'), str(v4)], v4)
execute('03_all_partition_cases', [sys.executable, str(v4 / 'run.py')], v4)
execute('04_independent_R_322_partitions', rcommand + [str(v4 / 'verify.R'), str(v4)], v4)
inputs = a / 'inputs'
inputs.mkdir(exist_ok=True)
for source, name in [(v3 / 'Enrichment-Angio-Immune-Clusters-Braun.txt', 'Braun.txt'),
                     (v4 / 'results.json', 'v4_results.json'),
                     (v4 / 'identity_bridge.csv', 'identity_bridge.csv'),
                     (v4 / 'verify_cases.csv', 'verify_cases.csv'),
                     (v4 / 'CM025_baseline.csv', 'CM025_baseline.csv')]:
    shutil.copyfile(source, inputs / name)
execute('05_independent_R_ID_labels', rcommand + [str(a / 'regenerate_labels.R'), str(a)], a)
execute('06_transition_and_profile_summaries', [sys.executable, str(a / 'run.py')], a)
execute('07_independent_R_summaries_figures', rcommand + [str(a / 'verify_and_plot.R'), str(a)], a)

# A deterministic row-order test: restore the keyed input after proving invariance.
keyfile = inputs / 'CM025_labels_by_id.csv'
original = keyfile.read_bytes()
expected = (a / 'results.json').read_bytes()
rows = list(csv.DictReader(keyfile.open()))
try:
    with keyfile.open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows[::-1])
    execute('08_reverse_key_rows', [sys.executable, str(a / 'run.py')], a)
    assert (a / 'results.json').read_bytes() == expected
finally:
    keyfile.write_bytes(original)
execute('09_restore_manifest', [sys.executable, str(a / 'run.py')], a)
execute('10_export_supporting', [sys.executable, str(p / 'export_supporting.py')], p)
execute('11_independent_R_addition_metrics', rcommand + [str(p / 'verify_supporting.R'), str(p)], p)

summary = json.loads(expected)
assert summary['CM025_transition_table'] == [[80, 3, 0], [28, 42, 24], [0, 1, 72]]
assert summary['CM025_main']['C3_boundary_changes'] == 25
checks = list(csv.DictReader((v4 / 'R_verification.csv').open()))
assert len(checks) == 322 and all(q['passed'] == 'TRUE' for q in checks)
reference = p.parent / 'reference' / 'expected_summary_v7.json'
same = json.loads(reference.read_text()) == summary if reference.exists() else None
if same is False:
    raise AssertionError('Results differ from the historical summary.')
receipt = {
    'complete': True,
    'scope': 'fixed author enrichment matrices + verified clinical extract to partitions, summaries and figures; GSVA not rerun',
    'independent_R_partition_cases': len(checks),
    'ID_row_order_invariance': True,
    'numerical_summary_matches_v7': same,
    'summary_sha256': hashlib.sha256(expected).hexdigest(),
    'environment': {'python': platform.python_version(), 'numpy': np.__version__, 'scipy': scipy.__version__},
    'steps': receipts,
}
(p / 'PIPELINE_VERIFICATION.json').write_text(json.dumps(receipt, indent=2))
print(json.dumps(receipt, indent=2))
