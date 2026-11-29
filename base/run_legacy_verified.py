"""Portable fixed-score reproduction, with unchanged scientific scripts."""
from pathlib import Path, PurePosixPath
import stat
import zipfile


def safe_extract(archive, destination):
    """Validate every ZIP member before extracting any; reject links/escapes."""
    destination = Path(destination).resolve()
    with zipfile.ZipFile(archive) as z:
        seen = set()
        for i in z.infolist():
            name = i.filename
            p = PurePosixPath(name)
            if (p.is_absolute() or '..' in p.parts or '\\' in name or ':' in name
                    or stat.S_ISLNK(i.external_attr >> 16) or name in seen
                    or not (destination / name).resolve().is_relative_to(destination)):
                raise ValueError('Unsafe ZIP member: ' + name)
            seen.add(name)
        if z.testzip() is not None:
            raise ValueError('ZIP CRC failure')
        z.extractall(destination)


def main():
    import argparse
    import csv
    import datetime
    import hashlib
    import json
    import os
    import platform
    import shutil
    import struct
    import subprocess
    import sys
    import time
    import numpy
    import scipy

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', default='run', help='NEW output directory (default: ./run)')
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    source = root / 'source'
    out = Path(args.output).resolve()
    if out.exists():
        raise RuntimeError('Output already exists; refusing to overwrite execution evidence: ' + str(out))
    if numpy.__version__ != '2.4.6' or scipy.__version__ != '1.17.1':
        raise RuntimeError('Use pinned requirements.txt: numpy 2.4.6 and scipy 1.17.1')
    r = json.loads(os.environ.get('RSCRIPT_COMMAND_JSON', '["Rscript"]'))
    if not isinstance(r, list) or not r or not all(isinstance(x, str) for x in r):
        raise ValueError('RSCRIPT_COMMAND_JSON must be a nonempty JSON command array')
    executable = shutil.which(r[0])
    if not executable:
        raise RuntimeError('R unavailable; configure RSCRIPT_COMMAND_JSON or PATH')
    r[0] = executable
    before = {str(f.relative_to(source)): hashlib.sha256(f.read_bytes()).hexdigest()
              for f in sorted(source.rglob('*')) if f.is_file()}
    manifest = json.loads((root / 'SOURCE_MANIFEST.json').read_text())
    for row in manifest:
        assert hashlib.sha256((root / row['path']).read_bytes()).hexdigest() == row['sha256'], row['path']
    # Reject inherited outputs/derived validation; genuine published matrix labels remain.
    forbidden = {'results.json', 'identity_bridge.csv', 'expected_summary_v7.json'}
    assert not any(f.name in forbidden or 'outputs' in f.parts or 'validation' in f.parts
                   for f in source.rglob('*'))
    out.mkdir(parents=True)
    logs = out / 'logs'; logs.mkdir()
    shutil.copytree(source / 's1', out / 's1')
    shutil.copytree(source / 'extended', out / 'extended')
    shutil.copytree(source / 'frequency', out / 'extended/editorial/frequency')
    shutil.copyfile(source / 'make_figures.R', out / 'extended/make_figures.R')
    (out / 'extended/supporting').mkdir()
    (out / 'INITIAL_MANIFEST.json').write_text(json.dumps({str(f.relative_to(out)): hashlib.sha256(f.read_bytes()).hexdigest()
                       for f in sorted(out.rglob('*')) if f.is_file()}, indent=2))
    env = os.environ.copy()
    env.update(PYTHONDONTWRITEBYTECODE='1', RSCRIPT_COMMAND_JSON=json.dumps(r))
    # Unchanged legacy frequency test uses RSCRIPT.split(); a PATH shim preserves
    # JSON wrapper arguments (including spaces) without modifying scientific code.
    bin_dir = out / 'runtime-bin'; bin_dir.mkdir()
    shim = bin_dir / 'Rscript'
    shim.write_text('#!/usr/bin/env python3\nimport json,os,sys\nr=json.loads(os.environ["PORTABLE_R_COMMAND_JSON"])\nos.execvp(r[0],r+sys.argv[1:])\n')
    shim.chmod(0o755)
    env.update(PORTABLE_R_COMMAND_JSON=json.dumps(r), RSCRIPT='Rscript',
               PATH=str(bin_dir) + os.pathsep + str(Path(sys.executable).parent) + os.pathsep + env.get('PATH', ''))
    receipts = []
    def execute(name, command, cwd):
        start = time.monotonic()
        with (logs / (name + '.log')).open('w') as log:
            p = subprocess.run(command, cwd=cwd, env=env, stdout=log, stderr=subprocess.STDOUT, timeout=1800)
        receipts.append({'step': name, 'command': command, 'cwd': str(cwd), 'exit_code': p.returncode,
                         'seconds': time.monotonic() - start,
                         'finished': datetime.datetime.now().astimezone().isoformat()})
        (out / 'COMMAND_RECEIPTS.json').write_text(json.dumps(receipts, indent=2))
        if p.returncode:
            raise RuntimeError(name + ' failed; inspect ' + str(logs / (name + '.log')))
        print(name, 'PASS', flush=True)

    (out / 'ENVIRONMENT.json').write_text(json.dumps({'python': sys.version, 'executable': sys.executable,
        'numpy': numpy.__version__, 'scipy': scipy.__version__, 'platform': platform.platform(),
        'R_command': r, 'no_install_or_network_steps': True}, indent=2))
    execute('00_R_environment', r + ['-e', 'stopifnot(as.character(getRversion())=="4.5.3",capabilities("cairo"),capabilities("png")); sessionInfo(); capabilities()'], out)
    s1 = out / 's1/reproducibility'
    execute('01_S1_pipeline', [sys.executable, str(s1 / 'run_all.py')], s1)
    a = out / 'extended/analysis'
    (a / 'inputs').mkdir(); (a / 'validation').mkdir()
    for name in ['Enrichment-Angio-Immune-Clusters-Braun.txt', 'Javelin-Renal-Enrichment-and-Cluster-Results.txt']:
        shutil.copyfile(s1 / 'renal-classifier-portability-v3' / name, a / 'inputs' / name)
    shutil.copyfile(s1 / 'renal-portability-followup-v4/clinical_bridge_input.csv', a / 'inputs/clinical_bridge_input.csv')
    bridges = []
    for src, dst in [('renal-classifier-portability-v3/results.json', 'validation/v3_results.json'),
                     ('renal-portability-followup-v4/results.json', 'validation/v4_results.json'),
                     ('renal-portability-followup-v4/identity_bridge.csv', 'inputs/identity_bridge.csv')]:
        shutil.copyfile(s1 / src, a / dst)
        digest = hashlib.sha256((a / dst).read_bytes()).hexdigest()
        assert digest == hashlib.sha256((s1 / src).read_bytes()).hexdigest()
        bridges.append({'generated_source': str((s1 / src).relative_to(out)),
                        'destination': str((a / dst).relative_to(out)), 'sha256': digest,
                        'origin': 'fresh S1 run; absent from source distribution'})
    (out / 'GENERATED_INPUT_PROVENANCE.json').write_text(json.dumps(bridges, indent=2))
    execute('02_extended_pipeline', [sys.executable, str(a / 'run_pipeline.py')], a)
    f = out / 'extended/editorial/frequency'
    execute('03_frequency', [sys.executable, str(f / 'frequency.py')], f)
    execute('04_frequency_R', r + [str(f / 'verify_plot.R')], f)
    execute('05_frequency_tests', [sys.executable, '-m', 'unittest', 'test_frequency', '-v'], f)
    execute('06_S2_S3_S4_figures', r + [str(out / 'extended/make_figures.R'), str(out / 'extended')], out)
    # Expected hashes are first read here, after ALL scientific computations.
    expected = json.loads((root / 'expected/sha256.json').read_text())
    comparisons = []
    for row in expected:
        target = out / row['path']
        content = target.read_bytes()
        if 'canonical_json_sha256' in row:
            content = json.dumps(json.loads(content), sort_keys=True, separators=(',', ':')).encode()
        actual = hashlib.sha256(content).hexdigest()
        want = row.get('sha256', row.get('canonical_json_sha256'))
        environment_sensitive = target.suffix == '.png' or target.name in ['R_sessionInfo.txt', 'R_VERIFIED.txt']
        comparisons.append(dict(row, actual_sha256=actual, byte_equal=actual == want,
                                environment_sensitive=environment_sensitive))
        if target.suffix == '.png':
            assert content[:8] == b'\x89PNG\r\n\x1a\n'
            assert all(x > 0 for x in struct.unpack('>II', content[16:24]))
        if actual != want and not environment_sensitive:
            raise AssertionError('Numerical result differs: ' + row['path'])
    (out / 'OUTPUT_COMPARISON.json').write_text(json.dumps(comparisons, indent=2))
    s1_receipt = json.loads((s1 / 'PIPELINE_VERIFICATION.json').read_text())
    rr = list(csv.DictReader((a / 'outputs/R_verification.csv').open()))
    assert s1_receipt['complete'] and s1_receipt['independent_R_partition_cases'] == 322
    assert len(rr) == 1102 and all(x['passed'] == 'TRUE' for x in rr)
    medoid = sum(x['medoid_checked'] == 'TRUE' for x in rr)
    assert medoid == 777
    after = {str(p.relative_to(source)): hashlib.sha256(p.read_bytes()).hexdigest()
             for p in sorted(source.rglob('*')) if p.is_file()}
    assert before == after
    result = {'complete': True, 'scope': 'fixed 91-score matrices and clinical extract; not RNA/GSVA/workbook extraction',
              'analysis_numeric_matches': sum(x['category'] == 'analysis_numeric' and x['byte_equal'] for x in comparisons),
              'analysis_file_count_note': '16 files: 15 numerical artifacts and R_sessionInfo.txt',
              'frequency_product_matches': sum(x['category'] == 'frequency_product' and x['byte_equal'] for x in comparisons),
              'figure_matches': sum(x['category'] == 'figure' and x['byte_equal'] for x in comparisons),
              'figures_generated': sum(x['category'] == 'figure' for x in comparisons),
              'S1_R_partition_cases': 322, 'extended_R_partition_cases': len(rr), 'extended_R_medoid_checks': medoid,
              'fresh_validation_bridge': len(bridges) == 3, 'source_unchanged': before == after,
              'historical_derived_inputs': False, 'S1_historical_summary_supplied': False,
              'environment_sensitive_differences': [x['path'] for x in comparisons if not x['byte_equal']],
              'warnings': 'Legacy ResourceWarnings retained in logs; algorithms unchanged. Rights clearance not asserted.'}
    (out / 'VERIFICATION.json').write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
