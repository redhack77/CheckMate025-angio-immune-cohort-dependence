"""Rebuild the internal bridge from the two original public sources.
Check pinned input/output hashes; no patient data printed or saved by default.
No downloads, production changes or survival analysis.
"""
import argparse
import csv
import hashlib
import io
import subprocess
from pathlib import Path
from xlsx_stream import Book

EXPR = '615d55b5c42caa2e010af3532b07b388d833ff040e00b92a13b483858f5f6398'
XLSX = 'a1f8683676d416b255291dcaa007aa0fa48c736c23e6a7a566664ba528bf205b'
BRIDGE = 'ee2df8816b424d28a5dfc71f75a9cc3fae4f17bf5818f0ab32a9061178a97a83'
FIELDS = ('SUBJID', 'Cohort', 'Arm', 'RNA_ID', 'PFS', 'PFS_CNSR', 'OS', 'OS_CNSR')

def pinned(path, expected):
    got = hashlib.sha256(path.read_bytes()).hexdigest()
    if got != expected:
        raise ValueError(f'Input differs from pinned release: {path.name} SHA256={got}')

def rebuild_bridge(braun_workbook, braun_scores, rcommand):
    pinned(braun_workbook, XLSX)
    pinned(braun_scores, EXPR)
    with braun_scores.open() as f:
        keys = next(csv.reader(f, delimiter='\t'))[1:]
    keyset = set(keys)
    assert len(keyset) == len(keys) == 311
    rows = Book(braun_workbook).rows('S1_Clinical_and_Immune_Data')
    next(rows)
    number, hdr = next(rows)
    assert number == 2
    positions = {k: [idx for idx, v in hdr.items() if v == k] for k in FIELDS}
    assert all(len(x) == 1 for x in positions.values())
    recs = [tuple(row.get(positions[k][0], '') for k in FIELDS) for _, row in rows
            if row.get(positions['RNA_ID'][0], '') not in ('', 'NA')]
    original = [r[3] for r in recs]
    assert all('\n' not in x and '\r' not in x for x in original)
    statement = 'x<-readLines(file("stdin"),warn=FALSE);writeLines(make.names(x,unique=FALSE))'
    rn = subprocess.run(rcommand + ['--vanilla', '-e', statement],
                        input='\n'.join(original)+'\n', capture_output=True,
                        text=True, check=True).stdout.splitlines()
    assert len(rn) == len(original)
    keep = [(name, row) for name, row in zip(rn, recs) if name in keyset]
    assert len(keep) == 311 and {name for name, row in keep} == keyset
    out = io.StringIO(newline='')
    writer = csv.writer(out, lineterminator='\r\n')
    writer.writerow(FIELDS)
    writer.writerows(row for name, row in keep)
    got = hashlib.sha256(out.getvalue().encode('utf-8')).hexdigest()
    if got != BRIDGE:
        raise ValueError(f'Rebuilt 311 rows but serialized bytes differ: SHA256={got}')
    n_exact = sum(name == row[3] for name, row in keep)
    return out.getvalue().encode('utf-8'), n_exact

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('braun_workbook', type=Path)
    p.add_argument('braun_scores', type=Path)
    p.add_argument('--rscript', default='Rscript')
    a = p.parse_args()
    bridge, exact = rebuild_bridge(a.braun_workbook, a.braun_scores, [a.rscript])
    got = hashlib.sha256(bridge).hexdigest()
    print('Two pinned public source files verified.')
    print(f'Rows: 311; exact archive IDs: {exact}; native-R transformed: {311-exact}')
    print(f'Bridge bytes reproduced identically; SHA256={got}. No row data written.')

if __name__ == '__main__':
    main()
