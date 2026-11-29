"""Rebuild the fixed-score renal audit from three locally supplied public source files."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from verify_clinical_bridge import BRIDGE, EXPR, XLSX, pinned, rebuild_bridge

JAVELIN = "d6a06c34f7f2304e8a7fd4b7a2501b78707a5419bbe516b9411eda65fb003d8f"
V3 = Path('source/s1/reproducibility/renal-classifier-portability-v3')
V4 = Path('source/s1/reproducibility/renal-portability-followup-v4')
BRAUN_REL = V3 / 'Enrichment-Angio-Immune-Clusters-Braun.txt'
JAVELIN_REL = V3 / 'Javelin-Renal-Enrichment-and-Cluster-Results.txt'
BRIDGE_REL = V4 / 'clinical_bridge_input.csv'

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('braun-workbook', 'braun-scores', 'javelin-scores', 'output'):
        parser.add_argument('--' + name, required=True, type=Path)
    a = parser.parse_args()
    out = a.output.resolve()
    root = Path(__file__).resolve().parent
    if out.exists() or out.is_relative_to(root):
        raise ValueError('Choose a new output directory outside the code package.')
    for path, digest in [(a.braun_workbook, XLSX), (a.braun_scores, EXPR), (a.javelin_scores, JAVELIN)]:
        pinned(path, digest)
    r = json.loads(os.environ.get('RSCRIPT_COMMAND_JSON','["Rscript"]'))
    if not isinstance(r,list) or not r or not all(isinstance(s,str) for s in r):
        raise ValueError("RSCRIPT_COMMAND_JSON must be a nonempty JSON command array")
    if not shutil.which(r[0]):
        raise ValueError("Rscript is not available")
    bridge, exact = rebuild_bridge(a.braun_workbook, a.braun_scores, r)
    assert hashlib.sha256(bridge).hexdigest() == BRIDGE
    print('Workbook reconstruction matched the pinned bridge hash (311 rows).', flush=True)
    with TemporaryDirectory(prefix='renal-fixed-score-') as td:
        stage = Path(td) / 'package'
        stage.mkdir(mode=0o700)
        for folder in ('source','expected'):
            shutil.copytree(root / folder, stage / folder)
        for file in ('SOURCE_MANIFEST.json','run_legacy_verified.py'):
            shutil.copyfile(root / file, stage / file)
        for file in (BRAUN_REL, JAVELIN_REL, BRIDGE_REL):
            if (stage / file).exists():
                raise ValueError('Source data unexpectedly bundled: ' + str(file))
        shutil.copyfile(a.braun_scores, stage / BRAUN_REL)
        shutil.copyfile(a.javelin_scores, stage / JAVELIN_REL)
        (stage / BRIDGE_REL).write_bytes(bridge)
        subprocess.run([sys.executable, str(stage / 'run_legacy_verified.py'), '--output', str(out)],
                       cwd=stage, check=True)
    receipt = {"braun_workbook_sha256": XLSX, "braun_fixed_scores_sha256": EXPR,
               "javelin_fixed_scores_sha256": JAVELIN, "bridge_sha256": BRIDGE,
               "bridge_rows":311,"identical_archive_keys":exact,"R_name_mapped":311-exact,
               "scope":"Full fixed-score audit with official-workbook bridge extraction; no raw sequencing/GSVA or survival fit.",
               "private_local_output":True}
    (out / 'OFFICIAL_SOURCE_VERIFICATION.json').write_text(json.dumps(receipt,indent=2)+'\n')

if __name__ == '__main__':
    main()
