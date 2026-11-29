"""Regenerate presentation TIFFs from private outputs of the source-only S1 runner."""
import argparse, hashlib, json, os, shutil, subprocess, sys, tempfile
from pathlib import Path

EXPECTED = {
  'labels025.csv':'e8edfd52d5644c4a56e879144daea2eba9984b7a8207d0ea77234c809fd2c883',
  'subsets.csv':'6cc148ba76a4952955299aa4c35673f582a8d65301c33c1de0094a1cf001a947',
}

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source-run', required=True,type=Path)
    p.add_argument('--output',required=True,type=Path)
    a = p.parse_args()
    root = Path(__file__).resolve().parent
    out = a.output.resolve()
    if out.exists() or out.is_relative_to(root):
        raise ValueError('Choose a new output directory outside the code package.')
    if not json.loads((a.source_run/'VERIFICATION.json').read_text())['complete']:
        raise ValueError('Complete the source-only pipeline first.')
    analysis = a.source_run/'s1/reproducibility/analysis'
    for name,sha in EXPECTED.items():
        if hashlib.sha256((analysis/name).read_bytes()).hexdigest()!=sha:
            raise ValueError('Unexpected input bytes: '+name)
    r=json.loads(os.environ.get('RSCRIPT_COMMAND_JSON','["Rscript"]'))
    if not isinstance(r,list) or not r or not all(isinstance(s,str) for s in r) or not shutil.which(r[0]):
        raise ValueError('No Rscript; set a valid RSCRIPT_COMMAND_JSON if needed.')
    with tempfile.TemporaryDirectory(prefix='renal-present-') as w:
        w=Path(w)
        (w/'inputs').mkdir(mode=0o700)
        for name in EXPECTED:
            shutil.copyfile(analysis/name,w/'inputs'/name)
        shutil.copyfile(root/'original_verify_and_plot.R',w/'original_verify_and_plot.R')
        out.mkdir(mode=0o700, parents=True)
        subprocess.run(r+[str(root/'render.R'),str(w),str(out/'render')],check=True)
        subprocess.run([sys.executable,str(root/'export_tiff.py'),str(out/'render'),str(out/'tiff')],check=True)
if __name__=='__main__':
    main()
