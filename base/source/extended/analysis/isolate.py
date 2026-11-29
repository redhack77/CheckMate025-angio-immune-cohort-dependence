"""Clean source-only rerun; sibling analysis directories not used as inputs."""
from pathlib import Path
import json,shutil,subprocess,sys,time,hashlib
P=Path(__file__).resolve().parent

def main():
 target=P/'isolated_execution'/'package'
 if target.exists():raise RuntimeError('Isolation target exists; preserve evidence and choose a clean directory before rerunning.')
 target.mkdir(parents=True)
 for folder in ['inputs','validation']:shutil.copytree(P/folder,target/folder)
 for f in [*P.glob('*.py'),P/'verify.R',P/'PROTOCOL.md']:shutil.copy2(f,target/f.name)
 assert not (target/'outputs').exists()
 before=[str(f.relative_to(target)) for f in sorted(target.rglob('*')) if f.is_file()]
 start=time.monotonic();proc=subprocess.run([sys.executable,'run_pipeline.py'],cwd=target,capture_output=True,text=True,timeout=600)
 (P/'logs/15_isolation_execution.log').write_text(proc.stdout+'\nSTDERR:\n'+proc.stderr)
 if proc.returncode:raise RuntimeError('Source-only isolated pipeline failed')
 expected=[f for f in sorted((P/'outputs').glob('*')) if f.is_file()]
 equal={f.name:hashlib.sha256(f.read_bytes()).hexdigest()==hashlib.sha256((target/'outputs'/f.name).read_bytes()).hexdigest() for f in expected}
 equal['RESULTS_SUMMARY.md']=(P/'RESULTS_SUMMARY.md').read_bytes()==(target/'RESULTS_SUMMARY.md').read_bytes()
 result={'complete':all(equal.values()),'exit_code':proc.returncode,'seconds':time.monotonic()-start,'source_only_initial_files':before,'historical_validation_files':'Checks only, never used as clustering inputs','compared_output_files':len(expected),'equal':equal,'isolated_execution_receipt':json.loads((target/'EXECUTION.json').read_text())}
 (P/'ISOLATED_VERIFICATION.json').write_text(json.dumps(result,indent=2))
 assert result['complete']
 print('SOURCE-ONLY ISOLATION PASS',len(expected),'output files',flush=True)
 return result
if __name__=='__main__':main()
