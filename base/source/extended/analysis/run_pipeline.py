"""Run with Python + numpy/scipy; RSCRIPT_COMMAND_JSON optionally specifies wrapper."""
import json,os,sys,subprocess,time,datetime
from pathlib import Path
P=Path(__file__).resolve().parent

def main():
 logs=P/'logs';logs.mkdir(exist_ok=True)
 r=json.loads(os.environ.get('RSCRIPT_COMMAND_JSON','["Rscript"]'))
 steps=[];started=datetime.datetime.now().astimezone().isoformat()
 tasks=[('11_analysis',[sys.executable,'run.py']),('12_independent_R',r+['verify.R',str(P)]),('13_tests',[sys.executable,'-m','unittest','-v','test_core','test_q2','test_q3','test_q4','test_q5','test_export','test_r','test_report']),('14_report',[sys.executable,'report.py'])]
 for name,command in tasks:
  start=time.monotonic();proc=subprocess.run(command,cwd=P,capture_output=True,text=True,timeout=600)
  (logs/(name+'.log')).write_text(proc.stdout+'\nSTDERR:\n'+proc.stderr)
  steps.append({'name':name,'command':command,'exit_code':proc.returncode,'seconds':time.monotonic()-start})
  (logs/'pipeline_steps.json').write_text(json.dumps(steps,indent=2))
  if proc.returncode:raise RuntimeError(f'{name} failed; see logs/{name}.log')
  print(name,'PASS',flush=True)
 result={'complete':True,'started':started,'finished':datetime.datetime.now().astimezone().isoformat(),'steps':steps}
 (P/'EXECUTION.json').write_text(json.dumps(result,indent=2))
 return result
if __name__=='__main__':main()
