"""Rerun the five proof checks. Does not count as an ETD event."""
from pathlib import Path
import subprocess,os,json,hashlib,sys
P=Path(__file__).resolve().parent;env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
results=[]
for k in range(1,6):
 name=f'check_tw{k}.py';out=subprocess.run([sys.executable,str(P/name)],cwd=P,env=env,capture_output=True,text=True,check=True)
 actual=json.loads(out.stdout);stored=json.loads((P/f'TW{k}-CHECKS.json').read_text())
 assert actual==stored
 results.append({'script':name,'exit_code':out.returncode,'matches_recorded_json':True,'script_sha256':hashlib.sha256((P/name).read_bytes()).hexdigest()})
(P/'REPLAY.json').write_text(json.dumps({'status':'PASS','new_etd_cycles':0,'checks':results},indent=2)+'\n')
print(json.dumps({'status':'PASS','replayed':len(results),'new_etd_cycles':0}))
