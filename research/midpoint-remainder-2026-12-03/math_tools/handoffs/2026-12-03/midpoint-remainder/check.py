"""Cold replay of the card. No credentials, network, or workspace writes."""
import os,sys,json,re,hashlib,subprocess
from pathlib import Path
root=Path(__file__).resolve().parent
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    names=['budget','posterior','arms','reflection','target','observed']
    for name in names:
        run=subprocess.check_output([sys.executable,'-B',str(root/(name+'.py'))],env=env)
        assert run==(root/(name+'.json')).read_bytes(),name
    cmd=[sys.executable,'-B',str(root/'target.py'),'--row','9','4/5','1/64']
    assert json.loads(subprocess.check_output(cmd,env=env))['required']=='52224/390625'
    bad=subprocess.run(cmd[:-2]+['1/100','1/64'],capture_output=True,env=env)
    assert bad.returncode!=0 and b'choose rho' in bad.stderr
    assert digest(root.parents[3]/'scalar/shear_midpoint_cells.md')=='dc7389a96619f1a23f0f4bae943f6a2a35f47338106d8b58becc6b07fcf03349'
    lean=0
    if '--lean' in sys.argv:
        s=(root/'Remainder.lean').read_text()
        theorems=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(theorems)==32
        s+='\n'+'\n'.join('#print axioms MidpointRemainder.'+x for x in theorems)+'\n'
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('MidpointRemainder.'+x in p.stdout for x in theorems)
        lean=len(theorems)
    print(json.dumps(dict(checked=names,lean=lean,inputs=3,links=2*32*768,production_chains=0)))
