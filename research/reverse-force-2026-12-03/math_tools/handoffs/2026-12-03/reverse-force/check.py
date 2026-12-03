"""Check fixed inputs and four deterministic reports, optionally 18 Lean scalars."""
import sys,os,json,re,subprocess as sp,argparse,math
from pathlib import Path
from hashlib import sha256

p=Path(__file__).resolve().parent
root=p.parents[3]
def compare(x,y):
    if type(x) is float and type(y) is float:
        assert math.isclose(x,y,abs_tol=1.1e-10,rel_tol=1e-11),(x,y)
    elif type(x) is dict:
        assert x.keys()==y.keys()
        for k in x:compare(x[k],y[k])
    elif type(x) is list:
        assert len(x)==len(y)
        for a,b in zip(x,y):compare(a,b)
    else:assert x==y,(x,y)

def main():
    if not __debug__:raise ValueError('Do not disable assertions')
    parser=argparse.ArgumentParser()
    parser.add_argument('--lean',action='store_true')
    args=parser.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    pins=json.loads((p/'inputs.json').read_text())
    assert len(pins)==10
    for f,h in pins.items():
        assert sha256((root/f).read_bytes()).hexdigest()==h,f
    checked=[]
    for n in ['constants','audit','prefix','wilson']:
        report=sp.check_output([sys.executable,'-B',str(p/(n+'.py'))],env=env,cwd=root)
        stored=(p/(n+'.json')).read_bytes()
        if n=='wilson': compare(json.loads(report),json.loads(stored))
        else:assert report==stored,n
        checked.append(n)
    lean=0
    if args.lean:
        code=(p/'ReverseForce.lean').read_text()
        ids=re.findall(r'^theorem (\w+)',code,re.M)
        assert len(ids)==len(set(ids))==18
        code+='\n'+''.join('#print axioms ReverseForce.'+i+'\n' for i in ids)
        result=sp.run(['lean','-DwarningAsError=true','--stdin'],input=code,text=True,capture_output=True,cwd=p)
        if result.returncode:raise ValueError(result.stdout+result.stderr)
        assert 'sorryAx' not in result.stdout and all('ReverseForce.'+i in result.stdout for i in ids)
        lean=len(ids)
    print(json.dumps(dict(inputs=len(pins),checked=checked,lean=lean,new_chains=0,physical_bound=False)))
if __name__=='__main__':main()
