"""Read-only replay, fixed manifests, optional scalar Lean audit."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess as sp
import sys

here = Path(__file__).resolve().parent
root = here.parents[3]
src = here.parent / 'propagated-cut'


def main():
    if not __debug__:
        raise ValueError('Keep assertions enabled')
    ap = argparse.ArgumentParser()
    ap.add_argument('--lean', action='store_true')
    ap.add_argument('--upstream', action='store_true')
    args = ap.parse_args()
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')

    def run(*params, cwd=here):
        return sp.check_output([sys.executable, '-B', *params], env=env, cwd=cwd)

    inputs = json.loads((here / 'inputs.json').read_text())
    assert len(inputs)==96
    for f,h in inputs.items():
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h, f
    checked=[]
    for name in ('timeplan','window','controls','scan','prefix'):
        assert run(name+'.py')==(here/(name+'.json')).read_bytes(), name
        checked.append(name)
    for name,obj in [
        ('timeplan',dict(moments=['1','1/7','1/28','1/84','1/210','1/462','1/924'],n=2,betas=['2.299188'])),
        ('prefix',dict(n=10,u=['9/25'],moments={'0':'1','1':'2/5','9':['.067','.068'],'10':['.053','.054']}))]:
        line=sp.check_output([sys.executable,'-B',name+'.py','row'],env=env,cwd=here,
                             input=json.dumps(obj).encode())
        result=json.loads(line)
        if name=='timeplan':
            assert result['W']=='1/10164' and result['A']=='1/35'
        else:
            assert result['full_upper']=='747/25000' and result['prefix_lower']=='129/5000'
    lean=0
    if args.lean:
        source=(here/'TimePlan.lean').read_text()
        names=re.findall(r'^theorem (\w+)',source,re.M)
        assert len(names)==len(set(names))==24
        source+='\n'+''.join('#print axioms TimePlan.'+n+'\n' for n in names)
        out=sp.run(['lean','-DwarningAsError=true','--stdin'],input=source,text=True,
                   capture_output=True,cwd=here,env=env)
        if out.returncode:
            raise ValueError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('TimePlan.'+n in out.stdout for n in names)
        lean=len(names)
    if args.upstream:
        logs=run('check.py','--full',*(['--lean'] if args.lean else []),cwd=src)
        if args.lean:
            assert b'18 Lean scalar' in logs
    print(json.dumps(dict(inputs=len(inputs),checked=checked,lean=lean,upstream=args.upstream,
                          rows=2,new_chains=0,physical_wilson=False)))


if __name__=='__main__':
    main()
