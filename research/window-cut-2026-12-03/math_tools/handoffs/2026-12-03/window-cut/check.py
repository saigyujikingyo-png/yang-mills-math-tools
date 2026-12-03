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
src = here.parent / 'moving-cut'
second = here.parent / 'quarter-plane'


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
    old=inputs
    inputs=json.loads((here/'inputs24.json').read_text())
    assert len(old)==135 and len(inputs)==167 and old.items()<=inputs.items()
    for f,h in inputs.items():
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h, f
    checked=[]
    for name in ('window','circle','swap','predict','even','half'):
        assert run(name+'.py')==(here/(name+'.json')).read_bytes(), name
        checked.append(name)
    for name,obj in [
        ('window',dict(d=[1]*80,length=40,x=2,lag=2)),
        ('predict',dict(D=[[2,1],[1,1]],C0=[[1,2],[2,4]],Ch=[[1,2],[2,4]],
                        J=[[1,0],[2,0]],X=[['1/2',0],[0,0]])),
        ('half',dict(D=10,U=7,C=[[9,9],[9,9]],J=[[9,6],[9,6]],a=[1,0]))]:
        line=sp.check_output([sys.executable,'-B',name+'.py','row'],env=env,cwd=here,
                             input=json.dumps(obj).encode())
        result=json.loads(line)
        if name=='window':
            assert result['direction_cap']=='4797/341440' and result['every_direction_excluded']
        elif name=='predict':
            assert result['fee'][0][0]=='1/4' and result['corrected'][0][0]=='1/2'
        else:
            assert result['score']=='9/10' and result['over_threshold']
    lean=0
    if args.lean:
        source=(here/'WindowCut.lean').read_text()
        names=re.findall(r'^theorem (\w+)',source,re.M)
        assert len(names)==len(set(names))==26
        source+='\n'+''.join('#print axioms WindowCut.'+n+'\n' for n in names)
        out=sp.run(['lean','-DwarningAsError=true','--stdin'],input=source,text=True,
                   capture_output=True,cwd=here,env=env)
        if out.returncode:
            raise ValueError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('WindowCut.'+n in out.stdout for n in names)
        lean=len(names)
    if args.upstream:
        logs=run('check.py','--full',*(['--lean'] if args.lean else []),cwd=src)
        newer=run('check.py','--full',*(['--lean'] if args.lean else []),cwd=second)
        if args.lean:
            assert b'15 Lean scalar' in logs and b'16 Lean scalar' in newer
    print(json.dumps(dict(inputs=len(inputs),checked=checked,lean=lean,upstream=args.upstream,
                          rows=3,new_chains=0,physical_wilson=False)))


if __name__=='__main__':
    main()
