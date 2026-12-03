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
src = here.parent / 'boost-prefix'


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
    assert len(inputs)==185
    for f,h in inputs.items():
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h, f
    checked=[]
    for name in ('normal','geometry','time_rows','total','shell','trial'):
        assert run(name+'.py')==(here/(name+'.json')).read_bytes(), name
        checked.append(name)
    for name,obj,field,value in [
        ('time_rows',dict(mode='circle',c=[1,'386/513','324/513','296/513','288/513','296/513','324/513']),'share','1'),
        ('time_rows',dict(mode='vacuum',c=[1,'1/2','1/3','1/4','1/5','1/6']),'loss','1/6'),
        ('trial',dict(T=64,h=3,D=1,Dh='1/20',a=[1,1],J=['7/20','1/5'],
                    C=[['3/10','1/10'],['1/10','1/5']]),'ratio','2/5')]:
        line=sp.check_output([sys.executable,'-B',name+'.py','row'],env=env,cwd=here,
                             input=json.dumps(obj).encode())
        assert json.loads(line)[field]==value
    lean=0
    if args.lean:
        source=(here/'BoostTrial.lean').read_text()
        names=re.findall(r'^theorem (\w+)',source,re.M)
        assert len(names)==len(set(names))==26
        source+='\n'+''.join('#print axioms BoostTrial.'+n+'\n' for n in names)
        out=sp.run(['lean','-DwarningAsError=true','--stdin'],input=source,text=True,
                   capture_output=True,cwd=here,env=env)
        if out.returncode:
            raise ValueError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('BoostTrial.'+n in out.stdout for n in names)
        lean=len(names)
    if args.upstream:
        logs=run('check.py','--full',*(['--lean'] if args.lean else []),cwd=src)
        former=run('seed21-proof.py',cwd=here.parent/'corner-team')
        assert b'13 edges' in former
        if args.lean:
            assert b'14 Lean scalar' in logs
    print(json.dumps(dict(inputs=len(inputs),checked=checked,lean=lean,upstream=args.upstream,
                          rows=3,new_chains=0,physical_wilson=False)))


if __name__=='__main__':
    main()
