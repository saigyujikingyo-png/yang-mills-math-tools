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
src = here.parent / 'return-current'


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
    assert len(inputs)==113
    for f,h in inputs.items():
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h, f
    checked=[]
    for name in ('bounds','geometry','gram','band','noise','physical'):
        assert run(name+'.py')==(here/(name+'.json')).read_bytes(), name
        checked.append(name)
    for name,obj in [
        ('gram',dict(H=[[1]],L=[['15/16']],ID=[['15/4']],A=[['3/2']],B=[['3/4']],C=[[3]],
                     R=[[['3/4']],[['3/8']],[['3/16']]],a=[1])),
        ('band',dict(moments=[1,'1/2','1/3','1/4','1/5','1/6'],m=1,pitch=[2,2,2],edges=7))]:
        line=sp.check_output([sys.executable,'-B',name+'.py','row'],env=env,cwd=here,
                             input=json.dumps(obj).encode())
        result=json.loads(line)
        if name=='gram':
            assert result['normalized']['D']=='3/16' and result['relative_to_loss']['joint']=='1/4'
        else:
            assert result['W']=='1/12' and result['eta_m']=='3/4' and result['D_m']=='1/20'
    lean=0
    if args.lean:
        source=(here/'CurrentBand.lean').read_text()
        names=re.findall(r'^theorem (\w+)',source,re.M)
        assert len(names)==len(set(names))==28
        source+='\n'+''.join('#print axioms CurrentBand.'+n+'\n' for n in names)
        out=sp.run(['lean','-DwarningAsError=true','--stdin'],input=source,text=True,
                   capture_output=True,cwd=here,env=env)
        if out.returncode:
            raise ValueError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('CurrentBand.'+n in out.stdout for n in names)
        lean=len(names)
    if args.upstream:
        logs=run('check.py','--full',*(['--lean'] if args.lean else []),cwd=src)
        if args.lean:
            assert b'13 Lean scalar' in logs
    print(json.dumps(dict(inputs=len(inputs),checked=checked,lean=lean,upstream=args.upstream,
                          rows=2,new_chains=0,physical_wilson=False)))


if __name__=='__main__':
    main()
