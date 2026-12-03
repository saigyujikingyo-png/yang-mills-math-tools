"""Read-only replay for height-table. No network, no fresh chains."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess as sp
import sys

here=Path(__file__).resolve().parent
root=here.parents[3]


def main():
    if not __debug__:
        raise ValueError('assertions must be enabled')
    ap=argparse.ArgumentParser()
    ap.add_argument('--lean',action='store_true')
    ap.add_argument('--upstream',action='store_true')
    args=ap.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')

    def run(*argv,cwd=here,data=None):
        return sp.check_output([sys.executable,'-B',*argv],env=env,cwd=cwd,input=data)

    originals=json.loads((here/'inputs.json').read_text())
    assert len(originals)==207
    for f,h in originals.items():
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
    names=['short','price','circle','height','edge']
    for n in names:
        assert run(n+'.py')==(here/(n+'.json')).read_bytes(),n
    # Exercise rational interfaces for a height list, a singular physical pencil,
    # a measured cross block, and a complete two-axis table (one time).
    rows=[
        ('height',dict(r=['1/3','2/3',1],h=1),lambda r:r['sum_bound']=='1/3'),
        ('height',dict(A=[[2,2],[2,2]],B=[[1,1],[1,1]]),lambda r:r['min_loss'][0]=='1/2'),
        ('price',dict(K=[[1,1],[1,2]],old=1,u=['1/4','3/4'],W=1),lambda r:r['all_new']=='1/4'),
        ('price',dict(times=[0],p=[1],C=[[1,0,0],[0,0,0],[0,0,0]]),lambda r:r['raw_fraction']=='1')]
    for cmd,obj,check in rows:
        assert check(json.loads(run(cmd+'.py','row',data=json.dumps(obj).encode())))
    lean=0
    if args.lean:
        source=(here/'HeightTable.lean').read_text()
        thms=re.findall(r'^theorem (\w+)',source,re.M)
        assert len(thms)==len(set(thms))==26
        source+='\n'+''.join('#print axioms HeightTable.'+n+'\n' for n in thms)
        r=sp.run(['lean','-DwarningAsError=true','--stdin'],input=source,capture_output=True,
                 text=True,cwd=here,env=env)
        if r.returncode:
            raise ValueError(r.stdout+r.stderr)
        assert 'sorryAx' not in r.stdout and all('HeightTable.'+n in r.stdout for n in thms)
        lean=len(thms)
    if args.upstream:
        logs=run('check.py','--full',*(['--lean'] if args.lean else []),
                 cwd=here.parent/'diagonal-table')
        assert b'343 372 18 checks passed' in logs
        if args.lean:
            assert b'14 Lean scalar' in logs
    print(json.dumps(dict(inputs=len(originals),checked=names,lean=lean,rows=len(rows),
                          upstream=args.upstream,new_chains=0,physical_wilson=False)))


if __name__=='__main__':
    main()
