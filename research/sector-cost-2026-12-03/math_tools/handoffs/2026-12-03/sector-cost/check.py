"""Read-only offline replay of the sector-cost card and pinned inputs."""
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
    assert len(originals)==225
    for f,h in originals.items():
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
    names=['scale','common','roots','torus','stencil','free']
    for n in names:
        assert run(n+'.py')==(here/(n+'.json')).read_bytes(),n
    I=[[1,0],[0,1]]
    joint=dict(A=I,C=[[1,1],[1,1]],U=[[1,0],[1,0]],R=[[1,1],[1,1]],
               E=[[1,1],[1,0]],J=[[2,1],[1,1]],p=[0,1])
    rows=[
        ('scale',joint,lambda r:r['hi']=='0' and r['free_table']=='1'),
        ('scale',dict(A=I,N=[[0,0],[0,'3/16']],E=[['1/2',0],[0,'1/8']],K=I),
         lambda r:r['attained'] and len(r['upper'])==2),
        ('stencil',dict(d=1,rows=[[[1]],[['1/4']],[['1/16']],[['1/64']]],eta='135/256'),
         lambda r:r['passes'] and r['upper']==[['135/256']]),
        ('stencil',dict(m=10,rows=[[[1,1],[1,1]]]+[[[0,0],[0,0]]]*10,eta='99/100'),
         lambda r:r['passes'])]
    for cmd,obj,verify in rows:
        assert verify(json.loads(run(cmd+'.py','row',data=json.dumps(obj).encode())))
    lean=0
    if args.lean:
        source=(here/'SectorCost.lean').read_text()
        thms=re.findall(r'^theorem (\w+)',source,re.M)
        assert len(thms)==len(set(thms))==32
        source+='\n'+''.join('#print axioms SectorCost.'+n+'\n' for n in thms)
        r=sp.run(['lean','-DwarningAsError=true','--stdin'],input=source,capture_output=True,
                 text=True,cwd=here,env=env)
        if r.returncode:
            raise ValueError(r.stdout+r.stderr)
        assert 'sorryAx' not in r.stdout and all('SectorCost.'+n in r.stdout for n in thms)
        lean=len(thms)
    if args.upstream:
        logs=run('check.py','--full',*(['--lean'] if args.lean else []),
                 cwd=here.parent/'radial-contrast')
        assert b'3300191264' in logs
        if args.lean:
            assert b'12 Lean scalar' in logs
    print(json.dumps(dict(inputs=len(originals),checked=names,lean=lean,rows=len(rows),
                          upstream=args.upstream,new_chains=0,physical_wilson=False)))


if __name__=='__main__':
    main()
