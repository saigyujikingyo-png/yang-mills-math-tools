"""Read-only offline replay of the ritz-frame card and pinned inputs."""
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
    assert len(originals)==246
    for f,h in originals.items():
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
    names=['determinants','budget','price','models','sandwich','frozen']
    for n in names:
        assert run(n+'.py')==(here/(n+'.json')).read_bytes(),n
    a=dict(A=[[1]],E=[[1]],K=[[[1]]],J=[[2]],b=1,loss=[['1/2']],eta='1/3')
    b=dict(a,m=1,J=[[[2]],[[1]],[['1/2']],[['1/4']]],K=[[[1]],[['1/2']],[['1/4']]],eta='1/2')
    duplicate=dict(A=[[1]],K=[[[1,1],[1,1]]],E=[[1],[1]],J=[[2,2],[2,2]],old=1)
    rows=[
        ('price','row',a,lambda r:r['paid'] and r['energy']==[['1/3']]),
        ('price','row',duplicate,lambda r:r['energy']==r['space']==[['0']]),
        ('sandwich','row',dict(b,m=0),lambda r:r['cost_hi']==[['2']] and r['cost_lo']==[['1']]),
        ('sandwich','row',b,lambda r:r['passes'] and r['trial_ceiling']==r['energy_paid']==[['1/2']]),
        ('frozen','train',b,lambda r:r['test']==[['1/2'],['0']]),
        ('frozen','score',dict(raw=b,design=dict(S=[[1]],mix=[[1]],test=[['1/2'],[0]],
                              eta='1/2',m=1,ratio2=1)),lambda r:r['margin']==[['0']])]
    for cmd,mode,obj,verify in rows:
        assert verify(json.loads(run(cmd+'.py',mode,data=json.dumps(obj).encode()))),cmd
    lean=0
    if args.lean:
        source=(here/'RitzFrame.lean').read_text()
        thms=re.findall(r'^theorem (\w+)',source,re.M)
        assert len(thms)==len(set(thms))==28
        source+='\n'+''.join('#print axioms RitzFrame.'+n+'\n' for n in thms)
        r=sp.run(['lean','-DwarningAsError=true','--stdin'],input=source,capture_output=True,
                 text=True,cwd=here,env=env)
        if r.returncode:
            raise ValueError(r.stdout+r.stderr)
        assert 'sorryAx' not in r.stdout and all('RitzFrame.'+n in r.stdout for n in thms)
        lean=len(thms)
    if args.upstream:
        assert b'162 exact determinant chains checked' in run('ritz.py',cwd=here.parent/'unfolded-cone')
        logs=run('check.py','--full',*(['--lean'] if args.lean else []),
                 cwd=here.parent/'unfolded-cone')
        assert b'5010428480286' in logs
        if args.lean:
            assert b'15 Lean scalar' in logs
    print(json.dumps(dict(inputs=len(originals),checked=names,lean=lean,rows=len(rows),
                          upstream=args.upstream,new_chains=0,physical_wilson=False)))


if __name__=='__main__':
    main()
