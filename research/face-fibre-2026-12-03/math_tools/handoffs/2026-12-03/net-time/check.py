"""Offline review and optional replay on archived Wilson seeds only."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess as sp
import sys
import tempfile

here=Path(__file__).resolve().parent
root=here.parents[3]


def main():
    if not __debug__:
        raise ValueError('assertions must be enabled')
    ap=argparse.ArgumentParser()
    for opt in ['lean','upstream','fixture','spot','replay']:
        ap.add_argument('--'+opt,action='store_true')
    ap.add_argument('--jobs',type=int,default=2)
    args=ap.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')

    def run(*argv,cwd=here):
        return sp.check_output([sys.executable,'-B',*argv],env=env,cwd=cwd)

    originals=json.loads((here/'inputs.json').read_text())
    assert len(originals)==285
    for f,h in originals.items():
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
    for name in ['selected','second']:
        for line in (here/(name+'.sha256')).read_text().splitlines():
            h,filename=line.split()
            assert hashlib.sha256((here/filename).read_bytes()).hexdigest()==h
    names=['net','second','combine','shell','audit','alternate']
    for n in names:
        assert run(n+'.py')==(here/(n+'.json')).read_bytes(),n
    lean=0
    if args.lean:
        source=(here/'NetTime.lean').read_text()
        thms=re.findall(r'^theorem (\w+)',source,re.M)
        assert len(thms)==len(set(thms))==26
        source+='\n'+''.join('#print axioms NetTime.'+n+'\n' for n in thms)
        r=sp.run(['lean','-DwarningAsError=true','--stdin'],input=source,capture_output=True,
                 text=True,cwd=here,env=env)
        if r.returncode:
            raise ValueError(r.stdout+r.stderr)
        assert 'sorryAx' not in r.stdout and all('NetTime.'+n in r.stdout for n in thms)
        lean=len(thms)
    if args.upstream:
        logs=run('check.py','--full',*(['--lean'] if args.lean else []),
                 cwd=here.parent/'sparse-time')
        assert b'20.91174246' in logs
        if args.lean:
            assert b'15 Lean scalar' in logs
        logs=run('seed29-calibrate.py',cwd=here.parent/'corner-team')
        assert logs.count(b'strict largest-root bounds')==4 and b'852672130661/' in logs
        assert json.loads(run('scalar/shear_pin_ratio.py',cwd=root))==json.loads(
            (here.parent/'bounded-arm/pins.json').read_text())
        # Check the old work statistic with the original pooled Bennett procedure.
        purity=run('-m','scalar.midpoint_purity_seam',cwd=root)
        assert json.loads(purity)==json.loads((root/'math_tools/frontier_2026/midpoint-purity-seam.json').read_text())
    fixture=None
    if args.fixture:
        fixture=run('fixture.py').decode().strip()
        assert '154-column complex replay' in fixture
    replayed=0
    if args.replay or args.spot:
        import collect
        import numpy as np
        with tempfile.TemporaryDirectory() as d:
            exe=collect.build(Path(d))
            for start,rows,old,stem in [(38000,24,'circle4.npz','circle'),(42000,40,'hold4.npz','hold'),
                                        (0,64,'../casimir-plane/box4.npz','box')]:
                n=rows if args.replay else 1
                r=collect.collect(exe,start,n,args.jobs,old)
                with np.load(here/(stem+'.npz'),allow_pickle=False) as z:
                    assert r.tobytes()==z['x'][:n].tobytes()
                replayed+=n
    print(json.dumps(dict(inputs=len(originals),checked=names,lean=lean,fixture=fixture,
                          replayed_chains=replayed,upstream=args.upstream,new_chains=0,physical_wilson=False)))


if __name__=='__main__':
    main()
