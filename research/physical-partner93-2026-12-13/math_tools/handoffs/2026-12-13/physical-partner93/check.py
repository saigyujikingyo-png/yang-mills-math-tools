"""Rerun #93, compare fixed integer bounds, then compare independent readings."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import json
import os
import subprocess
import sys


D=Path(__file__).resolve().parent
TASKS=('two','partners','birthday','delete','moment','plane','coarse')


def run(name):
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1",OPENBLAS_NUM_THREADS="1",
             OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    out=subprocess.run([sys.executable,'-B',name+'.py'],env=env,cwd=D,
                       check=True,capture_output=False,stdout=subprocess.PIPE,text=True)
    return json.loads(out.stdout)


def compare(o):
    assert o['coarse']['stationary']==432 and o['coarse']['frequency']==960
    assert o['partners']['small']==[42,30]
    assert o['plane']['support'][-1]['q']==64
    assert o['delete']['chains']==80
    assert o['delete']['cuts_asymmetric_rejected_changed_levels'][0]==1225
    assert o['moment']['tables']['count']==499
    assert o['birthday']['permutations']==184928
    assert sum(d['ratio_types'] for d in o['birthday']['q8'])==3550228
    us=10**12
    assert us==o['birthday']['SCALE']==o['two']['us']==o['partners']['units']['K_and_missing']
    prev={}
    for row in o['birthday']['q8']:
        assert row['time']%2==0
        b=str(row['time']//2)
        A=o['partners']['Q8'][b]
        C=o['two']['Q8'][b]
        assert A['K']==row['K']
        l,h=C['lambda']['ideal']
        assert h*row['K'][1]>=us**2>=l*row['K'][0]
        assert all(q['lambda_floor']<=100*h for q in A['cases'].values())
        Y=row['rates']['one_heat']['single']
        assert prev.get(b,0)<Y[0]
        prev[b]=Y[1]
        if 2*row['d']==row['time']:
            assert 2*Y[0]<=row['p'][1] and 2*Y[1]>=row['p'][0]
    print('Matched the four Wilson tables, three independent trace readings, and eleven arm lengths.')


def main():
    if not __debug__: raise RuntimeError('assertions must be enabled')
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=5)
    args=p.parse_args()
    data=json.loads((D/'results.json').read_text())
    assert set(data)==set(TASKS)
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        runs={t:ex.submit(run,t) for t in TASKS}
        for task in reversed(TASKS):
            assert runs[task].result()==data[task],task
            print('verified',task,flush=True)
    compare(data)


if __name__=='__main__': main()
