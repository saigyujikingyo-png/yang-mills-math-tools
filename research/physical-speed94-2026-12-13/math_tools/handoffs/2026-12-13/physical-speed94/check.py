"""Recompute the finite tests. Keep the statistical calibration separate from proofs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys


D=Path(__file__).resolve().parent
TASKS='circle contact fixed geometry legacy quarters speed steps triple walsh'.split()


def run(name):
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1",OPENBLAS_NUM_THREADS="1",
             OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    return json.loads(subprocess.check_output([sys.executable,'-B',name+'.py'],
                                             env=env,cwd=D,text=True))


def compare(data):
    assert data['contact']['exact_resolvents']==105
    assert data['contact']['renyi_checks']==176
    assert data['steps']['sum_cases']==306 and data['steps']['band_joint']==858
    assert data['speed']['weight_paths']['ordered']==1244160
    assert data['walsh']['parseval']==388 and data['geometry']['cluster']['cases']==12179
    assert data['circle']['equalities_and_inequalities']==1134
    assert data['triple']['tilts']==1295 and data['quarters']['scalar']==9801
    assert data['quarters']['bands']==572
    q=data['quarters']['full']
    anchor=data['fixed']['anchor_e12']
    # Same conditional transfer read three ways. Scalar integral and a complete set of width splits.
    for i in (0,1):
        assert q[1+4*i][1:3]==[2,4]
        assert abs(q[1+4*i][3][0]-anchor[1+3*i][0])<=1
    for n,l,h,lo,hi,rows in data['triple']['verified_full']:
        assert 0<lo<=hi<=lo+2 and len(rows)==5
    assert data['fixed']['posteriors']==50
    assert data['legacy']['prefix_265']['work_95']==164472870
    assert sum(t['cycles'] for t in data['legacy']['old'])==3072
    print("All independent cross-checks passed. No uniform Wilson estimate claimed.")


def main():
    if not __debug__:raise RuntimeError('assertions must be enabled')
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=4)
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
