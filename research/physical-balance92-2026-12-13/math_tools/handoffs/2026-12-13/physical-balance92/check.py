"""Replay the integral, Wilson and finite occupation checks; the search is optional."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse
import json
import os
import subprocess
import sys


D=Path(__file__).resolve().parent
TASKS=('reset','return_circle','matrix_check','batch','moments','negative','occupation','rotor_coin','rotor')


def run(task):
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    p=subprocess.run([sys.executable,'-B',task+'.py'],cwd=D,env=env,check=True,
                     stdout=subprocess.PIPE, text=True)
    return json.loads(p.stdout)


def compare(out):
    us=10**12
    assert out['reset']['nonpositive']=='5/8' and out['reset']['conditional']==72
    assert out['negative']['poisson_tails']==1536
    assert out['moments']['recurrences']==96
    assert out['occupation']['return_variances']==255
    assert out['batch']['two_states']==['7/8','1/2']
    for row,osc in zip(out['return_circle']['outputs'],out['rotor']['outputs'],strict=True):
        b=str(row['b'])
        assert b==str(osc['b']) and row['K']==osc['K']
        assert row['classes']==7 and row['start_pairs']==143
        assert row['integrated']['64'][0]*1000>=999*row['integrated']['0'][1]
        prev=0
        for j in range(6):
            u,v=out['batch']['cases'][b]['lambda_u'][str(1<<j)]
            assert v*v*row['K'][0]<=us**3 and v>prev and u[0]<=u[1]
            prev=v
        assert 10**4*prev>9094*us
        assert 10**4*out['rotor_coin']['lower'][b]['4'][1]>8435*us
        for k in ['2','3']:
            m,m2=out['matrix_check'][k+'-'+b]
            assert row['K'][1]<m2['K_upper']<m['K_upper']
    print('Cross-checks passed for four Q8 transfer matrices and eight dual pairs.')


def main():
    if not __debug__:
        raise RuntimeError('disable Python optimization so the assertions run')
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=4)
    args=p.parse_args()
    expected=json.loads((D/'results.json').read_text())
    assert set(expected)==set(TASKS)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures={name:pool.submit(run,name) for name in TASKS}
        for name in TASKS[::-1]:
            assert futures[name].result()==expected[name],name
            print('exact replay',name,flush=True)
    compare(expected)
    print('Finite algebra and estimates only. No continuum gap certification.')


if __name__=='__main__':
    main()
