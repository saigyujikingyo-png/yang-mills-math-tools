"""Check the fixed circle experiment, the angular inequality and both rank witnesses."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import re
from statistics import mean,stdev
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import angular
import bounds
import measured
import rank
import transfer

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]

def calculate():
    with np.load(HERE/'frames.npz',allow_pickle=False) as archive:
        arr=archive['frames']
    results=measured.run()
    original=rank.extended
    original.WAVE=tuple(map(F,('1/256','-11/64','1')))
    original.run()
    for i,L in enumerate((4,6)):
        # Direct unrolling of each Q response before averaging a chain.
        xs=[mean(float(r[6])/256-11*float(r[7])/64+float(r[8]) for r in chain) for chain in arr[i]]
        check=results[str(L)]['primary']
        assert abs(mean(xs)-check['mean'])<1e-17 and abs(stdev(xs)/32**.5-check['se'])<1e-17
        lo,hi=check['interval']
        assert lo<0 and (hi< -1.819e-7 if L==4 else hi>0)
        assert results[str(L)]['full_three']['lower']<0
    return dict(experiment=results,spectral=angular.run(),character=bounds.run(),
                vacuum=transfer.run(),second_rank_witness=rank.run())

def compare(now,saved):
    if isinstance(now,dict):
        assert now.keys()==saved.keys()
        for k in now:compare(now[k],saved[k])
    elif isinstance(now,list):
        assert len(now)==len(saved)
        for k,j in zip(now,saved):compare(k,j)
    elif isinstance(now,(float,np.floating)):
        assert isclose(now,saved,rel_tol=5e-9,abs_tol=1e-290),(now,saved)
    else:assert now==saved

def lean():
    source=(HERE/'ConditionalShear.lean').read_text()
    names=re.findall(r'^theorem (\w+)',source,re.M)
    job=subprocess.run(['lean','-DwarningAsError=true','--stdin'],
            input=source+''.join('#print axioms ConditionalShear.'+s+'\n' for s in names),
            text=True,capture_output=True,cwd=ROOT/'math_tools/lean')
    assert job.returncode==0 and len(names)==12 and 'sorryAx' not in job.stdout,(job.stdout,job.stderr)
    print('12 Lean scalar proofs')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--full',action='store_true')
    p.add_argument('--lean',action='store_true')
    p.add_argument('--raw',action='store_true')
    p.add_argument('--jobs',type=int,default=6)
    args=p.parse_args()
    assert __debug__ and args.jobs>=1
    for line in (HERE/'inputs.sha256').read_text().splitlines():
        digest,path=line.split('  ',1)
        assert sha256((ROOT/path).read_bytes()).hexdigest()==digest,path
    r=calculate()
    if args.full:compare(r,json.loads((HERE/'report.json').read_text()))
    for side,g in r['experiment'].items():print(side,g['primary']['interval'],'held full gate',g['full_three']['lower'])
    print('single-wall vacuum',r['vacuum']['net_vacuum_relative'])
    print('rank alternative',r['second_rank_witness'])
    print('angular Bernstein and gapless',r['spectral'])
    if args.lean:lean()
    if args.raw:
        with TemporaryDirectory() as td:
            target=Path(td)/'new.npz'
            subprocess.run([sys.executable,'-B',str(HERE/'replay.py'),td,'--jobs',str(args.jobs),'--out',str(target)],
                           check=True,stdout=subprocess.DEVNULL)
            with np.load(target,allow_pickle=False) as rebuilt,np.load(HERE/'frames.npz',allow_pickle=False) as original:
                for k in original.files:np.testing.assert_array_equal(original[k],rebuilt[k])
        print('1536 fresh fields and 4 historical calibration frames agree element by element')
if __name__=='__main__':main()
