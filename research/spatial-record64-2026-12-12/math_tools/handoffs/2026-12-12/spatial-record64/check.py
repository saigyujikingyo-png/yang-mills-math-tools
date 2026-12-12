"""Offline reproduction. All primary comparisons precede decimal rendering."""
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal
from hashlib import sha256
import io
from contextlib import redirect_stdout
import json
import math
import os
import sys

assert __debug__
assert sys.version_info >= (3,10)
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'

from record import certify, envelope
import uniform
import su2
import rotations
import control
import quadrature
import fieldcheck
import frozen
import ward

HERE=Path(__file__).resolve().parent


def tables():
    tests=[
        (4,140,'.94345',None,'.03786',399),
        (4,240,'.9438497',None,'.15407',699),
        (6,208,'.94012',None,'.02112',594),
        (8,240,'.93795','.03205','.02019',678),
        (12,512,'.93724','.03243','.01082',1476)]
    out=[]
    for L,N,p,c,b,steps in tests:
        res=certify(L,N,p,c)
        assert Decimal(res["mass_times_seed_lower"])>Decimal(b)
        assert res['paid']==steps and res['spatial_steps']==3*(N-L)
        assert res['min_log_Holder_margin_gt']=='1e-10'
        assert res['min_axis_margin_gt']=='1e-14'
        assert Decimal(res['minimum_rate_before_tail'])*L>Decimal(b)
        out.append(res)
    for n in range(2,20000):
        L=(5*n+2)//3
        assert 5*n<=3*L<=6*n and envelope(L,4)==n
        assert Q(L*n**3,(L-n)**4)<=Q(135,16)
    assert Q('.15407')/4>Q('.0385')
    return out


def do():
    rec={}
    rec['boxes']=tables()
    print("Integer boxes, five tests,",sum(x['spatial_steps'] for x in rec['boxes']),"axial comparisons",flush=True)
    rec['uniform']=uniform.uniform()
    low,high=(rec['uniform']['proof'][k] for k in ['before','after'])
    assert low['cells']==1025 and high['cells']==4175
    assert Decimal(low['comparison_slack'])>Decimal(".00165")
    assert Decimal(high['comparison_slack'])>Decimal(".00105")
    assert Decimal(high['min_Holder_slack'])>Decimal(".0000869")
    print("Uniform over all initial lengths >= 1000000",flush=True)
    old=su2.p
    try:
        old.SHIFT=Q(5,4)
        with redirect_stdout(io.StringIO()):
            old.geometry()
            _,prev=old.estimate()
        assert prev>Q(".94924896")
    finally:
        old.SHIFT=Q(13,10)
    rec['wilson']=su2.verify()
    assert rec['wilson']['compact_1000']==[100,235,371,490,593,681,757,824,883,936,984,1029]
    assert [a['nvert'] for a in rec['wilson']['intervals']]==[22,22]
    print("Wilson SU2 through 659/1000, 12 general group bounds",flush=True)
    rec['cubature']=quadrature.verify()
    rec['rotation']=rotations.verify()
    rec['sequential']=control.report()
    rec['frozen_column']=frozen.check()
    w=ward.raw()
    rec['ward']=dict(lower=ward.arithmetic(),match=w["match"],inputs=w["inputs"],vertices=w["vertices"])
    assert w["match"]==1718
    print("Haar Ward pointwise checks",w,flush=True)
    print("Six-staple, two-table and single-root readouts",flush=True)
    oldfields=fieldcheck.check()
    print("Original field diagnostics",oldfields,flush=True)
    rec['fields']={k:oldfields[k] for k in ('source','label_sha256','links','colors')}
    assert rec['fields']['label_sha256']=='4b3f927045ce573d6612f81c089753d82ef1c75984dae575e3855ea59958ae23'
    return rec


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    out=do()
    if sys.argv[1:]==['--render']:
        print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
    elif sys.argv[1:]:
        raise SystemExit("Usage: python3 -B check.py [--render]")
    else:
        pin=HERE/'verified.json'
        expected=json.loads(pin.read_text())
        assert expected==out, [k for k in out if expected.get(k)!=out[k]]
        print('Verified',sha256(pin.read_bytes()).hexdigest())
