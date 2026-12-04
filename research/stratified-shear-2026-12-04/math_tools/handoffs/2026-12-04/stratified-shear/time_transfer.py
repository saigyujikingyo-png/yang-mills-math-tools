"""Transport the paid low-order thermal rows before forming the three-source Gram."""
from fractions import Fraction as F
from importlib import util
from math import isqrt
from pathlib import Path
import numpy as np
from scipy.stats import f as fisher

HERE=Path(__file__).resolve().parent
DAY=HERE.parent
def module(path):
    spec=util.spec_from_file_location('rank39_original',path)
    val=util.module_from_spec(spec)
    spec.loader.exec_module(val)
    return val

def bound_sqrt(x,upper=False):
    precision=10**60
    assert x>=0
    return F(isqrt(x.numerator*precision**2//x.denominator)+int(upper),precision)

def tail(side,k):
    ell,r,z=(8,F('.420'),F('.898')) if side==4 else (6,F('.256'),F('.797'))
    assert k>=ell
    return r**(k//ell)*z**(k%ell)

def rank(side):
    raw=module(DAY/'physical39-measure/check.py')
    idx=(side-4)//2
    training=raw.old_tab(raw.get(DAY/'paired-prefix/source.npz')[idx])
    if side==4:
        dat=raw.old_tab(raw.get(DAY/'rest-pair/final.npz')[idx])
        k=F(int(np.ceil(np.sqrt(9*47/39*fisher.ppf(.975,9,39))*10**9)),10**9)
        layout=raw.layout_old()
    else:
        dat=raw.new_tab(raw.get(DAY/'physical39-measure/rank.npz'))
        k=raw.crit(len(dat),22)
        layout=raw.layout_new()
    def calc():
        v=raw.certificate(side,dat,layout,training,k)
        return v['three_time_gram_lower']
    gheat=calc()
    eps=24*side**3*(tail(side,285)+tail(side,288))
    raw.PAD+=eps
    return gheat,calc(),eps

def bridge(side,gv,s,delta):
    vol=side**3
    y=F('.803728741') if side==4 else F('.698840310')
    coeff=12*vol/gv
    risk=4*vol*sum(tail(side,288-2*i) for i in (1,2,3))/gv
    vac=1-4*y**(2*s)-4*coeff*tail(side,4*s)
    term=tail(side,2*(288-2*s))
    bad=term/delta**2+bound_sqrt(tail(side,4*s)*term,True)/delta
    safe=max(F(0),(1-delta)*(vac-coeff*bad))
    contrast=max(F(),bound_sqrt(safe)-2*bound_sqrt(risk,True))**2/(1+risk)
    return vac,contrast,risk

def run():
    results={}
    for L in (4,6):
        gh,gv,eps=rank(L)
        assert gh>gv>0
        assert gh>F('7.32569e-19' if L==4 else '9.40744e-19')
        delta=F(1,1000)
        half=next(s for s in range(4,144) if bridge(L,gv,s,delta)[0]>=F(1,4))
        v64,c64,rho=bridge(L,gv,64,delta)
        v128=bridge(L,gv,128,delta)[0]
        if L==4:
            assert gv>F('7.32392e-19') and v128>F('.9967593') and c64==0 and half==116
        else:
            assert gv>F('9.40744e-19') and v64>F('.9993775') and c64>F('.9960493') and half==57
        results[L]=dict(heat_gram=float(gh),vacuum_gram=float(gv),primitive_error=float(eps),
                        rem_relative=float(rho),quarter_half_width=half,
                        vac_64=float(v64),vac_128=float(v128),circle_64=float(c64),
                        circle_delta=float(delta))
    return results
if __name__=='__main__':
    for box,rec in run().items(): print(box,rec)
