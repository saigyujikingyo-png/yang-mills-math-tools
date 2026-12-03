"""One-period upper certificates. Population inputs only. No statistical inference."""
import argparse
import json
from fractions import Fraction as F
from math import isqrt, sqrt
from pathlib import Path
import importlib.util
def rat(x):
    if isinstance(x,(float,bool)):raise ValueError('exact fractions required')
    y=F(x)
    if y<0:raise ValueError('negative bound')
    return y
def top(x,digits=24):
    """Upper square root with denominator 10**digits."""
    y=rat(x)
    den=10**digits
    a=isqrt(y.numerator*den**2//y.denominator)
    return F(a+int(a*a*y.denominator<y.numerator*den**2),den)
def count(n):
    if type(n)!=int or n<0:raise ValueError('invalid rank')
    return n
def posterior(trial,detail=False):
    """Deduct certified grouped products from a certified trace upper."""
    up=rat(trial['U'])
    if up>1:raise ValueError('use U capped by 1')
    z={k:trial[k] for k in ['M','Q','low','high','h']}
    z['trials']=[[0,str(up)]]
    z['tails']=[]
    for k,c in trial['grouped_lower']:
        k=count(k)
        if not k or rat(c)>up:raise ValueError('inconsistent grouped bounds')
        z['trials'].append([k,str(up-rat(c))])
    for k,l in trial['same_lower_h1']:
        k=count(k)
        if not k or rat(l)>1:raise ValueError('inconsistent tails')
        z['tails'].append([k,str(1-rat(l))])
    spec=importlib.util.spec_from_file_location('rank_budget',Path(__file__).resolve().parent.parent/'rank-shift'/'budget.py')
    core=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(core)
    return dict(input_for_rank_shift=z,upper=core.budget(z,detail))
def output(trial,detail=False):
    """Upper endpoint of OUTPUT (1), CELLS (5)-(7). Trial errors are norms."""
    Q,theta,K,f,ef,eg,n0=map(lambda k:rat(trial[k]),
        ['Q','theta','K','F_table_norm','error_F','error_G','table_small_tail_norm'])
    if Q<1 or theta<=0:raise ValueError('bad shift or cap')
    area=F(0)
    details=[]
    lo=rat(trial['low'])
    if lo<=0:raise ValueError('positive first scale required')
    left=(n0+ef+f*eg*top(1/lo))**2
    for hi,trials in trial['steps']:
        hi=rat(hi)
        if hi<=lo:raise ValueError('unordered thresholds')
        e=ef*top(1/lo)/2+(1+top(Q)/2)*f*eg/lo
        choices=[((f+ef)**2/(4*lo),-1)]
        for k,t in trials:
            choices.append((theta*count(k)+(rat(t)+e)**2,k))
        z,k=min(choices)
        area+=(hi-lo)*z
        if detail:details.append([str(lo),str(hi),k,str(z)])
        lo=hi
    right=(f+ef)**2/(1+lo)
    cap=left+area+right
    return dict(small=str(left),large=str(right),middle=str(area),phi=str(cap),
                band=str(min((f+ef)**2,3*cap+K/(4*theta))),schedule=details)

def endpoint(t):
    """ENDPOINT (12)-(15). Q must be an upper bound for exp(P E)."""
    Q,theta,K,R,d,factor,phi,A,eo,eg=map(lambda k:rat(t[k]),
         ['Q','theta','K','R','two_tau_over_P','shift_factor','phi_table','word_bound','word_error','root_error'])
    if Q<1 or theta==0 or R<=1 or d>=1 or factor<1:
        raise ValueError('inconsistent endpoint parameters')
    if factor<R and factor**d.denominator<R**d.numerator:raise ValueError('insufficient shift factor')
    c=(R**3-1)/(3*(1+R)**3)
    err=eo+top(F(4,3))*(top(Q)+1)*A*eg
    cap=(top(phi)+err)**2
    return dict(c_R=str(c),root_cost=str(err),phi=str(cap),
                nonnegative_band=str((factor*cap+K/(12*theta))/c))

def root(draw,limit=None):
    """A fresh call to draw returns one independently regenerated sign at a shared root.
    A positive finite limit truncates the wait after the first success. This lowers the mean.
    """
    if limit is not None:count(limit)
    if draw()==draw():return 0.,2
    n=0
    g=1.
    while limit is None or n<limit:
        n+=1
        if draw()!=draw():return sqrt(2)*g,2*(n+1)
        g*=1+1/(2*n)
    return 0.,2*(n+1)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['posterior','output','endpoint'])
    p.add_argument('json',type=Path)
    p.add_argument('--detail',action='store_true')
    a=p.parse_args()
    obj=json.loads(a.json.read_text())
    ans=(endpoint(obj[a.mode]) if a.mode=='endpoint' else
         dict(posterior=posterior,output=output)[a.mode](obj[a.mode],a.detail))
    print(json.dumps(ans,indent=2))
