"""Short-wave identifiability checks. No new Wilson draws."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
import json
import numpy as np

from .shear_refresh_blind import compare

BASE = Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-03/physical-remainder"


def retain(t, s=4):
    h = t**s
    # Potts channel. Verify the two-endpoint variance by summing its posterior.
    result = 1-h*h*(2+h)**2/(3*(1+2*h*h))-Q(2,3)*h*h*(1-h)/(1+h)
    def row(i,j):
        return h*(i==j)+(1-h)/3
    seen = Q(0)
    for i,j in product(range(3),repeat=2):
        w = [row(i,a)*row(j,a)/3 for a in range(3)]
        seen += (w[0]-w[1])**2/sum(w)
    assert result == 1-Q(3,2)*seen
    return result


def contrast(nodes, tube):
    # Fix the last coefficient to +1 and eliminate the other coordinates.
    rows = [[t**j*(retain(t) if b else 1) for t in nodes]
            for b in range(1+int(tube)) for j in (2,4,6)]
    mat = [r[:] for r in rows]
    assert len(nodes)==len(rows)+1
    for i,r in enumerate(mat):
        assert r[i]
        mat[i] = [x/r[i] for x in r]
        for k,v in enumerate(mat):
            if i!=k:
                mat[k]=[x-v[i]*y for x,y in zip(v,mat[i])]
    coeff = [-r[-1] for r in mat]+[Q(1)]
    assert all(sum(a*b for a,b in zip(row,coeff))==0 for row in rows)
    assert all(coeff) and sum(t>0 for t in coeff)==(len(nodes)+1)//2
    return coeff


def slope(x):
    return (2+x)*(1-x)**2/(2*x*x*(2-x*x))


def floor_N(W0,W2,W4):
    return (W4/W2)**6*(W4-W2*W2/W0) if W2 else Q(0)


def certified_k(L,cap,intervals):
    w = Q(intervals["W0"]["lo"])-Q(1,10**12)
    high = Q(intervals["W2"]["hi"])+Q(1,10**12)
    b = cap**2
    assert b*b<Q(3,5) and 0<high<b*w
    upper = high*b**3*(1-b*b)/(w-high*b*(2-b*b))
    h = lambda x:x**4/(1-x*x)
    q = lambda x:x*x/(1+x)
    left,right = Q(0),b
    for _ in range(64):
        mid = (left+right)/2
        if h(mid)<upper:
            left = mid
        else:
            right = mid
    k = Q(".70586") if L==4 else Q("1.66570")
    assert h(left)<=upper<=h(right)<h(b)
    assert (q(b)-q(right))/(h(b)-h(right))>k>slope(b)
    # Independent viability check, only in the 0<=D<=A relaxation.
    p = Q(1,1000)
    scale = Q(56,1000)
    B = scale*p*b**3*(1-b)
    low = floor_N(scale,scale*p*b,scale*p*b*b)
    assert 7*k*k*low>B
    return k


def run(L, tube, frames, intervals):
    if L==4:
        w,r,c,save,slow,threshold,cap = map(Q,(".056336",".007496","20.02474","13.70227",".76",".583473007",".803728741"))
        period = 8
    else:
        w,r,c,save,slow,threshold,cap = map(Q,(".056290",".008219","19.99680","13.55744",".68",".675653956",".698840310"))
        period = 6
    k = 6 if tube else 3
    top = Q(1,20) if tube else Q(23,50)
    nodes = [top*i/k for i in range(1,k+1)]+[slow]
    coef = contrast(nodes,tube)
    fast = Q(".015")
    ts = [fast]+nodes
    mass = [w*Q(17,20)]+[w*Q(3,20)*abs(x)/sum(map(abs,coef)) for x in coef]
    assert all(0<t<cap for t in ts) and sum(mass)==w
    # Extra Potts variables carry the orthogonal score and an unused padding column.
    pts = ts+[Q(".03"),Q(".02")]
    def heat(j):
        return (1+Q(".01")**j)*prod(1+2*t**j for t in pts)
    purity = heat(2*period)/heat(period)**2
    assert purity>threshold
    base = Q(".2402907280")
    score_var = base*(c+save)
    assert 0<r*r/(fast**2*mass[0])<score_var
    rates = [1/(c/score_var+x) for x in (-Q(1,25),Q(1,25))]
    hit = sum(rates)/2
    assert score_var*sum(1/x for x in rates)/2==c and score_var/base-c==save
    # This coordinatewise inequality tensorizes for every subset and either rate.
    assert all(base<p<=1-t*t for t in pts for p in rates)
    W = [sum(a*t**i for t,a in zip(ts,mass)) for i in range(23)]
    vals = W[::2]+[r*fast**i for i in (0,4,8)]+[c,save]
    for name,x in zip([f"W{2*i}" for i in range(12)]+["r1","r5","r9","cost","saving"],vals):
        row = intervals[name]
        if "lo" in row: assert x>Q(row["lo"]), name
        if "hi" in row: assert x<Q(row["hi"]), name
    u = (W[8]-W[12])/(W[0]-2*W[4]+W[8])
    z = [t**8-u*(1-t**4) for t in ts]
    f = [t*y for t,y in zip(ts,z)]
    g = [t**3 for t in ts]
    N = sum(m*y*y for m,y in zip(mass,z))
    assert N==W[16]-u*(W[8]-W[12])>0
    assert 0<floor_N(W[0],W[2],W[4])<=N
    def A(y,v):
        return sum(m*a*b*(1-t*t) for m,t,a,b in zip(mass,ts,y,v))
    cross = A(f,g)
    assert cross==W[12]-W[14]-u*(W[4]-W[6]-W[8]+W[10])
    constant = certified_k(L,cap,intervals)
    assert cross>=constant*N
    rem = sum(m*y*y*(1-t*t)**2 for m,t,y in zip(mass,ts,z))/N
    sets = [[0]+[i for i,d in enumerate(coef,1) if sign*d>0] for sign in (-1,1)]
    def D(indices,y,v,finite=False):
        return hit*sum(mass[i]*y[i]*v[i]*(retain(ts[i]) if finite else 1) for i in indices)
    waves = [[t**j for t in ts] for j in (1,3)]
    for finite in range(1+int(tube)):
        for h,j in product(waves,repeat=2):
            assert D(sets[0],h,j,finite)==D(sets[1],h,j,finite)
    losses = [2*D(I,f,f)/N for I in sets]
    assert 0<losses[0]<Q(1,50)<Q(1,4)<losses[1]
    assert all(D(I,f,f)<=A(f,f) for I in sets)
    assert (rem+losses[0]<Q(1,4))==(L==4)
    assert D(sets[0],f,g)!=D(sets[1],f,g)
    assert (D(sets[0],g,g,True)==D(sets[1],g,g,True))==tube
    for I in sets:
        assert 56*constant**2*(D(I,f,f)-N/8)>=7*constant**2*N-8*A(g,g)+7*D(I,g,g)
    joint = 7*constant**2*N-8*A(g,g)+7*D(sets[0],g,g)
    assert joint<0
    return dict(side=L, same_four_step=bool(tube), states=2*3**len(pts),
                purity=float(purity), N=float(N), remainder=float(rem),
                two_D_over_N=list(map(float,losses)), signed_D_fg_over_N=[float(D(I,f,g)/N) for I in sets],
                angle_squared=float(cross**2/(A(f,f)*A(g,g))), guaranteed_cross_per_N=str(constant),
                homogeneous_test=float(joint), short_cost=float(A(g,g)),
                D_P3v=float(D(sets[0],g,g)), retrospective=compare(frames,vals))


def main():
    raw = (BASE/"physical.npz").read_bytes()
    data = json.loads((BASE/"results.json").read_text())
    assert sha256(raw).hexdigest()==data["sha256"]
    with np.load(BASE/"physical.npz",allow_pickle=False) as archive:
        frames=archive["frames"]
    assert frames.shape==(2,36,64,2,17)
    rows = [run(L,f,fr,data["boxes"][str(L)]["rows"]) for L,fr in zip((4,6),frames) for f in (False,True)]
    print(json.dumps(rows,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
