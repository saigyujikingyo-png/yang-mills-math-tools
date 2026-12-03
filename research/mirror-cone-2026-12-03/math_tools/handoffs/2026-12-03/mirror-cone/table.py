"""Exact Laguerre brackets and independent high-precision generalized eigenvalues."""
from fractions import Fraction as Q
from math import gcd
import json,mpmath as mp
mp.mp.dps=115
def count(k,x):
    # leading principal minors of the Jacobi matrix minus x
    a,b=Q(1),Q(5,2)-x
    signs=[a,b]
    for i in range(1,k):
        a,b=b,(2*i+Q(5,2)-x)*b-i*(i+Q(3,2))*a
        signs.append(b)
    s=[x>0 for x in signs if x]
    return sum(i!=j for i,j in zip(s,s[1:]))
def bracket(k):
    H=10**10
    a,b=0,3*H
    while b-a>1:
        i=(a+b)//2
        if count(k,Q(i,H)):b=i
        else:a=i
    assert count(k,Q(a,H))==0 and count(k,Q(b,H))>0
    assert Q(a,H)<=Q(35,4*k+10)
    return a,b
def smallest(t):
    t=[mp.mpf(x.numerator)/x.denominator for x in t]
    def mat(y):
        return mp.matrix([[((a+b)/2)**(-y) for a in t] for b in t])
    S=mp.cholesky(mat(mp.mpf('2.5')))**-1
    G=S*(mp.mpf('2.5')*mat(mp.mpf('3.5')))*S.T
    return mp.eigsy((G+G.T)/2,eigvals_only=True)[0]
def main():
    roots={k:bracket(k) for k in [*range(1,17),24,32,48,64]}
    out=[]
    for k in range(1,10):
        lo,hi=(mp.mpf(x)/10**10 for x in roots[k])
        grid=[Q(i,max(1,k-1)) for i in range(k)]
        vals=[]
        for ts in [[1+t for t in grid],[1+t*t for t in grid],
                    [1+t/1000 for t in grid],[2-t/1000 for t in reversed(grid)]]:
            v=smallest(ts)
            assert v*float(max(ts))>=lo-1e-14 and v*float(min(ts))<=hi+1e-14
            vals.append(mp.nstr(v,12))
        out.append(vals)
    print(json.dumps(dict(root_denominator=10**10,sturm=roots,
          eigenvalues=out, tables=len(out)*4),indent=2))
if __name__=='__main__':main()
