"""Compile block moment conditions on a common real word dictionary, without inversion."""
from collections import defaultdict
from math import comb
import argparse,json

def moment(n,k):
    if k<0 or k>=n:raise ValueError('k must be 0 through n-1')
    out={}
    for t in range(k//2+1):
        j=n-2-k+2*t
        out['J' if j==-1 else 'D'+str(j)]=comb(k,t)-(comb(k,t-1) if t else 0)
    return out

def block(n):
    if n<2:raise ValueError('need even N=2n>=4')
    def loc(k):
        a=defaultdict(int,moment(n,k+1))
        for name,c in moment(n,k).items():a[name]-=2*c
        return dict(a)
    def gram(m,f):return [[f(i+j) for j in range(m)] for i in range(m)]
    out=dict(layers=2*n,unshifted=gram((n+1)//2,lambda k:moment(n,k)),
             shifted_by_two=gram(n//2,loc))
    for key in ('unshifted','shifted_by_two'):
        A=out[key]
        for i,row in enumerate(A):
            for j,v in enumerate(row):
                assert v==A[j][i]
                if 'J' in v:assert v['J']==1 and i==j==len(A)-1
    return out
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('layers',type=int,nargs='?')
    a=cli.parse_args()
    if a.layers is None:
        for n in range(2,31):block(n)
        out={n:block(n//2) for n in (4,6,8,10)}
    else:
        if a.layers%2:raise ValueError('even periods only')
        out=block(a.layers//2)
    print(json.dumps(out,indent=2))
