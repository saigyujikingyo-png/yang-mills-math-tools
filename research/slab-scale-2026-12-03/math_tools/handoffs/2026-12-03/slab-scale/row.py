"""Linear Wilson lower row. Unit of time is h. Spatial offsets are in h, either sign."""
from pathlib import Path
import argparse,json,sys
from fractions import Fraction as Q
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'odd-seam'))
import window


def row(n,r,z,m=None,halfperiod=None):
    if m is None:m=n
    if n<=r or r<1 or (n-r)%2 or m<1:raise ValueError('Need n>r>=1 of same parity and m>=1')
    w=window.row(m)
    weights={k:Q(c) for _,k,c in w['ratio']}
    weights[0]+=Q(1,4**m)
    eps=Q(w['error_per_K'])
    if halfperiod is not None:
        if halfperiod<=m:raise ValueError('Need spatial half-period M>m')
        if m==1:pass
        elif (m,halfperiod)==(2,3):
            weights={0:Q(1),2:-Q(26,27),-2:-Q(26,27),4:Q(1,2),-4:Q(1,2)}
            eps=Q(2,27)
        elif halfperiod>=m*m+1:
            eps=eps*Q(3*841+5*1681,3*841)
        else:raise ValueError('No programmed wrap bound for this M and m')
    d={}
    def add(t,k,v):
        d[t,k]=d.get((t,k),0)+v
    for k,c in weights.items():
        add((n+r)//2,k,2*z*c)
        add(r,k,-z*z*c)
    for k in [2,-2]:
        add(0,k,eps*(1+z*z)/2)
        add((n-r)//2,k,-z*eps)
    add(n,0,-Q(1,4**n))
    return dict(n=n,r=r,m=m,halfperiod=halfperiod,z=str(z),allowance_K=str(eps),
                units='h',sign='>=0',columns=['time','axis3','coefficient'],
                row=[[t,k,str(v)] for (t,k),v in sorted(d.items()) if v],
                l1=str(sum(abs(v) for v in d.values())))


def test():
    count=0
    for n in range(3,19):
        r=n-2
        for m in (1,2,n):
            for M in (None,3 if m==2 else m*m+1):
                for z in [Q(3,8),Q(-1,9),Q(1)]:
                    a=row(n,r,z,m,M)
                    assert not any(t==k==0 for t,k,_ in a['row'])
                    e=Q(a['allowance_K'])
                    def C(t,k):return Q((t+k*k+3)**3,1+abs(k)+t)
                    lhs=sum(Q(c)*C(t,k) for t,k,c in a['row'])
                    def A(t):
                        if (M,m)==(3,2):return C(t,0)-Q(52,27)*C(t,2)+C(t,4)
                        p=window.row(m)
                        return sum(Q(v)*C(t,k) for _,k,v in p['ratio'])+C(t,0)/4**m
                    assert lhs==2*z*A((n+r)//2)-z*z*A(r)+e*((1+z*z)*C(0,2)-2*z*C((n-r)//2,2))-C(n,0)/4**n
                    count+=1
    return dict(rows=count,example=row(4,2,Q(1,8)),periodic=row(4,2,Q(1,8),2,3))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('n',type=int,nargs='?')
    p.add_argument('--r',type=int,default=2)
    p.add_argument('--z',type=Q,default=Q(1,8))
    p.add_argument('--m',type=int)
    p.add_argument('--halfperiod',type=int)
    a=p.parse_args()
    print(json.dumps(test() if a.n is None else row(a.n,a.r,a.z,a.m,a.halfperiod),indent=2))
