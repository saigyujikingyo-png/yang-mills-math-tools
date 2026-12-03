"""Single-row target for odd physical lags. Exact, without division by a tiny measured C_n."""
from fractions import Fraction as F
from itertools import product
import argparse,json

def row(n,r,e):
    if n<1 or n%2!=1 or not 0<r<1 or e<0:raise ValueError('positive odd n, 0<rho<1, eps>=0')
    a=1-e*(1/r-1)
    d=a+e/(n*r)
    if a<=0:raise ValueError('choose rho greater than eps/(1+eps)')
    return dict(a=a,d=d,required=a*r**n,add=e*r**(n-1)/n)
def test():
    count=atoms=0
    for n,r,e in product(range(1,24,2),[F(1,2),F(4,5),F(19,20)],[F(1,64),F(1,5),F(3,4)]):
        a=row(n,r,e)
        for l in range(13):
            x=F(l,12)
            raw=r**n-n*r*x**(n-1)+(n-1)*x**n
            assert raw==(x-r)**2*sum((i+1)*x**i*r**(n-2-i) for i in range(n-1))>=0
            atoms+=1
        for t in range(7):
            xx=[F(t,9),F(t+1,8),F(t+5,11)]
            p=[F(2,11),F(6,11),F(3,11)]
            C=sum(y*x**n for y,x in zip(p,xx))
            S=sum(y*x**(n-1)*max(0,x-e*(1-x)) for y,x in zip(p,xx))
            assert a['d']*(C-r**n)<=S-a['required']
            assert C<=max(r**n,S/a['a'])
            # Match one eigenvalue by an erasure of its midpoint sign.
            lost=e*(1-r)/r
            assert r**(n-1)*(1-lost)*r==a['required']
            assert a['d']*r**n==a['required']+a['add']
            count+=1
    return dict(mixtures=count,scalar_tangents=atoms,
                example={k:str(v) for k,v in row(9,F(4,5),F(1,64)).items()})
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--row',nargs=3,metavar=('odd_n','rho','eps'))
    z=a.parse_args()
    if z.row:
        n,r,e=z.row
        print(json.dumps({x:str(y) for x,y in row(int(n),F(r),F(e)).items()},indent=2))
    else:print(json.dumps(test(),indent=2))
