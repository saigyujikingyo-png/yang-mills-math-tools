"""Rational Sylvester brackets for joint timing costs and an inverse-weight tail."""
from fractions import Fraction as Q
from math import factorial as fac,isqrt
import json,argparse

def matrix(a,k,rs,t):
    if rs:
        assert len(set(rs))==k and min(rs)>0
        return [[fac(a-1)/(x+y+t)**a for y in rs] for x in rs]
    return [[fac(a+i+j-1)/(2+t)**(a+i+j) for i in range(k)] for j in range(k)]
def positive(A):
    A=[row[:] for row in A]
    for i,row in enumerate(A):
        p=row[i]
        if p<=0:return False
        for r in A[i+1:]:
            f=r[i]/p
            for j in range(i+1,len(A)):r[j]-=f*row[j]
    return True
def bracket(a=2,k=3,rs=None,h=Q(1)):
    assert k>=1 and h>0 and a>=1
    C,B=[matrix(a,k,rs,t) for t in (Q(0),h)]
    def good(q):
        return positive([[q*x-y for x,y in zip(row,col)] for row,col in zip(C,B)])
    lo,hi=Q(0),Q(1)
    assert good(hi) and not good(lo)
    for _ in range(54):
        m=(lo+hi)/2
        if good(m):hi=m
        else:lo=m
    assert good(hi) and not good(lo)
    return 1-hi,1-lo
def sqrt_up(x):
    n=10**15
    return Q(1+isqrt(x*n*n),n)
def low(k,a):
    return (Q(a)/(sqrt_up(k-1+a)+sqrt_up(k-1)))**2
def tail(k,a,b,d):
    assert 1<=b<a and d>0 and k>=1
    r=Q(1)
    for i in range(1,b+1):r*=d/low(k,a-i)
    return min(1,r)
def fmt(pair):
    return dict(loss_exact=[str(t) for t in pair],display=[round(float(t),14) for t in pair])
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--heights')
    p.add_argument('--h',default='1')
    p.add_argument('--alpha',type=int,default=2)
    p.add_argument('--tail',metavar=('K','ALPHA','B','D'),nargs=4)
    args=p.parse_args()
    if args.heights:
        rs=[Q(x) for x in args.heights.split(',')]
        return fmt(bracket(args.alpha,len(rs),rs,Q(args.h)))
    if args.tail:
        k,a,b,d=args.tail
        return dict(weight_upper=str(tail(int(k),int(a),int(b),Q(d))))
    m=bracket()
    cases={str(k):fmt(bracket(2,k)) for k in (1,2,3,4,6,8)}
    heights={}
    for r in ('1/4,1/2,1','1/2,3/4,1','49/50,99/100,1'):
        rs=[Q(t) for t in r.split(',')]
        g=bracket(2,3,rs)
        assert g[0]>m[1] and (1-g[0])**3<(2*sum(rs)/(2*sum(rs)+3))**2
        heights[r]=fmt(g)
    tails={}
    for n in (4,8,16,32,64):
        r=tail(n**4,2*n*n,n,Q(1,2))
        tails[n**4]=format(float(r),'.8g')
    return dict(confluent=cases,actual=heights,integer_tail_below_half=tails)
if __name__=='__main__':print(json.dumps(main(),indent=2))
