"""Visible center test and independent 3D Z2 examples. Only exact integers and fractions."""
import argparse
from fractions import Fraction as Q
import json
from math import isqrt
from gauge import plane,bits


def require(ok,w):
    if not ok:
        raise ArithmeticError(w)


def ceiling(h,k,u,v,c):
    require(h>=2 and k>=4 and all(0<=x<=1 for x in (u,v,c)),'domain')
    excess=(h-1)*(u+v)+(h-1)**2*min(u,v)
    gate=(1-c)**k>=4096*(excess+c)**k and c<1
    return dict(labels=h,clock=k,electric_up=str(u),magnetic_up=str(v),prefix_up=str(c),
                total_up=str((1+excess)/(1-c)) if c<1 else 'unbounded',sufficient=gate)


def mult(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]


def small(y):
    ga,reps,orbit,_=plane()
    cuts=[orbit[bits(e for e in range(8) if e%2==i and not (e//2)&(1<<i))] for i in range(2)]
    masks=[bits([2*x,2*x+1,2*(x^1)+1,2*(x^2)]) for x in range(4)]
    flips=(0,cuts[0],cuts[1],cuts[0]^cuts[1])
    require(len(set(flips))==4,"faithful flips")
    electric=[sum(y**(8-(z^r).bit_count()) for z in ga) for r in reps]
    twisted=[]
    for h in (0,1):
        w=[sum((r&f).bit_count()%2==int(h==1 and j==0) for j,f in enumerate(masks)) for r in reps]
        require(all(v%2==h for v in w),"half plaquettes")
        T=[[y**((a+b)//2)*electric[i^j] for j,b in enumerate(w)] for i,a in enumerate(w)]
        K=mult(T,T)
        if not h:
            A=K
        require(all(K[i][j]==K[i^b][j^b] for i in range(32) for j in range(32) for b in flips),"seam")
        rates=[sum(d*d2 for row in K for j,d in enumerate(row) for d2 in [row[j^b]]) for b in flips]
        four=mult(K,K)
        require(rates==[sum(row[i^b] for i,row in enumerate(four)) for b in flips],"full relative trace")
        twisted.append(rates)
    n=twisted[0][0]
    u=Q(twisted[0][1],n)
    v=Q(twisted[1][0],n)
    require(twisted[0][1]==twisted[0][2],"axis symmetry")
    for i,line in enumerate(twisted):
        for j,x in enumerate(line):
            require(Q(x,n)<=min(u if j else 1,v if i else 1),"retained twist upper")
    # Count only 3 electric and 1 magnetic (3D). Do not use the four-dimensional rate here.
    ratio=Q(sum(map(sum,twisted)),n)
    bound=1+3*u+v+3*min(u,v)
    require(ratio<=bound,"count")
    scale=10**22
    rows=[sum(x*x for x in row) for row in A]
    def trial(fs):
        den=len(fs)*n*n
        low=0
        for j in range(32):
            total=sum(isqrt(rows[i]*sum(row[j^b]**2 for b in fs)*scale*scale)
                      for i,row in enumerate(A))
            low+=total*total
        return Q(low,den*scale*scale)
    retained=trial(flips)
    ordinary=trial((0,))
    vec=[1]*32
    for _ in range(7):
        prev=vec
        vec=[sum(x*a for x,a in zip(row,prev)) for row in A]
    cw=[Q(x*x,y0*y0*n) for x,y0 in zip(vec,prev)]
    require(ordinary<=max(cw) and retained<=4*max(cw) and retained<=1,'root squeeze')
    require(retained>ordinary,"hidden center")
    # Replacing a column by a constant report gives an invalid upper on the original trial.
    def f(x):
        return str(int(x*10**12))
    return dict(y=y,states=len(A),Z=str(n),twisted=[[str(x) for x in row] for row in twisted],
                floor_times_10_pow_12=dict(electric=f(u),magnetic=f(v),
                    raw_trial=f(ordinary),scrambled_trial=f(retained),
                    p1_lo=f(min(cw)),p1_hi=str(-int(-max(cw)*10**12//1)),
                    auxiliary_ratio=f(ratio/retained),from_two_bounds=f(bound/retained)),
                dimension=3)


def report():
    table=[ceiling(8,12,Q(3,1000),Q(3,1000),Q(1,5)),
           ceiling(8,12,Q(1,50),Q(1,1000),Q(1,5)),
           ceiling(8,12,Q(1,100),Q(1,100),Q(1,5))]
    require([z["sufficient"] for z in table]==[True,True,False],"finite thresholds")
    return dict(plane_tests=table,Z2_3D=[small(y) for y in (2,3,5,10,21,50)])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--test',nargs=5,metavar=('H','M','U','V','C'))
    vals=p.parse_args().test
    if vals:
        res=ceiling(int(vals[0]),int(vals[1]),*map(Q,vals[2:]))
    else:
        res=report()
    print(json.dumps(res,indent=2,sort_keys=True))
