"""One translated half, two true arms, two independent conditional proposals."""
from fractions import Fraction as Q
from itertools import product
from math import factorial as fac
import json,sys
from even import surdsqrt,angle
from rational import matrix,tr,mul,add,sc,block,psd,project,sq


def row(data):
    # D is the common reflected norm, U the real cross at the chosen displacement.
    # Optional off-diagonal full Gram C includes both near and far features.
    D,U=Q(data['D']),Q(data['U'])
    C=matrix(data['C'])
    J=matrix(data['J'])
    a=list(map(Q,data['a']))
    n=len(C)
    if not (D>0 and len(a)==n==len(C[0])==len(J) and len(J[0])==2
            and psd(block(C,J,[[D,U],[U,D]]))):
        raise ValueError('inconsistent Gram')
    fee=sq(C,a)
    if fee<=0:
        raise ValueError('zero trial')
    t,u=mul([a],J)[0]
    q=Q(3499,5000)
    gain=(2*t-fee)/D
    contrast=(2*(t-u)-fee)/D
    c=t*u/(fee*D)+surdsqrt((1-t*t/(fee*D))*(1-u*u/(fee*D)))[1]
    assert U/D<=min(c,1-contrast/2)
    pred=project(C,J)
    out=dict(actual_cost=fee,score=gain,shift_contrast=contrast,overlap_ceiling=min(c,Q(1)),
             over_threshold=gain>q,old_side_consistent=pred[1][1]<=q*D,
             formal_optimum=pred[0][0]/D)
    if gain>q:
        out['angle_ceiling']=angle(gain,q)[0]
    return out


def conditional():
    # Four true wall symbols. Only the near and far symbols in the first column are read.
    n=0
    for a,b in product(range(1,6),range(1,7)):
        denom=D=R=C=Rdirect=Cdirect=0
        for x,y,z,w in product([-1,1],repeat=4):
            weight=(9+x*y+z*w+x*z+y*w+a*(x*y*z*w)/Q(2))
            F=Q(2*x+3*y+a*x*y+z+w*z,13)
            g=Q(x+b*y+2*x*y,10)
            D+=weight*F*F
            denom+=weight
            Rdirect+=weight*g*F
            Cdirect+=weight*g*g
            for e,f,i,j in product([-1,1],repeat=4):
                left=F+Q(e*(a+y*z),4)
                right=F+Q(f*(a+y*z),4)
                B=g+Q(i*(x+2*y),3)
                G=g+Q(j*(x+2*y),3)
                C+=weight*B*G/16
                R+=weight*((left+right)*(B+G)/2-B*G-Q(3499,5000)*left*right)/16
        assert C==Cdirect
        assert R==2*Rdirect-Cdirect-Q(3499,5000)*D
        n+=1
    # Illegal common use of the true outside field.
    bad=sum((Q(x+y,2)**2-Q(3499,5000)*x*y)/4 for x,y in product([-1,1],repeat=2))
    assert bad==Q(1,2)
    return dict(arm_systems=n,leaked_score=bad)


def free():
    q=Q(3499,5000)
    cut={}
    for p in ('.72','.75','.8','.84','.9'):
        upper=angle(Q(p),q)[0]
        lo,hi=0,100000
        while hi-lo>1:
            h=(lo+hi)//2
            if Q(h,h+1)**9>upper:
                hi=h
            else:
                lo=h
        assert Q(hi,hi+1)**9>upper
        cut[p]=hi
    assert cut['.9']==267
    # pi < 355/113, apply the lower alternating bound for exp(-x^2/2) on [0,1].
    pi_upper=16*sum(Q((-1)**j,(2*j+1)*5**(2*j+1)) for j in range(9))-4*(Q(1,239)-Q(1,3*239**3))
    assert pi_upper<Q(355,113)
    integral=sum(Q((-1)**j,fac(j)*2**j*(2*j+1)) for j in range(10))
    normal=Q(1,2)+integral/surdsqrt(2*pi_upper)[1]
    assert normal>Q(8413,10000)
    return dict(massless_T_over_s2_exclusion=cut,massive_Phi1_floor_1e9=normal*10**9//1)


def audit():
    s=row(dict(D=10,U=7,C=[[9,9],[9,9]],J=[[9,6],[9,6]],a=[1,0]))
    assert s['score']==Q(9,10) and s['over_threshold'] and s['old_side_consistent']
    v=row(dict(D=10,U=8,C=[[4]],J=[[2,-2]],a=[1]))
    assert v['score']==0 and v['shift_contrast']==Q(2,5)
    return dict(arm=conditional(),free=free(),singular=s,difference=v)


if __name__=='__main__':
    result=row(json.load(sys.stdin)) if sys.argv[1:]==['row'] else audit()
    print(json.dumps(result,sort_keys=True,default=str,indent=2))
