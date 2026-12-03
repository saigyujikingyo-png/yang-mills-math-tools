"""Estimate-free joint certificate on rational Gram inputs, including null directions."""
from fractions import Fraction as Q
import json
import sys
from rational import matrix,tr,mul,sc,add,psd,sq,block,project,require
from window import diag,det


def read(data):
    D,C0,Ch,J,X=[matrix(data[k]) for k in ['D','C0','Ch','J','X']]
    n=len(C0)
    if (len(D)!=2 or len(D[0])!=2 or len(C0[0])!=n or len(Ch)!=n or len(Ch[0])!=n
            or any(len(a)!=n or len(a[0])!=2 for a in (J,X))):
        raise ValueError('incompatible matrices')
    if not psd(block(C0,J,D)) or not psd(Ch):
        raise ValueError('inconsistent Gram or correction')
    C=add(C0,Ch)
    A=project(C0,J)
    B=project(C,J)
    R=mul(tr(X),J)
    fee=mul(tr(X),mul(Ch,X))
    gain=add(add(R,tr(R)),mul(tr(X),mul(C,X)),-1)
    require(D,A)
    require(A,B)
    require(B,gain)
    q=Q(data.get('target','1/4'))
    if not 0<q<=1 or D==diag(0,0):
        raise ValueError('bad target or zero denominator')
    return dict(ideal=A,corrected=B,frozen=gain,fee=fee,
                unpredicted=add(D,gain,-1),certified=psd(add(gain,D,-q)))


def audit():
    counts=0
    for l in [1,2,3,7,25,1000]:
        for j in range(1,10):
            q=Q(j,10)
            # X, V and a noisy copy Y with E[Y|X]=qX.
            D=diag(Q(0),Q(0))
            R=diag(Q(0),Q(0))
            for x in (-1,1):
                for v in (-1,1):
                    for y in (-1,1):
                        p=(1+q*x*y)/8
                        z=[[v,v+(x-q*y)/l]]
                        zc=[[Q(0),q*(q*x-y)/l]]
                        D=add(D,sc(p,mul(tr(z),z)))
                        R=add(R,sc(p,mul(tr(zc),zc)))
            assert det(D)==(1-q*q)/l**2
            assert sq(R,[1,-1])==q*q*sq(D,[1,-1])
            # Two nearly collinear families can span a missed direction.
            C=[[1+q*q,1-q*q],[1-q*q,1+q*q]]
            assert project(C,[[q],[-q]])==[[1]]
            counts+=1
    examples=0
    for i in range(1,19):
        for j in range(1,14):
            # Sharp two-space cost inequality, parameterize points on a rational circle.
            a=Q(i,20)
            b=Q(j,16)
            p,r=2*a/(1+a*a),(1-a*a)/(1+a*a)
            s,t=2*b/(1+b*b),(1-b*b)/(1+b*b)
            if s<=r:
                v=p*t+r*s
                assert v*r-(r*t-p*s)*p==s
                assert v*v+(r*t-p*s)**2==1
                examples+=1
    bad=0
    info=dict(D=[[2,1],[1,1]],C0=[[1,2],[2,4]],Ch=[[1,2],[2,4]],
              J=[[1,0],[2,0]],X=[['1/2',0],[0,0]])
    sing=read(info)
    for change in [dict(J=[[1,0],[1,0]]),dict(Ch=[[1,2],[2,3]]),dict(D=[[0,0],[0,0]])]:
        try:
            read(dict(info,**change))
        except ValueError:
            bad+=1
    assert bad==3
    assert sing['corrected']==sing['frozen']==diag(Q(1,2),0)
    return dict(noisy_signs=counts,angular_equalities=examples,invalid_rejected=bad,singular=sing)


if __name__=='__main__':
    answer=read(json.load(sys.stdin)) if sys.argv[1:]==['row'] else audit()
    print(json.dumps(answer,sort_keys=True,default=str,indent=2))
