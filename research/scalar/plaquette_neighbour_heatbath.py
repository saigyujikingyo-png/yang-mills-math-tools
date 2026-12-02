"""One-edge large-beta checks, including the directed heat-bath scores on the old archive."""
from fractions import Fraction as F
from itertools import combinations, product
from math import atan2, cos, ceil, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.special import ive


def face_mean(beta, angle, count):
    n=np.arange(count)
    h=beta*sqrt(17+8*cos(angle))
    alpha=atan2(sin(angle),4+cos(angle))
    char=(np.sin((n+1)*alpha)/sin(alpha)) if abs(alpha)>1e-12 else (n+1)
    a=(ive(n+1,5*beta)/ive(1,5*beta))**3*(ive(n+1,h)/ive(1,h))*char
    coefficients=(n+1)*ive(n+1,beta)
    derivative=(n+1)*(.5*(ive(n,beta)+ive(n+2,beta))-ive(n+1,beta)/beta)
    return float((derivative@a)/(coefficients@a))


def translate(x,axis,step=1):
    return tuple((v+step*(i==axis))%8 for i,v in enumerate(x))


def exact_geometry():
    origin=(0,0,0,0)
    right=translate(origin,1)
    inside=[(origin,1),(right,2),(translate(origin,2),1),(origin,2)]
    extra=[(translate(right,axis,step),2) for axis,step in ((0,1),(0,-1),(3,1),(3,-1),(1,1))]
    idx={link:i for i,link in enumerate(inside+extra)}
    gram=np.zeros((9,9),dtype=int)
    for x in product(range(8),repeat=4):
        for mu,nu in combinations(range(4),2):
            face=((x,mu,1),(translate(x,mu),nu,1),(translate(x,nu),mu,-1),(x,nu,-1))
            entries=[(idx[y,d],sign) for y,d,sign in face if (y,d) in idx]
            for i,v in entries:
                for j,w in entries:
                    gram[i,j]+=v*w
    s=np.array([1,1,-1,-1])
    assert np.array_equal(gram[:4,:4],5*np.eye(4)+np.outer(s,s))
    assert np.array_equal(gram[4:,4:],6*np.eye(5))
    assert np.array_equal(gram[:4,4:],np.tile([0,-1,0,0],(5,1)).T)
    for q in (1,2,5):
        residual=F(15-q,270-8*q)
        s0=F(1,18)
        true=1-(residual/s0)**2
        bath=1-(1-F(q,27))**2
        assert 0<bath<true<1
        print(q,"true relative loss",true,float(true),"heat-bath relative score",bath,float(bath))


def certified_two_betas():
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"math_tools"))
    from tool import wilson_face_moments
    radius = F(1, 30000)
    for beta in (F("2.299188"),F("2.510363")):
        hi=wilson_face_moments(beta,[5*beta]*4,1)
        lo=wilson_face_moments(beta,[5*beta,3*beta,5*beta,5*beta],1)
        contrast = F(hi["mean"][0]) - F(lo["mean"][1])
        assert contrast > F("0.0217")
        assert contrast - 120*beta*radius > F("0.01")
        assert 12*beta < 31
        ball = radius**3 / (16*3**31)
        assert ball > F(1, 10**30)
        assert F(1, 2) * F("0.01")**2 * F(1, 10**30)**61 > F(1, 10**1835)
        print("beta", beta, "certified centre contrast lower", contrast,
              "after perturbation", contrast - 120*beta*radius)


def outside_witness(n):
    k=2*pi*(np.arange(n)+.5)/n
    lattice=2-2*np.cos(k)
    lam=lattice[:,None,None]+lattice[None,:,None]+lattice[None,None,:]
    nu=1/(1+lam/2+np.sqrt(lam+lam**2/4))
    c=float((2*nu*(1-nu)/(3*(1+nu))).mean())
    assert c>1/75
    print("exterior face c(1), residual witness",n,c,6*c**4)


if __name__=="__main__":
    exact_geometry()
    for n in (40,80,160):
        outside_witness(n)
    for beta in (2.299188,2.510363,8,32,128,512,2048):
        count=ceil(16*sqrt(beta)+24)
        delta=face_mean(beta,0,count)-face_mean(beta,3/sqrt(beta),count)
        check=face_mean(beta,0,2*count)-face_mean(beta,3/sqrt(beta),2*count)
        assert abs(delta-check)<2e-13
        print("beta",beta,"scaled small-angle contrast",beta*delta)
    if "--certify" in sys.argv:
        certified_two_betas()
