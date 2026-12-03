"""Exact paired thermal spectra for the inequalities used in INWARD (11)-(13)."""
from fractions import Fraction as Q
from itertools import product
import json


def matmul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def det(a):
    return a[0][0]*a[1][1]-a[0][1]*a[1][0]


def psd(a):
    return a[0][1]==a[1][0] and a[0][0]>=0 and a[1][1]>=0 and det(a)>=0


def gap(a,u):
    return [[x-u*(i==j) for j,x in enumerate(row)] for i,row in enumerate(a)]


def run():
    count=0
    eq=0
    for n in range(1,9):
        for x,y in product([Q(1,2870),Q(1,5),Q(2,3),Q(999,1000)],[Q(1,7),Q(1,2),Q(3,4),Q(1)]):
            atoms=[(x,Q(5,7)),(y,Q(2,7))]
            v=[sum(w*(z**j+z**(8*n-j)) for z,w in atoms) for j in range(8*n+1)]
            mu=sum(w*(1-z)*(1-z**(8*n-1)) for z,w in atoms)
            em=sum(w*z*(1-z)*(1-z**(8*n-1)) for z,w in atoms)/mu
            assert v[1]/v[0]>=em>=Q(1,2870)
            assert v[n]-v[2*n]>=Q(5,7)*mu*em**n
            for s in range(n+1):
                a=v[2*n+s]/v[2*n]
                assert Q(1,2870)**s<=a<=1
                assert v[2*s]<=v[0]*a*a
                L=[[v[n],v[2*n]],[v[3*n+s]/a,v[2*n]]]
                lower=(v[n]-v[2*n])*v[2*n]/(2*v[n])
                assert lower>=Q(5,14)*mu*em**(2*n)
                assert psd(gap(matmul(list(zip(*L)),L),lower**2))
                for ik in (Q(1),Q(1,2),Q(1,512),Q(1,2048),Q(0)):
                    rho=1+(1/a**2-1)*ik
                    K=[[v[0],v[4*n-s]/a],[v[4*n-s]/a,
                       (v[2*s]+ik*(v[0]-v[2*s]))/a**2]]
                    assert det(K)>0 and psd(K)
                    if s==0:assert rho==1
                    inv=[[K[1][1]/det(K),-K[0][1]/det(K)],[-K[1][0]/det(K),K[0][0]/det(K)]]
                    M=matmul(list(zip(*L)),matmul(inv,L))
                    assert psd(gap(M,lower**2/(2*v[0]*rho)))
                    if not ik:eq+=1
                    count+=1
    return dict(gram_checks=count,complete_projection=eq,constant=450*14//5)


if __name__=='__main__':print(json.dumps(run(),indent=2))
