"""Verify time transfer, reciprocal spatial cost, finite models and the archived Wilson bounds."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
from statistics import mean,stdev
import subprocess
import sys

import mpmath as mp
from scipy.stats import t as student
from sympy import Matrix,eye,Rational

HERE=Path(__file__).resolve().parent

def finite_circle():
    masses=[Q(1,12),Q(4,11),Q(19,20)]
    weights=[Q(2,7),Q(9,5),Q(5,3)]
    for N in (4,8,24):
        def W(j):
            return Q(2,5)+sum(w*(x**j+x**(N-j)) for x,w in zip(masses,weights))
        nu=[(1-x*x)*(1-x**(N-2))*w for x,w in zip(masses,weights)]
        h=sum(nu)
        inv=W(-1)-W(1)
        assert h==W(0)-W(2) and sum(v/x for x,v in zip(masses,nu))<=inv
        for b in range(1,N//2+1):
            for k in range(N-2*b+1):
                f=W(k)-2*W(k+b)+W(k+2*b)
                j=min(k,N-k-2*b)
                assert f==sum(w*(x**k+x**(N-k-2*b))*(1-x**b)**2
                              for x,w in zip(masses,weights))
                assert h*h*(h/inv)**j/4<=W(0)*f
                assert f<=2*W(0)

def matrix_controls():
    R=Rational
    blocks=[Matrix([[6,1],[1,3]]),Matrix([[2,1],[1,4]]),Matrix([[3,-1],[-1,5]])]
    u=Matrix([2,-1])
    inv=sum((b.inv() for b in blocks),Matrix.zeros(2))/len(blocks)
    solutions=[b.inv()*inv.inv()*u for b in blocks]
    assert sum(solutions,Matrix.zeros(2,1))/len(blocks)==u
    exact=(u.T*inv.inv()*u)[0]
    def energy(v):
        return sum((a.T*b*a)[0] for b,a in zip(blocks,v))/len(blocks)
    assert energy(solutions)==exact
    shifts=[Matrix([1,3]),Matrix([-4,3]),Matrix([3,-6])]
    assert energy([a+d for a,d in zip(solutions,shifts)])==exact+energy(shifts)
    # Block noncommutation is included in this spatial optimization.
    assert blocks[0]*blocks[1]!=blocks[1]*blocks[0]
    T=eye(4)/2
    for i in range(4):
        T[i,(i+1)%4]=T[i,(i-1)%4]=R(1,8)
    basis=[eye(4)[:,i] for i in range(4)]
    assert 8*T*basis[1]-4*basis[1]-basis[2]==basis[0]
    filt=T*(eye(4)-T)
    K=Matrix.hstack(*(filt*T**j*basis[0] for j in range(3)))
    assert (K.T*K).det()>0
    assert (filt.T*filt).inv()[0,0]>0
    return (K.T*K).det()

def circle_prediction(s):
    pi=mp.pi
    def heat(theta):
        return mp.sqrt(2*pi/s)*sum(mp.exp(-(theta+2*pi*n)**2/(2*s)) for n in range(-5,6))
    # Divide by the exponentially large inverse at pi before integrating.
    end=heat(pi)
    integral=mp.quad(lambda x:end/heat(x),[0,pi/2,pi-s,pi])/pi
    return end/integral

def physical_checks():
    mp.mp.dps=55
    prev=mp.mpf(0)
    ratios=[]
    for s in map(mp.mpf,("0.02","0.05","0.1","0.5","1","2")):
        I=circle_prediction(s)
        assert prev<I<1-1/mp.cosh(s)
        prev=I
        leading=4*mp.pi*mp.sqrt(2*mp.pi)*s**(-mp.mpf("1.5"))*mp.exp(-mp.pi**2/(2*s))
        ratios.append(float(I/leading))
    assert .99<ratios[0]<1 and abs(ratios[0]-1)<abs(ratios[1]-1)
    return ratios

def affinity_reference():
    base=HERE.parents[3]/"scalar"
    first=json.loads((base/"mixed_paired_spatial_resumed_discrimination.json").read_bytes())
    rest=json.loads((base/"mixed_paired_spatial_resumed_remainder.json").read_bytes())
    def val(r,k): return mean(r["fine"]["full"]["coupled_weight_2"][k])
    assert [r["root"] for r in first["roots"]]==[r["root"] for r in rest["roots"]]==list(range(24))
    units=[val(x,"linear")+val(y,"residual_upper") for x,y in zip(first["roots"],rest["roots"])]
    ratio=(mean(units)+student.isf(.05,23)*stdev(units)/sqrt(24))/first["budget"]
    assert abs(ratio-20.9117424596853)<1e-10
    return ratio

if __name__=="__main__":
    finite_circle()
    print("three-time determinant",matrix_controls())
    print("interpolation divided by its small-mass asymptote",physical_checks())
    print("stage 265 upper / per-chord budget",affinity_reference())
    print("original frame archive",sha256((HERE/"frames.npz").read_bytes()).hexdigest())
    subprocess.run([sys.executable,"-B",str(HERE/"analyze.py")],check=True)
