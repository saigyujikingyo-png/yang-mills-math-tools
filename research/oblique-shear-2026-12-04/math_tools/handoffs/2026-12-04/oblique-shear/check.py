"""Check the oblique finite-time envelope and the positive-mass periodic control."""
from fractions import Fraction as Q
from pathlib import Path
from math import cos, exp, factorial, pi, sqrt
import json
from statistics import mean, stdev
from scipy.stats import t as student
import hashlib
import subprocess
import sys

import mpmath as mp
from sympy import Matrix, eye, symbols, simplify

HERE = Path(__file__).resolve().parent


def affinity_reference():
    base=HERE.parents[3]/"scalar"
    linear=json.loads((base/"mixed_paired_spatial_resumed_discrimination.json").read_bytes())
    remainder=json.loads((base/"mixed_paired_spatial_resumed_remainder.json").read_bytes())
    assert [r["root"] for r in linear["roots"]]==[r["root"] for r in remainder["roots"]]==list(range(24))
    def column(row,name):
        return mean(row["fine"]["full"]["coupled_weight_2"][name])
    values=[column(first,"linear")+column(rest,"residual_upper")
            for first,rest in zip(linear["roots"],remainder["roots"])]
    upper=mean(values)+student.isf(.05,23)*stdev(values)/sqrt(24)
    assert abs(upper-.0001644728700850)<1e-14
    print("stage 265 24 root pairs: upper/budget",upper/linear["budget"],flush=True)


def tensor():
    x,y,z,m = symbols("x y z m",positive=True)
    p = Matrix([x,y,z])
    proj = eye(3)+p*p.T/m**2
    traceless = Matrix.diag(1,-1,0)
    actual = ((traceless*proj)**2).trace()-(traceless*proj).trace()**2/3
    expected = 2+2*(x*x+y*y)/m**2+2*(x*x-y*y)**2/(3*m**4)
    assert simplify(actual-expected)==0


def weight(r,m,k):
    # Positive point spectrum E*J(E), J=(E-m)_+^k, with no atom.
    return mp.exp(-m*r)*(m*factorial(k)/r**(k+1)+factorial(k+1)/r**(k+2))


def shell_test():
    mp.mp.dps=75
    for m,k in ((0,0),(0,5),(mp.mpf("0.3"),2),(2,5)):
        def f(t,z,b):
            w = lambda s:weight(mp.sqrt((t+s)**2+z**2),m,k)
            return w(0)-2*w(b)+w(2*b)
        for t in map(mp.mpf,("0.5","3","10","60")):
            for b in map(mp.mpf,("0.125","1","2")):
                for z in (t/9,t/2,t,3*t/2):
                    r=mp.sqrt(t*t+z*z)
                    end=t+2*b
                    re=mp.sqrt(end*end+z*z)
                    low=(1-4*z*z/(3*r*r))*f(r,0,b)
                    high=(1-z*z/(re*re))*f(t+re-end,0,b)
                    assert 0<low<=f(t,z,b)<=high
                    assert f(t,z,b) <= f(t,0,b)/(1+(z/(t+2*b))**2)**3
        t=mp.mpf(10000000)
        off=f(t,mp.sqrt(2*t+1),1)/f(t,0,1)
        fixed=2*t*(1-f(t,1,1)/f(t,0,1))
        assert abs(off-mp.exp(-m))<mp.mpf("0.00001")
        assert abs(fixed-m)<mp.mpf("0.00001")


def periodic():
    m, width, displacement = 2., 3., 1.
    nodes=range(-90,91)
    def reciprocal(n):
        return exp(-2*pi*pi*n*n/(m*width*width))
    modal = sum(reciprocal(n)*cos(2*pi*n*displacement/width) for n in nodes)/sum(map(reciprocal,nodes))
    def image(x):
        return exp(-m*x*x/2)
    real = sum(image(displacement+n*width) for n in nodes)/sum(image(n*width) for n in nodes)
    assert abs(modal-real)<1e-14 and real>exp(-m*displacement**2/2)
    print("periodic Gaussian",modal,"infinite volume",exp(-m*displacement**2/2))


if __name__ == "__main__":
    def conformal(t,z):
        return sum(c*Q(1,((t+i)**2+z*z)**4) for i,c in enumerate((1,-2,1)))
    for t, bound in [(2,Q(64,125)),(3,Q(15625,24389)),(4,Q(729,1000))]:
        assert (1+Q(4,(t+2)**2))**(-3)==bound<Q(3,4)
        assert conformal(t,2)<bound*conformal(t,0)
    assert conformal(2,1)<Q(3,4)*conformal(2,0) and conformal(4,1)>Q(3,4)*conformal(4,0)
    # For translated bare shears, there are four distinct faces on every allowed torus.
    for side in (4,6,8):
        for dz in range(1,side):
            faces={(0,"xz"):1,(0,"yz"):-1,(dz,"xz"):-1,(dz,"yz"):1}
            assert sum(v*v for v in faces.values())==4 and sum(faces.values())==0
    ratio = Q(19,1458*104)
    coefficient = Q(76,1458)**2 / (5000*(1+ratio)**2)
    assert 0 < coefficient < Q(1,1000000)
    for k in range(2,11):
        # Rational square spectral nodes also test half-integer k/2.
        roots=[Q(1,9),Q(2,3),Q(7,8)]
        weights=[Q(2,7),Q(1,10),Q(3,4)]
        for b in (1,2,10):
            first=sum(w*u**k*(1-u**(2*b)) for u,w in zip(roots,weights))
            second=sum(w*u**(2*k)*(1-u**(2*b))**2 for u,w in zip(roots,weights))
            assert first**2 <= sum(weights)*second
    affinity_reference()
    tensor()
    shell_test()
    periodic()
    assert hashlib.sha256((HERE/"frames.npz").read_bytes()).hexdigest()=="71aec6f53a5b80032244680a1c02ef2b876e4321da9e19b789386695e4fc9e95"
    subprocess.run([sys.executable,"-B",str(HERE/"analyze.py")],check=True)
    print("Transverse point envelope and original whole-chain intervals passed.")

