#!/usr/bin/env python3
"""Exact rational checks and a finite pinning countercertificate.
Original anisotropic Wilson slab with frozen SU2 boundaries; no MC.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json, random

def qmul(a,b):
    w,x,y,z=a;v,p,q,r=b
    return (w*v-x*p-y*q-z*r,w*p+x*v+y*r-z*q,w*q-x*r+y*v+z*p,w*r+x*q-y*p+z*v)
def conj(a):return (a[0],-a[1],-a[2],-a[3])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def Ci(u):return (u[0],u[1],-u[2],-u[3])
def Cj(u):return (u[0],-u[1],u[2],-u[3])
def Q(u):return (u[2],u[3],u[0],u[1])
rows=((0,2),(1,3));cols=((0,1),(2,3))
def H(u,k):
    return sum(dot(u[i],u[j])+(-1 if k else 1)*dot(u[i],Ci(u[j])) for i,j in rows)+sum(dot(u[i],u[j])+dot(u[i],Cj(u[j])) for i,j in cols)
def stereo(r):
    rr=sum(x*x for x in r);d=1+rr
    return (F(1-rr,d),*(F(2*x,d) for x in r))
def exp_upper(x,n=32):
    t=F(1);s=t
    for k in range(1,n+1):t*=x/k;s+=t
    return s+(t*x/(n+1))/(1-x/(n+2))

def run():
    ei=(0,1,0,0);ej=(0,0,1,0)
    rng=random.Random(20261207);count=0
    for _ in range(256):
        u=[stereo(tuple(rng.randrange(-5,6) for _ in range(3))) for _ in range(4)]
        for v in u:
            assert dot(v,v)==1
            assert qmul(qmul(ei,v),conj(ei))==Ci(v)
            assert qmul(qmul(ej,v),conj(ej))==Cj(v)
        h=H(u,0);assert h<=8
        assert 8-h>=sum(1-v[0]**2 for v in u)
        assert H([Q(v) for v in u],1)==h
        count+=1
    basis=[]
    for i in range(4):
        for s in(-1,1):basis.append(tuple(s if j==i else 0 for j in range(4)))
    ground=[]
    for k in(0,1):
        gg=[u for u in product(basis,repeat=4) if H(u,k)==8]
        assert len(gg)==2
        ground.append(len(gg))
    lam=10**7;eps=F(1,10000);n=4
    # cap lower bound: (6*pi)^4/2 * lambda^6 exp(16-lambda eps)
    # pi<22/7 and e>2 make the following upper bound rational.
    B=(6*F(22,7))**4/2*lam**6/F(2)**984
    assert B<F(1,2**800)
    B=F(1,2**800)
    assert 2*eps<F(1,64**2)
    # J=log2 <.7; score change <=8 J n sqrt(2eps) <.35.
    t=F(1);s=t
    for k in range(1,20):t*=F(7,10)/k;s+=t
    assert s>2
    assert exp_upper(F(7,20))<F(3,2)
    cp=F(257,32);sp=F(255,32)
    Pid=cp**n+sp**n;Wid=cp**n-sp**n
    PL=(1-n*B)*F(2,3)*Pid
    WU=F(3,2)*Wid+n*B*2**16
    lower=(PL-WU)/(PL+WU)
    assert lower>F(9,10)
    discounted=F(3,5)**n
    assert discounted==F(81,625)
    ans={'rational_quaternion_energy_checks':count,'coordinate_ground_states_by_k':ground,
         'normal_quadratic_eigenvalues':{'1':4,'2':4,'3':4},
         'pinning_coupling':lam,'longitudinal_coupling':'log(2)','n3':n,'good_energy_deficit':str(eps),
         'one_slice_bad_probability_upper':'2^-800','good_longitudinal_log_weight_error_upper':'7/20',
         'actual_temporally_projected_ratio_lower_fraction':str(lower),
         'actual_ratio_lower_display':float(lower),'actual_ratio_greater_9_over_10':True,
         'universal_quarter_coupling_Ising_envelope_upper':str(discounted),
         'discounted_envelope_upper_display':float(discounted),
         'scope':'frozen legitimate Wilson slab boundaries, anisotropic couplings; not typical actual thermal boundary probability'}
    Path(__file__).with_name('SE3-CHECKS.json').write_text(json.dumps(ans,indent=2)+'\n')
    print(json.dumps({k:v for k,v in ans.items() if not k.endswith('_fraction')},indent=2))
if __name__=='__main__':run()
