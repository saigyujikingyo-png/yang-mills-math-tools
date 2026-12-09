"""ETD44 checks. Continuous quaternion bridge integrands; exact finite variance.
These are diagnostic checks of an analytic proof, not computation of SU(2)^3
spectrum or Gibbs sampling. No four-dimensional mass-gap inference.
"""
import math,json,itertools
from fractions import Fraction as F
from random import Random
import numpy as np
from scipy.integrate import quad
from scipy.special import ive

rng=np.random.default_rng(441209)
rngf=Random(441209)
I=np.array([1.,0.,0.,0.]); axis=np.array([1.,0.,0.])
r=.25; s=4.; cU=math.sqrt(2/math.pi)

def mul(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return np.concatenate([(a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1))[...,None],a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])],axis=-1)
def inv(a):return a*np.array([1,-1,-1,-1])
def expq(v):
    t=np.linalg.norm(v,axis=-1)
    return np.concatenate([np.cos(t)[...,None],np.sinc(t[...,None]/np.pi)*v],axis=-1)
def cap_sample(rad):
    # Not Haar cap sampling. Radial/axis perturbations confined to cap for pointwise tests.
    v=rng.normal(size=(3,3)); v/=np.linalg.norm(v,axis=-1)[:,None]
    return expq(v*rng.uniform(0,rad,size=(3,1)))
def pot(U):
    return 2*sum(np.dot(np.cross(U[i,1:],U[j,1:]),np.cross(U[i,1:],U[j,1:])) for i,j in itertools.combinations(range(3),2))
def pot_words(U):
    return sum(1-mul(mul(mul(U[i],U[j]),inv(U[i])),inv(U[j]))[0] for i,j in itertools.combinations(range(3),2))
def R(U):return float(np.linalg.norm(U[:,1:],axis=-1).sum())
def dist(U,V):return np.arccos(np.clip(np.sum(U*V,axis=-1),-1,1))
def logz(beta):return math.log(2*ive(1,beta)/beta)
def logkin(U,V,beta):return -beta*np.sum(1-np.sum(U*V,axis=-1))-3*logz(beta)
def capmass(t):return (2/math.pi)*quad(lambda z:math.sin(t*z)**2*t,0,1,epsabs=1e-25,epsrel=1e-12)[0]

def tube_checks():
    stats=dict(paths=0,kinetic_steps=0,magnetic_checks=0,cap_checks=0,endpoint_checks=0,
               max_magnetic_identity_error=0.,max_cap_potential_excess=-math.inf,max_log_integrand_bound_excess=-math.inf)
    signs=list(itertools.product((-1,1),repeat=3))
    # For geometry diagnostics use smaller fixed B; the analytic result allows any B.
    B=3.
    for beta in [16.,64.,256.,1024.,4096.]:
        h=beta**(-1/3); rad=r/math.sqrt(beta); m=math.ceil(math.pi*math.sqrt(beta)/s);N=m+2
        cap=capmass(rad); caplo=rad**3/(6*math.pi)
        assert cap>=caplo
        assert math.exp(logz(beta))<=cU*beta**(-1.5)
        assert math.exp(logz(beta))>=math.exp(-.5)/(6*math.pi*beta**1.5)
        stats['cap_checks']+=3
        for aa,bb in itertools.product(signs,repeat=2):
            aa=np.array(aa);bb=np.array(bb)
            left=aa[:,None]*I;right=bb[:,None]*I
            for _ in range(4):
                X=mul(left,cap_sample(B*h/3)); Y=mul(right,cap_sample(B*h/3))
                assert R(X)<=B*h+1e-14 and R(Y)<=B*h+1e-14
                for U,Z in [(X,left),(Y,right)]:
                    assert np.linalg.norm(dist(U,Z))<=math.pi*R(U)/2+1e-12
                    assert pot(U)<=R(U)**4+1e-12
                    stats['endpoint_checks']+=2
                # All center paths simultaneously change needed signs along same axis.
                seq=[X]
                for j in range(m+1):
                    phi=(aa!=bb)*math.pi*j/m
                    Z=mul(left,expq(phi[:,None]*axis))
                    assert pot(Z)<1e-20
                    U=mul(Z,cap_sample(rad)); seq.append(U)
                    assert max(dist(U,Z))<=rad+1e-11
                    V=pot(U); assert beta*V<=24*r*r+1e-10
                    stats['max_cap_potential_excess']=max(stats['max_cap_potential_excess'],beta*V-24*r*r)
                    stats['max_magnetic_identity_error']=max(stats['max_magnetic_identity_error'],abs(V-pot_words(U)))
                    stats['magnetic_checks']+=1
                seq.append(Y)
                z=np.array(seq)
                for j in range(1,m+1):
                    assert max(dist(z[j],z[j+1]))<=(s+2*r)/math.sqrt(beta)+1e-10
                for a,b in zip(z,z[1:]):
                    lk=logkin(a,b,beta)
                    lo=4.5*math.log(beta)-3*math.log(cU)-beta*np.sum(dist(a,b)**2)/2
                    assert lk>=lo-1e-10
                    stats['kinetic_steps']+=1
                log_integrand=sum(logkin(a,b,beta) for a,b in zip(z,z[1:]))-beta*(pot(X)+pot(Y))/2-beta*sum(pot(u) for u in z[1:-1])
                # all intermediate caps, normalized Haar probability; integrate uniform lower bound over them
                log_integral_diag=log_integrand+3*(m+1)*math.log(cap)
                cost=(1.5*(s+2*r)**2)*m+24*r*r*(m+1)+math.pi**2*B**2/2*beta**(1/3)+6*r*r+B**4*beta**(-1/3)
                lower=N*(4.5*math.log(beta)-3*math.log(cU))+3*(m+1)*math.log(caplo)-cost
                assert log_integral_diag>=lower-1e-9
                stats['max_log_integrand_bound_excess']=max(stats['max_log_integrand_bound_excess'],lower-log_integral_diag)
                stats['paths']+=1
    return stats

def variance_exact():
    # Arbitrary complex rational amplitudes, centered relative to true weights.
    accepted=0; allcases=0
    for _ in range(1200):
        # ensure C has >= 3/4 of probability; select six coordinates in C
        w=[F(rngf.randint(3,40)) for j in range(6)]+[F(rngf.randint(1,4)) for j in range(2)]
        z=sum(w);p=[a/z for a in w]
        fr=[F(rngf.randint(-20,20),7) for j in range(8)]
        fi=[F(rngf.randint(-20,20),11) for j in range(8)]
        mr=sum(x*y for x,y in zip(p,fr));mi=sum(x*y for x,y in zip(p,fi))
        fr=[x-mr for x in fr];fi=[x-mi for x in fi]
        energy=sum(p[j]*(fr[j]**2+fi[j]**2) for j in range(8))
        ec=sum(p[j]*(fr[j]**2+fi[j]**2) for j in range(6));pc=sum(p[:6]);mc2=sum(p[j]*fr[j] for j in range(6))**2+sum(p[j]*fi[j] for j in range(6))**2
        pair=sum(p[i]*p[j]*((fr[i]-fr[j])**2+(fi[i]-fi[j])**2)/2 for i,j in itertools.product(range(6),repeat=2))
        assert pair==pc*ec-mc2
        assert mc2<=(1-pc)*(energy-ec)
        allcases+=1
        if pc>=F(3,4) and ec>=F(3,4)*energy and energy>0:
            assert pair>=energy/2
            accepted+=1
    assert accepted>0
    return dict(exact_cases=allcases,localized_guard_cases=accepted)

def rare_trap():
    # Conditional mixing on C alone cannot control a rare mode outside C.
    out=[]
    for p in [.01,.0001,1e-6,1e-8]:
        pi=np.array([(1-p)/2,(1-p)/2,p]);Pi=np.tile(pi,(3,1));B=np.array([[.5,.5,0],[.5,.5,0],[0,0,1.]])
        T=(1-p)*B+p*Pi
        S=np.sqrt(pi[:,None]/pi[None,:])*T
        ev=np.linalg.eigvalsh(S)
        assert abs(ev[-2]-(1-p))<1e-12
        assert np.min(T[:2,:2]/pi[None,:2])>=1-1e-12
        out.append(dict(rare_mass=p,second_ratio=float(ev[-2]),cap_relative_kernel_min=float(np.min(T[:2,:2]/pi[None,:2]))))
    return out

def constants():
    d0=1.5*(s+2*r)**2+24*r*r+3*math.log(6*math.pi*cU)-9*math.log(r)
    C=math.pi/s*d0
    return dict(radius_factor=r,step_factor=s,asymptotic_tube_coefficient=C,one_step_log_cost=d0,
                scope='leading exponent coefficient in analytic lower bound; not exact tunneling action')

def abelian():
    out=[]
    for b in [16.,64.,256.,1024.,4096.,16384.]:
        gap=1-float(ive(1,b)/ive(0,b));out.append(dict(beta=b,gap=gap,beta_gap=b*gap,minus_log_gap_over_sqrt_beta=-math.log(gap)/math.sqrt(b)))
    return out

if __name__=='__main__':
    print(json.dumps(dict(status='PASS',tube=tube_checks(),variance=variance_exact(),rare_trap=rare_trap(),constants=constants(),abelian=abelian()),indent=2))
