"""ETD44 refinement: actual adjacent-center tubes and exact weighted cube form.
Pointwise quaternion checks and finite exact algebra only; not SU2^3 spectrum.
"""
import itertools,math,json
from fractions import Fraction as F
from random import Random
import numpy as np
from checks import I,axis,mul,expq,cap_sample,pot,R,dist,logkin,capmass,logz,cU

rf=Random(442)
r=.5;s=6.;B=3.
verts=list(itertools.product((-1,1),repeat=3))
adj=[(i,j) for i,x in enumerate(verts) for j,y in enumerate(verts) if sum(a!=b for a,b in zip(x,y))==1 and i<j]
pairs=[(x,y) for x in verts for y in verts if sum(a!=b for a,b in zip(x,y))<=1]

def tubes():
    npath=nmag=nstep=0;excess=-math.inf;lower_excess=-math.inf
    for beta in [16.,64.,256.,1024.,4096.]:
        h=beta**(-1/3);rad=r/math.sqrt(beta);m=math.ceil(math.pi*math.sqrt(beta)/s);N=m+2
        cap=capmass(rad);caplo=rad**3/(6*math.pi)
        for aa,bb in pairs:
            aa=np.array(aa);bb=np.array(bb);flip=aa!=bb
            for _ in range(4):
                left=aa[:,None]*I;right=bb[:,None]*I
                X=mul(left,cap_sample(B*h/3));Y=mul(right,cap_sample(B*h/3))
                assert R(X)<=B*h+1e-14 and R(Y)<=B*h+1e-14
                seq=[X]
                for j in range(m+1):
                    Z=mul(left,expq((flip*math.pi*j/m)[:,None]*axis));U=mul(Z,cap_sample(rad));seq.append(U)
                    # At least two unflipped links in each tube are near centers.
                    assert np.max(np.linalg.norm(U[~flip,1:],axis=-1))<=rad+1e-12
                    price=4*r*r+2*r**4/beta
                    actual=beta*pot(U);assert actual<=price+1e-10
                    excess=max(excess,actual-price);nmag+=1
                seq.append(Y);Z=np.array(seq)
                for j in range(1,m+1):
                    a=dist(Z[j],Z[j+1]);assert beta*np.sum(a*a)/2<=.5*(s+2*r)**2+4*r*r+1e-10;nstep+=1
                logweight=sum(logkin(a,b,beta) for a,b in zip(Z,Z[1:]))-beta*(pot(X)+pot(Y))/2-beta*sum(pot(u) for u in Z[1:-1])+3*(m+1)*math.log(cap)
                cost=(.5*(s+2*r)**2+4*r*r)*m+(4*r*r+2*r**4/beta)*(m+1)+math.pi**2*B**2/2*beta**(1/3)+6*r*r+B**4*beta**(-1/3)
                lower=N*(4.5*math.log(beta)-3*math.log(cU))+3*(m+1)*math.log(caplo)-cost
                assert logweight>=lower-1e-9;lower_excess=max(lower_excess,lower-logweight);npath+=1
    step_cost=.5*(s+2*r)**2+8*r*r+3*math.log(6*math.pi*cU)-9*math.log(r)
    return dict(paths=npath,magnetic_checks=nmag,interior_kinetic_checks=nstep,max_potential_excess=excess,max_lower_excess=lower_excess,leading_exponent_coefficient=math.pi/s*step_cost)

def exact_cube():
    # Equal center masses p/8 from exact center symmetry. Each center has
    # arbitrary (possibly different) internal conditional distribution/amplitudes.
    for _ in range(800):
        p=F(rf.randrange(1,100),100);w=p/8
        weights=[];means=[];vars=[];states=[]
        for i in range(8):
            q=F(rf.randrange(1,20),20);weights.append([q,1-q])
            z=[F(rf.randint(-20,20),7),F(rf.randint(-20,20),13)];states.append(z)
            m=sum(a*b for a,b in zip(weights[-1],z));means.append(m)
            vars.append(sum(a*(b-m)**2 for a,b in zip(weights[-1],z)))
        mean=sum(means)/8
        allform=8*w*w*(sum(vars)+sum((x-mean)**2 for x in means))
        restricted=w*w*(4*sum(vars)+sum((means[i]-means[j])**2 for i,j in adj))
        assert restricted>=allform/4
        # Direct half of the ordered integral, including same-well pairs.
        direct=F(0)
        for i,x in enumerate(verts):
            for j,y in enumerate(verts):
                if sum(a!=b for a,b in zip(x,y))<=1:
                    direct+=w*w*sum(weights[i][k]*weights[j][l]*(states[i][k]-states[j][l])**2/2 for k,l in itertools.product(range(2),repeat=2))
        assert direct==restricted
    # Exact cube characters, graph Dirichlet eigenvalues 2 |S|.
    for bits in itertools.product((0,1),repeat=3):
        f=[math.prod(x[i] for i in range(3) if bits[i]) for x in verts]
        for i,x in enumerate(verts):
            assert sum(f[i]-f[j] for j,y in enumerate(verts) if sum(a!=b for a,b in zip(x,y))==1)==2*sum(bits)*f[i]
    return dict(exact_variance_cases=800,exact_character_eigenvalue_checks=64)

if __name__=='__main__':print(json.dumps(dict(status='PASS',adjacent_tubes=tubes(),cube=exact_cube()),indent=2))
