"""Orthogonality, conditional link geometry and late projected fractions."""
from fractions import Fraction as Q
from itertools import product
import numpy as np
import json


def geometry():
    # Directions x,y,z,t. Identify all selected z links and count plaquette incidences.
    count=nlinks=pairs=0
    for lengths in product((4,6),repeat=4):
        # Test the target plaquette with y and z as its two axes.
        def add(x,axis,n):
            y=list(x)
            y[axis]=(y[axis]+n)%lengths[axis]
            return tuple(y)
        zero=(0,0,0,0)
        faces=[(zero,1),(zero,2),(add(zero,1,1),2),(add(zero,2,1),1)]
        for x,axis in faces:
            others=[add(x,j,m) for j in range(4) if j!=axis for m in (-1,1)
                    if (add(x,j,m),axis) not in faces]
            assert len(set(others))==5
            for i,u in enumerate(others):
                for v in others[:i]:
                    assert all(add(u,j,m)!=v for j in range(4) if j!=axis for m in (-1,1))
                    pairs+=1
        selected=set()
        for x,z,t in product(range(lengths[0]),range(lengths[2]),range(lengths[3])):
            for y in (0,2):
                key=(x,y+(x+t)%2,z,t)
                assert key not in selected
                for j in (0,1,3):
                    assert all(add(key,j,k) not in selected for k in (-1,1))
                selected.add(key)
        nlinks+=len(selected)
        count+=1
    return dict(boxes=count,middle_link_pairs=pairs,selected_z=nlinks)


def signs():
    # Direct rational controls on the finite observation budget.
    count=0
    for n in range(1,14):
        for i in range(101):
            x=Q(i,100)
            assert (1-x*x)*sum(x**(2*j) for j in range(n))==1-x**(2*n)
            assert (1-x**(2*n))/(1+x)**2<=n*(1-x)/(1+x)
            count+=1
    return count


def gaussian(mix,nodes):
    # Positive quadrature of the infinite-y measure, evaluated on the log scale.
    theta=np.arange(1,nodes,dtype=float)*np.pi/nodes
    u=2-2*np.cos(theta)
    j=np.arange(1,257 if mix else 2,dtype=float)[:,None]
    x=u+1/(j*j)
    energies=2*np.arcsinh(np.sqrt(x)/2)
    weights=2.**(-j)*np.sin(theta)**2*(6+u)/np.sqrt(x*(4+x))
    weights/=weights.sum()
    out=[]
    for n in (1,2,8,32,128,512,2048,8192):
        a=np.exp(-n*(energies-energies.min()))
        p=(weights*a).sum()**2/(weights*a*a).sum()
        q=(weights*a*a*np.exp(-energies)).sum()/(weights*a*a).sum()
        out.append([n,float(p),float(q)])
    return out


def blocks():
    rng=np.random.default_rng(571369)
    worst=0
    for _ in range(128):
        n=9
        p=rng.uniform(.001,.999,n)
        F=rng.normal(size=(n,4))
        C=np.linalg.eigvalsh(F.T@(((1+p)/(1-p))[:,None]*F))[-1]
        m=rng.normal(size=n)
        for r in (1,3,15):
            l=sum(np.linalg.norm(F.T@(p**j*m))**2 for j in range(r))
            u=C*(((1-p**(2*r))/(1+p)**2)@(m*m))
            assert l<=u+1e-12
            worst=max(worst,float(l/u))
    return float('%.9g'%worst)


def run():
    cases=[]
    for mix in (False,True):
        a,b=gaussian(mix,8192),gaussian(mix,16384)
        assert np.max(abs(np.array(a)-np.array(b)))<5e-12
        assert np.max(abs(np.array(a)/np.array(b)-1))<2e-8
        cases.append([[n,float('%.9g'%p),float('%.9g'%q)] for n,p,q in b])
    assert cases[0][-1][1]<1e-4 and cases[1][-1][1]<1e-7
    return dict(geometry=geometry(),rational=signs(),blocks=384,max_ratio=blocks(),
                labels=['n','linear_fraction','next_ratio'],gapped=cases[0],gapless=cases[1])


if __name__=='__main__':print(json.dumps(run(),indent=2))
