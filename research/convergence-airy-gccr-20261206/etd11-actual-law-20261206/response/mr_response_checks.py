#!/usr/bin/env python3
"""ETD11 MR1--MR3 finite exact checks. Standard library; no MCMC/float gate."""
from fractions import Fraction as F
from math import factorial
from random import Random
import hashlib
import json
from pathlib import Path

ONE = (F(1), F(0), F(0), F(0))
QI = (F(0), F(1), F(0), F(0))
QJ = (F(0), F(0), F(1), F(0))
QK = (F(0), F(0), F(0), F(1))


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), F(0))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def qmul(a, b):
    c = cross(a[1:], b[1:])
    return (a[0]*b[0]-dot(a[1:], b[1:]),) + tuple(a[0]*b[k+1]+b[0]*a[k+1]+c[k] for k in range(3))


def qinv(a):
    return (a[0],) + tuple(-x for x in a[1:])


def product(*args):
    q = ONE
    for a in args:
        q = qmul(q, a)
    return q


def sphere(rng, dim):
    # Exact rational unit vector by inverse stereographic projection.
    v = [F(rng.randrange(-7, 8), rng.randrange(1, 8)) for _ in range(dim-1)]
    t = dot(v, v)
    ans = ((1-t)/(1+t),) + tuple(2*x/(1+t) for x in v)
    assert dot(ans, ans) == 1
    return ans


def rotated_axis(q, n):
    return product(q, (F(0),)+n, qinv(q))[1:]


def algebra_checks():
    rng = Random(20261206011)
    for _ in range(240):
        p, l = sphere(rng, 4), sphere(rng, 4)
        n, m = sphere(rng, 3), sphere(rng, 3)
        c, s = sphere(rng, 2)
        gp, gm = (c,)+tuple(s*x for x in n), (c,)+tuple(-s*x for x in n)
        wp = product(gp,p,l,qinv(gp),qinv(l))[0]
        wm = product(gm,p,l,qinv(gm),qinv(l))[0]
        a = qmul(p,l)[1:]
        ell = l[1:]
        rhs = 2*s*s*(dot(a,ell)-dot(a,n)*dot(ell,n))
        assert p[0]-(wp+wm)/2 == rhs
        # MR1 single-face signed error, checked by squaring, no sqrt rounding.
        for eta in (-1,1):
            delta = 1-eta*p[0]
            e = dot(ell,ell)-dot(ell,n)**2
            error = eta*(p[0]-(wp+wm)/2)-2*s*s*e
            assert error*error <= 8*s**4*delta*e
        hp, hm = (c,)+tuple(s*x for x in m), (c,)+tuple(-s*x for x in m)
        wlp = product(gp,p,qinv(hp))[0]
        wlm = product(gm,p,qinv(hm))[0]
        d0 = 1-dot(n,m)
        rhs2 = s*s*(p[0]*d0-dot(p[1:],cross(m,n)))
        assert p[0]-(wlp+wlm)/2 == rhs2
        diff = tuple(x-y for x,y in zip(n,m))
        e2 = dot(diff,diff)
        assert d0*d0+dot(cross(m,n),cross(m,n)) == e2
        for eta in (-1,1):
            delta = 1-eta*p[0]
            error = eta*(p[0]-(wlp+wlm)/2)-s*s*e2/2
            assert error*error <= 2*s**4*delta*e2
    return 240


def lattice_flat_checks():
    # Three spatial coordinates named 0,1,3 in the paper, array axes 0,1,2 here.
    count = 0
    for sizes in ((2,2,2),(3,4,2),(4,3,3)):
        n0,n1,n3 = sizes
        vertices = [(x,y,z) for x in range(n0) for y in range(n1) for z in range(n3)]
        def shift(v, mu):
            w=list(v);w[mu]=(w[mu]+1)%sizes[mu];return tuple(w)
        links = {(v,mu):(QI if mu==0 and v[0]==n0-1 else QJ if mu==1 and v[1]==n1-1 else ONE) for v in vertices for mu in range(3)}
        def face(ll,v,mu,nu):
            return product(ll[v,mu],ll[shift(v,mu),nu],qinv(ll[shift(v,nu),mu]),qinv(ll[v,nu]))
        for v in vertices:
            for mu,nu in ((0,1),(0,2),(1,2)):
                eta = -1 if (mu,nu)==(0,1) and v[0]==n0-1 and v[1]==n1-1 else 1
                assert face(links,v,mu,nu) == tuple(eta*x for x in ONE)
                count += 1
        for axis in (QI,QJ,QK,(F(0),F(1,3),F(2,3),F(2,3))):
            ll=dict(links)
            for v in vertices:
                if v[2]==n3-1:
                    ll[v,2]=qmul(axis,ll[v,2])
            delta=F(0)
            for v in vertices:
                for mu,nu in ((0,1),(0,2),(1,2)):
                    eta = -1 if (mu,nu)==(0,1) and v[0]==n0-1 and v[1]==n1-1 else 1
                    delta += eta*(face(links,v,mu,nu)[0]-face(ll,v,mu,nu)[0])
            expected=2*(n1*(1-axis[1]**2)+n0*(1-axis[2]**2))
            assert delta==expected
            assert delta>=2*min(n0,n1)
        # Arbitrary local rational axes, exact flat original action = E_ad/2.
        rng=Random(100*n0+10*n1+n3)
        axes={(x,y):sphere(rng,3) for x in range(n0) for y in range(n1)}
        ll=dict(links)
        for v in vertices:
            if v[2]==n3-1:
                ll[v,2]=qmul((F(0),)+axes[v[:2]],ll[v,2])
        delta=F(0)
        energy=F(0)
        for x in range(n0):
            for y in range(n1):
                v=(x,y,n3-1)
                for mu in (0,1):
                    delta += 1-face(ll,v,mu,2)[0]
                    dest=shift(v,mu)
                    transported=rotated_axis(links[v,mu],axes[dest[:2]])
                    diff=tuple(a-b for a,b in zip(axes[x,y],transported))
                    energy+=dot(diff,diff)
        assert delta==energy/2
    return count


def laplacian(n0,n1,sign0,sign1):
    nv=n0*n1
    a=[[F(0) for _ in range(nv)] for _ in range(nv)]
    def idx(x,y):return x*n1+y
    for x in range(n0):
        for y in range(n1):
            u=idx(x,y)
            for mu in (0,1):
                xx,yy=((x+1)%n0,y) if mu==0 else (x,(y+1)%n1)
                v=idx(xx,yy)
                s=sign0 if mu==0 and x==n0-1 else sign1 if mu==1 and y==n1-1 else 1
                a[u][u]+=1;a[v][v]+=1;a[u][v]-=s;a[v][u]-=s
    return a


def psd_exact(a):
    # Exact Schur-complement elimination; a zero diagonal in PSD must have zero row.
    b=[r[:] for r in a]
    n=len(b)
    for k in range(n):
        assert b[k][k]>=0
        if b[k][k]==0:
            assert all(b[k][j]==0 for j in range(k,n))
            continue
        p=b[k][k]
        for i in range(k+1,n):
            for j in range(i,n):
                b[i][j]-=b[i][k]*b[k][j]/p
                b[j][i]=b[i][j]
    return True


def spectrum_checks():
    out=[]
    for n0,n1,lam in ((2,2,2),(2,3,1),(3,2,1),(3,3,1)):
        for signs in ((1,-1),(-1,1),(-1,-1)):
            a=laplacian(n0,n1,*signs)
            for i in range(len(a)):a[i][i]-=lam
            assert psd_exact(a)
        out.append({'shape':[n0,n1],'exact_common_lambda_lower':lam})
    # Section numerator norm and derivative identities, rational unit-circle inputs.
    rng=Random(60211)
    for _ in range(120):
        cu,su=sphere(rng,2);cv,sv=sphere(rng,2)
        v=(cv,cu,su*sv)
        du=(F(0),-su,cu*sv);dv=(-sv,F(0),su*cv)
        assert dot(v,v)==1+cu*cu*cv*cv
        assert dot(du,du)<=1 and dot(dv,dv)<=1
    return out


def bessel_interval(d,x,terms=48):
    x=F(x)
    term=(x/2)**d/F(factorial(d))
    s=term
    for k in range(1,terms+1):
        term*=x*x/F(4*k*(k+d))
        s+=term
    nextterm=term*x*x/F(4*(terms+1)*(terms+1+d))
    ratio=x*x/F(4*(terms+2)*(terms+2+d))
    assert ratio<1
    return s,s+nextterm/(1-ratio)


def rational_upper_decimal(q,digits=12):
    scale=10**digits
    n=(q.numerator*scale+q.denominator-1)//q.denominator
    return str(n//scale)+'.'+str(n%scale).zfill(digits)


def heat_checks():
    # At beta=2, I1(2)<2 by a rational series interval.
    i1lo,i1hi=bessel_interval(1,2)
    assert i1hi<2
    witness=[]
    for n,d in ((1,100),(2,200),(8,1024)):
        # e^A > 2^floor(A), I_d(2)>=1/d!, I1(2)<2.
        exponent=(d*d-1)//8
        assert 2**exponent > (2*factorial(d))**n
        witness.append({'beta':2,'n':n,'d':d,'t':1,'inverse_heat_coefficient_strictly_greater_than_one':True})
    i2lo,i2hi=bessel_interval(2,2)
    j1lo,j1hi=bessel_interval(1,4)
    c2upper=i2hi/i1lo
    aupper=j1hi/(2*i1lo*i1lo)-1
    assert 0<c2upper<1 and aupper>0
    bounds=[]
    for n in (8,12,16):
        eps=c2upper**(n-2)*aupper
        assert eps<1
        # Use integer ceilings only for human-readable outward-rounding output.
        bounds.append({'beta':2,'n':n,'epsilon_upper_decimal':rational_upper_decimal(eps),'exact_rational_accept':True})
    return witness,bounds


def main():
    result={
        'baseline':'77edb4232bcd94bec19a7022147ae99233cd4fc2',
        'evidence':'EXACT-FINITE-CHECK; analytic proofs separately PROVED-DRAFT',
        'random_rational_algebra_cases':algebra_checks(),
        'original_twisted_Wilson_flat_faces':lattice_flat_checks(),
        'twisted_laplacian_exact_PSD':spectrum_checks(),
    }
    result['inverse_heat_exact_witnesses'],result['electric_minorant_certificates']=heat_checks()
    result['all_passed']=True
    result['checker_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
