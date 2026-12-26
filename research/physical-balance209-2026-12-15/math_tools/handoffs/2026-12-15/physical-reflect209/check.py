"""EV finite checks. No generated files, no original-chain samples."""
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import math
import os
import re
import subprocess
import sys

for variable in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[variable] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Missing read-only Mathlib cache')
    path = HERE / 'Audit.lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.M)
    checks = re.findall(r"'Reflect209\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    checks.extend((n, '') for n in re.findall(
        r"'Reflect209\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(set(names)) == len(checks) == 55
    assert sorted(names) == sorted(n for n, _ in checks)
    assert all(not ax or set(ax.split(', ')) <=
               {'propext', 'Classical.choice', 'Quot.sound'} for n, ax in checks)
    print('EV Lean declarations', len(names))



def close(a, b, tol=5e-10):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def bounded(a, b, tol=5.e-10):
    assert np.all(np.asarray(a) <= np.asarray(b) + tol*(1+np.abs(b))), (a,b)


def marginal(p, indices):
    return p.sum(axis=tuple(i for i in range(p.ndim) if i not in indices), keepdims=True)


def information(table, exact=False):
    cache = {}
    def m(x):
        key = tuple(sorted(x))
        if key not in cache:
            mass = marginal(table, key)
            cache[key] = mass if exact else np.log(mass)
        return cache[key]
    def info(x, y, z=()):
        if exact:
            return m(x+y+z)*m(z)/(m(x+z)*m(y+z))
        return m(x+y+z)+m(z)-m(x+z)-m(y+z)
    return info


A,C = (0,1,2),(3,4,5)
D0,D1 = (6,7),(8,9)
D,G = D0+D1,(10,11)
U,V = (0,2),(3,5)


def four_terms(func):
    return [func(a,c,x,y) for a,c in ((A,C),(C,A))
            for x,y in ((G[:1],G[1:]),(G[1:],G[:1]))]


def exact_corners():
    cells = tails = 0
    # Products of density ratios, without any rounded logarithm.
    for seed in range(6):
        dims = (2,)*6+(2,1,1,2)+(2,2)
        prodn = math.prod(dims)
        t = [Q(1+(i**2+3*i+17*seed+seed*i**3) % 61) for i in range(prodn)]
        r = information(np.array(t, dtype=object).reshape(dims), exact=True)
        total = r(A,C,D+G)
        s = (total*r(G[:1],G[1:],D+A+C)/(r(A,C,D)*r(G[:1],G[1:],D)))**2
        for a in (A,C):
            for x in (G[:1],G[1:]):
                s = s*r(a,x,D)
        raw = four_terms(lambda a,c,x,y: r(a,x,c+y+D))
        assert np.array_equal(s, math.prod(raw))
        cells += prodn
        for a,c in ((A,C),(C,A)):
            rim = (c[0],c[2])
            for i in (0,1):
                x,y = (G[i],),(G[1-i],)
                arm = (a[2-2*i],)
                moving = (a[2*i],a[1])
                k = r(arm,x,c+D+y)
                assert np.array_equal(r(a,x,c+y+D),k*r(moving,x,c+D+y+arm))
                z = rim+D+y
                alt = r(arm,x,z)*r(arm,(c[1],),z+x)/r(arm,(c[1],),z)
                assert np.all(alt == k)
                tails += prodn
    print("EV four-corner / cropped-tail rational entries", cells,tails)


def crop_check(p):
    i = information(p)
    raw = sum(four_terms(lambda a,c,x,y: i(a,x,D+y+c)))
    u,v,w = i(A,C,D+G),i(A,C,D),i(G[:1],G[1:],D)
    joint = i(G[:1],G[1:],D+A+C)
    singles = sum(i(a,x,D) for a in (A,C) for x in (G[:1],G[1:]))
    close(raw, 2*(u-v-w+joint)+singles)
    left,right = A+(6,8),C+(7,9)
    low,high = (0,3,10)+D0,(2,5,11)+D1
    jx,jt = i(left,right).max(), i(low,high).max()
    loss = score = 0
    for a,c in ((A,C),(C,A)):
        end,other = (a[0],a[2]),(c[0],c[2])
        core = (c[1],)
        charged = []
        for j in (0,1):
            x,y = (G[j],),(G[1-j],)
            tail = (a[2-2*j],)
            loss = loss + i(x,tail,D+c+y)
            score = score + i(x,(a[2*j],a[1]),D+c+y+tail)
            charged.append(i(tail,core,D+G+other))
            t = i(x,tail,D+other+y)
            bounded((p*np.exp(t/2)).sum(), math.exp(jt/2))
        ve = i(end,core,D+G+other)
        close(sum(charged), ve+i(end[:1],end[-1:],D+G+other)-
              i(end[:1],end[-1:],D+G+c))
    close(raw,score+loss)
    z = D+G
    close(u,i(U,V,z)+i(U,(4,),z+V)+i((1,),V,z+U)+i((1,),(4,),z+U+V))
    bounded((p*np.exp((2*u-raw-2*jx-2*jt)/14)).sum(),1.)
    bounded((p*np.exp((loss-u-6*jt)/20)).sum(),1.)
    bounded((p*np.exp((u-score-2*jx-8*jt)/34)).sum(),1.)
    return score


def exact_swap():
    count = powers = 0
    for m,n,k in product(range(2,6),range(2,6),range(1,10)):
        size = m*n
        f = np.array([Q(1+(17*x+7*x*x+13*k+k*x*x*x)%37)
                      for x in range(size)],dtype=object).reshape(m,n)
        p = f/f.sum()
        u,v = p.sum(axis=1), p.sum(axis=0)
        k0 = p/np.outer(u,v)
        row = np.array([Q(x+2,k+5) for x in range(m)],dtype=object)
        col = np.array([Q(y+k,7) for y in range(n)],dtype=object)
        h = f*np.outer(row,col)
        for x in range(m):
            pos = neg = cross = 0
            for y,a,b in product(range(n),range(m),range(n)):
                rat = (h[x,y]*h[a,b])/(h[x,b]*h[a,y])
                assert rat == (k0[x,y]*k0[a,b])/(k0[x,b]*k0[a,y])
                real = p[x,y]*p[a,b]/u[x]
                null = p[x,b]*p[a,y]/u[x]
                assert real == rat*null
                cross += real*k0[x,b]
                if rat >= 3:
                    pos += real
                    neg += null
                count += 1
            assert 3*neg <= pos <= 1 and cross == 1
            for j in (1,2,3,11):
                assert 1-(1-neg)**j <= j*neg
                powers += 1
    print("EV normalized swap / repeated trials rational entries",count,powers)


def matrix_swap(p):
    # Last two indices are the moving short end and one gap. Earlier
    # coordinates are held fixed. The first root stays visible.
    u,v = p.sum(-1),p.sum(-2)
    k = np.log(p)-np.log(u[...,None])-np.log(v[...,None,:])
    r = p[..., :, :, None,None]*p[...,None,None,:,:]
    swapped = r.swapaxes(-1,-3)
    d = np.log(r)-np.log(swapped)
    close(d,k[..., :, :,None,None]+k[...,None,None,:,:]-
          k[..., :,None,None,:]-k[...,None,:, :,None].swapaxes(-2,-3))
    # Condition on the first endpoint only. The expected log exchange is
    # the average of row-by-row Jeffreys divergences.
    post = p/u[...,None]
    jeff = ((post[..., :,None,:]-post[...,None,:,:])*
            (np.log(post[..., :,None,:])-np.log(post[...,None,:,:]))).sum(-1)
    close((r*d).sum((-1,-2,-3))/u,(u[...,None,:]*jeff).sum(-1))
    close((r*np.exp(-d)).sum((-1,-2,-3))/u,1.)
    return d


def transfer(width, spatial, temporal):
    spins = np.array(list(product((-1,1),repeat=width)))
    b = (spins == np.roll(spins,1,axis=1)).sum(1)
    weights = spatial**(.5*b)
    vertical = (spins[:,None,:]==spins[None,:,:]).sum(-1)
    return spins, np.outer(weights,weights)*temporal**vertical


def spin_torus(sx,st):
    # A 4 by 8 torus. Time transfer width 4. The reverse-axis full
    # transfer has width 8, without changing the free-energy subtraction.
    spins, v = transfer(4,sx,st)
    _,vx = transfer(8,st,sx)
    kt = np.trace(np.linalg.matrix_power(v,8))
    kx = np.trace(np.linalg.matrix_power(vx,4))
    close(kt,kx)
    assert np.linalg.eigvalsh(v)[0]>0
    # t=1,2,4,6,7. The unobserved spins at t=0,3,5 are integrated.
    def projector(cols):
        val = (spins[:,cols] > 0).astype(int)
        return np.eye(2**len(cols))[val@(2**np.arange(len(cols)-1,-1,-1))].T
    z = v@v
    d = projector([1,2,3])
    e = projector([1,3])
    # Multiply the sliced kernels with free intermediate spin values.
    nodes = [(d,v),(e,z),(e,z),(e,v),(d,z)]
    r = np.eye(len(v))
    for mask,step in nodes:
        r = (r[...,None,:,:]*mask[:,None,:])@step
    tab = np.trace(r,axis1=-2,axis2=-1).reshape((2,)*12)/kt
    # observation order [(D0L,G0,D0R),(A0,C0),(Am,Cm),(A1,C1),(D1L,G1,D1R)]
    p = tab.transpose(3,5,7,4,6,8,0,2,9,11,1,10)
    close(p.sum(),1.)
    for perm in ((3,4,5,0,1,2,7,6,9,8,10,11),(2,1,0,5,4,3,8,9,6,7,11,10)):
        close(p,p.transpose(perm))
    return p


def mirror_checks():
    masks=0
    dual=0
    for sx,st in product((1.1,1.8,2.7,4.),(1.15,1.75,2.8)):
        p=spin_torus(sx,st)
        score = crop_check(p)
        i = information(p)
        target = i((0,1),(10,),D+C+(2,11))
        y = (2,3,4,5,6,7,8,9,11)
        rows = p.transpose(y+(0,1,10)).reshape(-1,4,2)
        m = rows.sum((1,2))
        cond = rows/m[:,None,None]
        delta = matrix_swap(cond)
        grid = np.indices(p.shape)
        corners = [2*grid[a]+grid[d] for a,d in ((0,6),(2,8),(3,7),(5,9))]
        for j in range(16):
            flags = [(j>>k)&1 for k in corners]
            x = (p*flags[0]).sum()
            pair = (p*flags[0]*flags[1]).sum()
            together = (p*math.prod(flags)).sum()
            bounded(x*x,pair)
            bounded(pair**2,together)
            masks += 1
            for b in (.001,.05,.25):
                below = (p*(score <= 4*b)).sum()
                win = (p*flags[0]*(target>b)).sum()
                bounded(x**4,4*win+below)
                ev = flags[0].transpose(y+(0,1,10)).reshape(-1,4,2)
                assert np.array_equal(ev[:,:,0],ev[:,:,1])
                r = rows[:,:,:,None,None]*cond[:,None,None,:,:]
                alt = r.swapaxes(-1,-3)
                a = (ev[:,:,:,None,None]*r*(delta>b)).sum()
                c = (ev[:,:,:,None,None]*alt*(delta>b)).sum()
                bounded(c*math.exp(b),a)
                dual += 1
    print("EV dual-axis tori, four reflected masks, conditional null tests",12,masks,dual)


def twisted_checks():
    rng=np.random.default_rng(209)
    randoms = swaps = 0
    for j in range(48):
        p=np.exp(rng.normal(0,.5+.05*j,(2,)*12))
        p/=p.sum()
        crop_check(p)
        randoms += p.size
        q=np.exp(rng.normal(0,1,(7,4,5)))
        q/=q.sum((1,2))[:,None,None]
        swaps+=matrix_swap(q).size
    print("EV general positive tables, cropped and exchanged cells",randoms,swaps)


def reverse_tests():
    # Strictly positive parity table. Given both rails, the paired endpoints
    # are informative. Giving only one leaves independent endpoints.
    count = 0
    for n in range(2,23):
        a,c,x,y=np.indices((n,)*4)
        for joint in (True,False):
            rel = (x+y-a-c)%n==0 if joint else (((x-a-c)%n==0)*.5+((y-a-c)%n==0)*.5)
            eps=1/n**2
            p=(eps+(1-eps)*n*rel)/n**4
            close(p.sum(),1.)
            info=information(p)
            outer=info((0,),(1,),(2,3))
            if joint:
                close(info((0,),(1,),(3,)),0)
                close(info((2,),(0,),(1,)),0)
                close(info((2,),(0,),(1,3)),outer)
            else:
                hit=(p*(info((2,),(0,),(1,3))>.25*math.log(n))).sum()
                if n>=14:
                    assert .43<hit<.6
                    assert (p*(outer>.4*math.log(n))).sum()>.96
            count +=1
    # If the return path contributes the reciprocal table, the open and
    # true likelihoods can move in opposite ways.
    for u in (3,9,27):
        m=np.array([[u,1],[1,u]],float)
        h=m**-1
        close((m*h)/np.sum(m*h),np.full((2,2),.25))
        assert (m[0,0]*m[1,1])/(m[1,0]*m[0,1])==u**2
    print("EV parity/hidden-choice and exterior counterchecks",count,3)


def transfer_change():
    # Nonconstant Perron density. No replacement of the complement by an
    # independently normalized kernel. All entries here are rational.
    cells=0
    for n in (2,3,5):
        pi = np.array([Q(i+1,n*(n+1)//2) for i in range(n)],dtype=object)
        for theta in (Q(1,5),Q(4,5),Q(19,20)):
            M=np.array([[theta*(j==i)+(1-theta)*pi[j] for j in range(n)]
                        for i in range(n)],dtype=object)
            for l,g in product((1,2,4),(1,3,5)):
                b = np.linalg.matrix_power(M,l)
                c = np.linalg.matrix_power(M,g)
                p = pi[:,None]*b
                z = np.trace(b@c)
                circle = b*c.T/z
                assert p.sum()==circle.sum()==1
                k = c.T/pi[:,None]
                assert np.all(circle == p*k/z)
                assert np.sum(p*p/np.outer(pi,pi))==np.trace(b@b)
                for e in (Q(1,4),Q(1,2),Q(3,4)):
                    loss = p[k<e].sum()
                    cap = np.outer(pi,pi)[k<e].sum()*np.trace(b@b)
                    assert loss*loss<=cap
                cells += n*n
    print("EV return normalization and same-component comparisons",cells)


def spherical_heat():
    # One SU(2) edge with an actual nonlinear external force. The scalar
    # part v of a Haar quaternion has density 2 sqrt(1-v²)/pi on [-1,1].
    # Chebyshev U_l are zonal modes and the positive eigenvalue is l(l+2).
    size = 192
    t = np.arange(1,size+1)*math.pi/(size+1)
    v = np.cos(t)
    weights = (2/(size+1))*np.sin(t)**2
    L = np.arange(48)
    eig=L*(L+2)
    modes = np.sin((L[:,None]+1)*t)/np.sin(t)
    deriv = (np.cos(t)*modes-(L[:,None]+1)*np.cos((L[:,None]+1)*t))/np.sin(t)**2
    close((modes*weights)@modes.T,np.eye(len(L)))
    knots,quadrature=np.polynomial.legendre.leggauss(48)
    def entropy(p,w):
        q=w@p
        return np.sum(w[:,None]*p*np.log(p/q)*weights)
    steps = 0
    for strength,frac in product((.25,1.,2.25,4.),(.15,.5,.77)):
        data=np.exp(np.array([[strength],[-strength]])*v)
        data/=data@weights[:,None]
        w=np.array([frac,1-frac])
        coeff=(data*weights)@modes.T
        close(coeff@modes,data,1.e-11)
        def at(s):
            coeffs=coeff*np.exp(-s*eig)
            f=coeffs@modes
            y=coeffs@deriv
            mean=w@f
            signal=y/f-(w@y)/mean
            fisher=np.sum(w[:,None]*f*signal**2*(1-v**2)*weights)
            return entropy(f,w),fisher
        d0=entropy(data,w)
        for tau in (.3,.7,1.,1.8):
            integral=0.
            grid = [0.,.025,.15,(.15+tau)/2,tau]
            for start,stop in zip(grid,grid[1:]):
                for knot,q in zip(knots,quadrature):
                    integral+=.5*(stop-start)*q*at(.5*(start+stop+(stop-start)*knot))[1]
                    steps +=1
            tail=at(tau)[0]
            close(integral+tail,d0,1.e-10)
            if tau >= 1:
                bounded(tail,d0*.25)
                bounded(.75*d0,integral)
                r=math.exp(-3*tau)
                bounded((1+r)/(1-r)**3-1,.25)
    r=Q(1,20)
    assert (1+r)/(1-r)**3 < Q(5,4)
    assert sum(Q(3**k,math.factorial(k)) for k in range(9))>20
    print("EV SU(2) one-edge entropy/Fisher, cutoffs, quadrature nodes",12,48,steps)


def erased_bits():
    # Exact coefficients of the beta integral, versus the independently
    # differentiated finite expectation for a random erasure mask.
    rng=np.random.default_rng(972)
    cases=0
    for n in range(1,10):
        axes=tuple(range(n))
        weights=rng.random((2,)*(n+1))+.1
        weights/=weights.sum()
        info=information(weights)
        cost={key: (weights*info(key,(n,))).sum()
              for m in range(n+1) for key in combinations(axes,m)}
        nodes,q=np.polynomial.legendre.leggauss(n+1)
        c=0.
        for key,fval in cost.items():
            m=len(key)
            if m==n:
                continue
            exact=Q(math.factorial(m)*math.factorial(n-1-m),math.factorial(n))
            coeff=(q*((1+nodes)/2)**m*((1-nodes)/2)**(n-1-m)).sum()/2
            assert exact*n*math.comb(n-1,m)==1
            close(coeff,float(exact))
            for j in axes:
                if j in key:
                    continue
                nxt=tuple(sorted(key+(j,)))
                inc=(weights*info((j,),(n,),key)).sum()
                close(inc,cost[nxt]-fval)
                c+=inc*coeff
                cases+=1
        close(c,cost[axes])
    print("EV randomized one-edge prefix comparisons",cases)



def mixed_heat():
    # S^3 x S^3 x S^3. Scalar coordinates under Haar, smooth positive
    # hidden-spin mixture (1+a*h*u)(1+b*h*v*w), h uniform on {-1,1}.
    # The two factors have zero mixed log Hessian at fixed h.
    k=np.arange(1,161,dtype=float)
    c=np.array([float(Q(math.comb(2*j,j),(j+1)*4**j)) for j in range(len(k)+1)])
    dcoef=c[1:]**3/(2*k*(2*k-1))
    hcoef=4*k*(2*k-1)*(c[:-1]-c[1:])**2*c[1:]
    close(hcoef,18*(2*k)**2*dcoef,2e-14)
    assert (1+Q(1,400))/(1-Q(1,400))**3 < Q(11,10)
    knots,weights=np.polynomial.legendre.leggauss(64)
    steps=npost=0
    for a,b in ((.4,.7),(.9,.8),(.9,.98)):
        rho=a*b
        def entropy(s,t):
            return dcoef@((rho*math.exp(-3*s-6*t))**(2*k))
        rectangle=entropy(0,0)-entropy(1,0)-entropy(0,2)+entropy(1,2)
        bounded(9*entropy(0,0)/16,rectangle)
        bounded(rectangle,entropy(0,0))
        # Independently integrate the force covariance squared series.
        r=rho*np.exp(-1.5*(1+knots[:,None])-6*(1+knots[None,:]))
        sm=(.5*weights)@np.polynomial.polynomial.polyval(r**2,np.r_[0.,hcoef])@weights
        close(rectangle,sm,5e-11)
        steps+=r.size
        h=np.array([-1.,1.])
        for u,v,w,s,t in product((-.91,.2,.81),(-.6,.4),(-.9,.5),(.0,.1,.9),(.0,.2,1.9)):
            alpha=a*math.exp(-3*s)
            gamma=b*math.exp(-6*t)
            post=(1+alpha*h*u)*(1+gamma*h*v*w)
            post/=post.sum()
            left=alpha*h/(1+alpha*h*u)
            right=gamma*h*w/(1+gamma*h*v*w)
            cov=post@(left*right)-(post@left)*(post@right)
            close(cov,alpha*gamma*w/(1+alpha*gamma*u*v*w)**2)
            pair=np.outer(post,post)*(left[:,None]-left)*(right[:,None]-right)
            close(pair.sum()**2/4,cov**2)
            npost+=1
    print("EV paired spherical heat rectangle nodes / hidden posteriors",steps,npost)


def erased_pairs():
    rng=np.random.default_rng(5920)
    def masks(group):
        n=len(group)
        for i,active in enumerate(group):
            others=group[:i]+group[i+1:]
            for size in range(n):
                for subset in combinations(others,size):
                    yield active,sum(subset,()),Q(1,n*math.comb(n-1,size))
    cases=0
    for n,m in product(range(1,5),range(1,4)):
        ends=[(i,) for i in range(n)]
        gaps=[(n+2*i,n+2*i+1) for i in range(m)]
        z=(n+2*m,)
        w=rng.random((2,)*(n+2*m+1))+.07
        w/=w.sum()
        I=information(w)
        goal=marginal(w*I(sum(ends,()),sum(gaps,()),z),z)
        total=0.
        for e,l,u in masks(ends):
            for f,r,v in masks(gaps):
                total=total+float(u*v)*marginal(w*I(e,f,z+l+r),z)
                cases+=1
        close(total,goal)
    print("EV two random prefixes, paired slots",cases)


def rp_parity():
    # Coordinate order a0,c0,l0,r0,a1,c1,l1,r1. The two reflections
    # both yield Gram matrices of a constant plus a congruence delta.
    for n in range(2,5):
        a,c,l,r,b,d,m,s=np.indices((n,)*8)
        p=(1/n**2+(1-1/n**2)*n*((a+l-c-r-b-m+d+s)%n==0))/n**8
        close(p.sum(),1.)
        for axes in ((0,2,4,6,1,3,5,7),tuple(range(8))):
            gram=p.transpose(axes).reshape(n**4,n**4)
            close(gram,gram.T)
            bounded(0,np.linalg.eigvalsh(gram)[0])
        I=information(p)
        both=I((0,4),(1,5),(2,3,6,7))
        close(both,I((0,4),(2,3),(1,5,6,7)))
        close(I((0,4),(2,3),(1,5)),0)
        close(I((0,4),(1,5),(2,3)),0)
        assert (p*both).sum() > .3*math.log(n)
    print("EV positive two-axis reflection parity tables",3)



def noisy_trials():
    rng=np.random.default_rng(129)
    cases=0
    for _ in range(32):
        x,y,z,a,b,c=[(i,) for i in range(6)]
        src=np.exp(rng.normal(0,1.5,(2,)*3))
        src/=src.sum()
        p=src[...,None,None,None]
        for j in range(3):
            ch=rng.random((2,2))+.04
            ch/=ch.sum(1)[:,None]
            p=p*ch.reshape(tuple(2 if i in (j,j+3) else 1 for i in range(6)))
        I=information(p)
        first=I(x,y,z+a)
        second=I(y,a,z+b)
        third=I(z,a,b+c)
        fourth=I(z,a,c)
        budget=I(z,a+b,c)
        close(I(x,y,z)-I(a,b,c),first+second+third-fourth)
        for part in (first,second,third,fourth):
            close((p*np.exp(-part)).sum(),1.)
            bounded(0,(p*part).sum())
        bounded((p*third).sum(),(p*budget).sum())
        bounded((p*fourth).sum(),(p*budget).sum())
        cases+=p.size
    print("EV noisy data and noisy conditioning, pointwise tests",cases)


def controls():
    for y in (2,4,8):
        for x in (y,2*y,4*y,8*y,16*y,32*y):
            seq=[2*y*n/x*math.asinh(math.sin(math.pi/n)) for n in (16,32,64,128,256,512)]
            assert seq==sorted(seq)
            close(seq[-1],2*math.pi*y/x,1.e-4)
            assert 3*2*len(seq)==36
        for n in (8,16,32,64):
            assert y/2**(n+1)<y/2**n
    for n in (5,10,20,40,80,160):
        rotor=np.arange(-n,n+1,dtype=float)
        w=np.exp(-rotor**2/n**2)
        assert w.sum()**2/(w@w) > n
        assert (w/w.sum())@rotor**2 > 0
    print("EV compact flux spectra, Maxwell lengths, critical scale tests",6,18,12)


if __name__ == '__main__':
    exact_corners()
    twisted_checks()
    exact_swap()
    mirror_checks()
    transfer_change()
    spherical_heat()
    erased_bits()
    erased_pairs()
    mixed_heat()
    rp_parity()
    noisy_trials()
    reverse_tests()
    controls()
    if '--lean' in sys.argv:
        lean()
