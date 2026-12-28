"""Finite checks for CY2, CY5–CY9 and the coordinate change in CY13.
No data files, network or target lattice samples.  python3 -IB cycles_check.py
"""
from collections import defaultdict
from itertools import product
import math
import numpy as np

rng = np.random.default_rng(268)
zero = (0, 0, 0, 0)

def shift(v, mu, h=1):
    return tuple(x + (h if i == mu else 0) for i, x in enumerate(v))

def heat(s):
    # L_s = (1/16) sum_{j<s} H^j
    L = defaultdict(float)
    p = {zero:1.0}
    for _ in range(s):
        q = defaultdict(float)
        for v, x in p.items():
            L[v] += x / 16
            q[v] += x / 2
            for i in range(4):
                for sig in (-1,1):
                    q[shift(v,i,sig)] += x / 16
        p = q
    assert abs(sum(L.values())-s/16) < 1e-13
    return L

def addc(dst, src, k=1.):
    for key, val in src.items():
        dst[key] += k * val

def grad(phi):
    out = defaultdict(float)
    for v, a in phi.items():
        for i in range(4):
            out[v,i] -= a
            out[shift(v,i,-1),i] += a
    return out

def curl(w):
    out = defaultdict(float)
    for (v,i), a in w.items():
        for j in range(4):
            if j == i: continue
            pair = (min(i,j),max(i,j))
            b = a if i<j else -a
            out[v,pair] += b
            out[shift(v,j,-1),pair] -= b
    return out

def coord(x,y=0,z=0):
    return (x,y,z,0)

def ladder_cycle(x,y):
    # Positive x chord at height y, tree path back down and along spine.
    edges = {(coord(x,y),0):1, (coord(x),0):-1}
    for j in range(y):
        edges[coord(x,j),1] = 1
        edges[coord(x+1,j),1] = -1
    return edges

def pendant_cycle(x):
    # yz loop with a unique positive y edge above z=0.
    return {(coord(x,0,1),1):1,(coord(x),1):-1,
            (coord(x),2):1,(coord(x,1),2):-1}

def gram(L, a, b):
    return sum(u*v*L.get(tuple(xx-yy for xx,yy in zip(x,y)),0.)
               for (x,i),u in a.items() for (y,j),v in b.items() if i==j)

def norm2(x):
    return sum(t*t for t in x.values())

def smooth_kernel(D):
    # Evaluate L_{D^2} by conditioning successively on nonlazy steps and axis pairs.
    n=D*D
    B=np.zeros((n+1,n+1)); B[0,0]=1.
    for t in range(n):
        B[t+1,:t+2]=.5*(B[t,:t+2]+np.r_[0.,B[t,:t+1]])
    mass=np.cumsum(B[n,::-1])[::-1][1:]/8.
    def merge(a,b):
        return np.array([B[t,:t+1]@(a[:t+1]*b[t::-1]) for t in range(n)])
    r=(D-1)//8
    axis=[np.array([B[t,(t+i)//2] if t>=i and (t-i)%2==0 else 0. for t in range(n)])
          for i in range(r+1)]
    pair={(i,j):merge(axis[i],axis[j]) for j in range(r+1) for i in range(j+1)}
    memo={}
    def cutoff(x):
        if 16*x<=D: return 1.
        if 8*x>=D: return 0.
        t=16*x/D-1.
        return 1./(1.+math.exp(1./(1.-t)-1./t))
    L={}
    for v in product(range(-r,r+1),repeat=4):
        key=tuple(sorted(map(abs,v)))
        if key not in memo:
            a=merge(pair[key[:2]],pair[key[2:]])
            memo[key]=float(a@mass)*math.prod(map(cutoff,key))
            if key==zero:
                return_mass=B[n,:n]@a   # omitted term <=2**(-n)
        L[v]=memo[key]
    rho=defaultdict(float); rho[zero]=1.
    for v,t in L.items():
        rho[v]-=8*t
        for i in range(4):
            rho[shift(v,i)]+=t
            rho[shift(v,i,-1)]+=t
    assert abs(sum(rho.values())-1.)<1e-11
    assert min(rho.values()) < 0 < max(rho.values())
    assert abs(rho[zero]-return_mass)<1e-12
    return L

def assign_lambda(s, width, smooth=None):
    D=round(math.sqrt(s)) if smooth is not None else 2*s+12
    L = smooth if smooth is not None else heat(s)
    cycles, chords = [], []
    reach = D//4+2 if smooth is not None else 3
    for x in range(-reach,reach+1):
        for y in range(1,width+1):
            cycles.append(ladder_cycle(x,y))
            chords.append((coord(x,y),0))
        cycles.append(pendant_cycle(x))
        chords.append((coord(x,0,1),1))
    N=len(cycles)
    assert np.array_equal(np.array([[a.get(e,0) for a in cycles] for e in chords]),
                          np.eye(N))
    M=np.array([[gram(L,a,b) for b in cycles] for a in cycles])
    assert np.max(abs(M-M.T))<1e-12
    assert np.linalg.eigvalsh(M)[0]>=(1/32 if smooth is not None else 1/16)-1e-12
    target = chords.index((coord(0,1),0))
    jset = [j for j in range(N) if j!=target and rng.random()<.7]
    jset.append(target)
    J=M[np.ix_(jset,jset)]
    rhs=np.eye(len(J))[-1]
    lam=np.linalg.solve(J,rhs)
    pred=np.linalg.solve(J[:-1,:-1],J[:-1,-1])
    assert np.max(abs(pred + lam[:-1]/lam[-1]))<1e-12
    assert abs(1/lam[-1]-J[-1,-1]+pred@J[:-1,-1]) < 1e-12
    # Reconstruct w on Z^4 using the full kernel or its smooth cutoff.
    source=defaultdict(float)
    keep=np.array([abs(chords[j][0][0])<=D/4 for j in jset])
    core=lam*keep
    for j,t in zip(jset,core):
        addc(source,cycles[j],t)
    w=defaultdict(float)
    for (v,i),a in source.items():
        if not a: continue
        for h,q in L.items():
            dest=tuple(x+y for x,y in zip(v,h))
            w[dest,i]+=a*q
    assert abs(sum(w[e]*v for e,v in source.items())-core@J@core)<1e-10
    dw=curl(w)
    if smooth is None: assert norm2(dw)<=lam[-1]+1e-9
    for j,y in zip(jset,J@core):
        assert abs(sum(w[e]*v for e,v in cycles[j].items())-y) < 1e-10
    phi = {coord(-D):0.}
    for x in range(-D,D):
        phi[coord(x+1)]=phi[coord(x)]-w[coord(x),0]
    h=phi[coord(D)]
    for x in range(D,2*D):
        phi[coord(x+1)]=h*(2*D-x-1)/D
    tree=[]
    for x in range(-D,2*D+1):
        if x<2*D: tree.append((coord(x),0))
        for y in range(width):
            f=coord(x,y),1
            phi[coord(x,y+1)] = phi[coord(x,y)]-w[f]
            tree.append(f)
        for y in (0,1):
            f=coord(x,y),2
            phi[coord(x,y,1)]=phi[coord(x,y)]-w[f]
            tree.append(f)
    z=defaultdict(float)
    for x in range(D,2*D):
        for y in range(width+1):
            z[coord(x,y),0]=h/D
    b=w.copy()
    addc(b,grad(phi))
    assert abs(b[coord(D,1),0]+h/D)<1e-12
    addc(b,z)
    fix=defaultdict(float)
    for j,t in zip(jset,rhs-J@core):
        fix[chords[j]]=t
    if smooth is not None:
        assert sum(abs(v) for v in fix.values())>1e-8
    addc(b,fix)
    assert abs(norm2(z)-(width+1)*h*h/D)<1e-12
    assert max(abs(b[f]) for f in tree)<1e-12
    assert max(abs(b[f]) for f in z)<1e-12
    assert max(abs(b[chords[j]]-y) for j,y in zip(jset,rhs))<1e-12
    db=curl(b)
    addc(db,dw,-1)
    addc(db,curl(z),-1)
    addc(db,curl(fix),-1)
    assert max(map(abs,db.values())) < 1e-12
    return len(jset),len(tree),len(z),abs(h)

def qmul(a,b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:] + b[0]*a[1:] + np.cross(a[1:],b[1:])]

def inverse(y,beta):
    t=y/(2*np.sqrt(beta))
    return np.r_[1-t@t,2*t]/(1+t@t)

def logdensity(y,beta,h):
    t=y/(2*np.sqrt(beta))
    return h@inverse(y,beta)-3*np.log1p(t@t)

def coordinates():
    count=0
    for beta in (2,7,100,700):
        for _ in range(20):
            y=rng.normal(size=3)
            h=rng.normal(size=4)
            q=inverse(y,beta)
            assert np.max(abs(2*np.sqrt(beta)*q[1:]/(1+q[0])-y))<1e-12
            left=np.array([qmul(np.r_[0,v],q) for v in np.eye(3)])
            t=y/(2*np.sqrt(beta))
            dq=np.vstack([-t, np.eye(3)])-q[:,None]*t
            dq/=np.sqrt(beta)*(1+t@t)
            mat=np.sqrt(beta)*left@dq
            assert np.linalg.norm(mat-np.eye(3),2)<=4*np.linalg.norm(q-np.r_[1,0,0,0])
            score=mat.T@(left@h/np.sqrt(beta))-3*t/(np.sqrt(beta)*(1+t@t))
            eps=1e-5
            brute=np.array([(logdensity(y+eps*v,beta,h)-logdensity(y-eps*v,beta,h))/(2*eps)
                            for v in np.eye(3)])
            assert np.max(abs(score-brute))<1e-8
            assert abs(np.sqrt(np.linalg.det(dq.T@dq))*beta**1.5*(1+t@t)**3-1)<1e-12
            count+=1
    return count

def info_checks():
    # Variables L,R,F,E1,E2. Independent random trial predictors use F,E_{<i}.
    for _ in range(100):
        p=rng.exponential(size=(3,2,4,3,2)); p/=p.sum()
        def pm(axes):
            return p.sum(tuple(i for i in range(5) if i not in axes),keepdims=True)
        def H(*a):
            return -np.sum(p*np.log(pm(a)))
        old=H(0,2)+H(1,2)-H(2)-H(0,1,2)
        new=H(0,2,3,4)+H(1,2,3,4)-H(2,3,4)-H(0,1,2,3,4)
        cost=H(0,1,2)+H(2,3,4)-H(2)-H(0,1,2,3,4)
        q=rng.exponential(size=(4,3,2)); q/=q.sum((1,2),keepdims=True)
        kl=np.sum(p*np.log(p/pm((0,1,2))/q))
        q1=q.sum(2,keepdims=True)
        k1=np.sum(p*np.log(pm((0,1,2,3))/pm((0,1,2))/q1))
        k2=np.sum(p*np.log(p/pm((0,1,2,3))*q1/q))
        assert abs(k1+k2-kl)<1e-11 and new-old<=cost+1e-12 and cost<=kl+1e-12
        oldi=np.log(pm((0,1,2))*pm((2,))/pm((0,2))/pm((1,2)))
        newi=np.log(p*pm((2,3,4))/pm((0,2,3,4))/pm((1,2,3,4)))
        j1=np.log(p*pm((1,2))/pm((0,1,2))/pm((1,2,3,4)))
        j2=np.log(pm((0,2,3,4))*pm((2,))/pm((0,2))/pm((2,3,4)))
        assert np.max(abs(newi-oldi-j1+j2))<1e-12
        for j in (j1,j2):
            assert abs(np.sum(p*np.exp(-j))-1.)<1e-12
        for t in (.2,1.,2.,4.):
            assert p[abs(newi-oldi)>2*t].sum()*(t+math.expm1(-t))<=2*cost+1e-12
    return 100

def dyadic():
    # Check monotone anchors, exact spine transport, and split frequencies.
    S=64
    levels=(64,32,16,8,4,2,1)
    def route(v,u):
        pos=zero
        out=[]
        for d in levels:
            lo=tuple((x-y)//d*d+y for x,y in zip(v,u))
            to=tuple(max(a,min(0,a+d-1)) for a in lo)
            for i in range(4):
                while pos[i]!=to[i]:
                    pos=shift(pos,i,1 if to[i]>pos[i] else -1)
                    out.append(pos)
        assert len(out)==sum(map(abs,v))==len(set(out)) and pos==v
        return out
    count=0
    for i in range(4):
        for _ in range(10):
            v=tuple(map(int,rng.integers(-9,10,size=4)))
            z=shift(v,i)
            base=list(map(int,rng.integers(0,S,size=4)))
            freq={d:0 for d in levels}
            for t in range(S):
                base[i]=t
                route(v,base); route(z,base)
                assert all(p[1:]==(0,0,0) for p in route(coord(v[0]),base))
                for d in levels:
                    freq[d]+=int((v[i]-t)//d!=(z[i]-t)//d)
                count+=1
            assert all(f==S//d for d,f in freq.items())
    return count

def qinv(a):
    return a*np.array([1.,-1.,-1.,-1.])

def conjugate(g,a):
    return qmul(qmul(g,a),qinv(g))

def qrand():
    a=rng.normal(size=4)
    return a/np.linalg.norm(a)

def gauge_check():
    # CY18. Gauge-gradient and compensating conjugation, including second derivative.
    for _ in range(100):
        gv,gw,U=qrand(),qrand(),qrand()
        a=np.r_[0.,rng.normal(size=3)]; a/=np.linalg.norm(a)
        v,w=rng.normal(size=2)
        Av,Aw=conjugate(qinv(gv),a),conjugate(qinv(gw),a)
        q=qmul(qmul(gv,U),qinv(gw))
        move=-v*qmul(Av,U)+w*qmul(U,Aw)
        bracket=qmul(a,q)-qmul(q,a)
        fix=w*qmul(qmul(qinv(gv),bracket),gw)
        assert max(abs(move+fix-(w-v)*qmul(Av,U)))<2e-13
        def rot(t):
            return np.r_[math.cos(w*t),math.sin(w*t)*a[1:]]
        h=1e-4
        second=(conjugate(rot(h),q)+conjugate(rot(-h),q)-2*q)/(h*h)
        exact=w*w*(qmul(a,bracket)-qmul(bracket,a))
        assert max(abs(second-exact))<1e-5
        assert np.linalg.norm(exact)<=4*w*w*np.linalg.norm(q-np.r_[1.,0.,0.,0.])+1e-12
        # Haar divergence of a field-dependent vertex color.
        basis=np.eye(4)[1:]
        div=sum(u@(qmul(u,Av)-qmul(Av,u)) for u in basis)
        assert abs(div)<1e-12
        # Simultaneous left movements along a tree parallel to a in its frame.
        g0=g1=np.r_[1.,0.,0.,0.]
        for j in range(6):
            b=qrand()
            A=conjugate(qinv(g0),a)
            ep=np.r_[math.cos(w*h),math.sin(w*h)*A[1:]]
            g1=qmul(g1,qmul(ep,b)); g0=qmul(g0,b)
            assert max(abs(conjugate(qinv(g1),a)-conjugate(qinv(g0),a)))<2e-12
    return 100

def partial_sums():
    # CY16-17. Two-dimensional summation by parts with signed weights.
    for m in range(1,11):
        for n in range(1,11):
            W=rng.normal(size=(m,n))
            g=rng.normal(size=(m,n,3))
            G=g.cumsum(0).cumsum(1)
            delta=np.diff(np.diff(np.pad(W,((0,1),(0,1))),axis=0),axis=1)
            assert max(abs(np.einsum('ij,ijk->k',W,g)-np.einsum('ij,ijk->k',delta,G)))<1e-10
            # Reversal of a plaquette under a site mirror after the base-point adjustment.
            p,q,r,s=(qrand() for _ in range(4))
            value=qmul(qmul(p,q),qmul(qinv(r),qinv(s)))
            reflected=qmul(qmul(qinv(p),s),qmul(r,qinv(q)))
            assert max(abs(conjugate(p,reflected)-qinv(value)))<1e-12
    return 100

if __name__ == '__main__':
    results=[assign_lambda(s,b) for s,b in product((2,4,6,8),(1,2,3))]
    for D in (20,24):
        A=smooth_kernel(D)
        results.extend(assign_lambda(D*D,b,A) for b in (1,2,3))
    print('CY5–9',len(results),'4D ladder and pendant graphs,',
          sum(x[0] for x in results),'chords,',sum(x[1] for x in results),'tree constraints,',
          sum(x[2] for x in results),'ramp edges')
    assert min(x[3] for x in results)>1e-6
    print('Minimum nonzero change before ramp correction',min(x[3] for x in results))
    print('CY13',coordinates(),'coordinate and score identities')
    print('CY2',info_checks(),'positive tables')
    print('CY15',dyadic(),'dyadic shifts and split frequencies')
    print('CY16–17',partial_sums(),'summation by parts and mirror identities')
    print('CY18',gauge_check(),'conjugations, accelerations, and frame transport')
