#!/usr/bin/env python3
"""PI164. Integer certificates first, independent finite checks second. No files."""
import os

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, pi, sin, asinh
import numpy as np


def check(cond, *info):
    if not cond:
        raise AssertionError(info)


def ceilq(q):
    return -((-q.numerator) // q.denominator)


# Every sampled angle is j/80. The error is less than one tick.
S = 10**6
A = 80
N = 50
LIM = 8*A
check(8**(N+1)*S < factorial(N+1))
DEN = factorial(N)*A**N


def table(parity):
    out = []
    for j in range(-LIM, LIM+1):
        num = sum((-1)**(k//2)*j**k * (factorial(N)//factorial(k))*A**(N-k)
                  for k in range(parity, N+1, 2))
        out.append((num*S)//DEN)
    return np.array(out, dtype=np.int64)


# floor of Taylor polynomial ± remainder. All arrays have integral entries.
ST, CT = table(1), table(0)


def at(arr, j, up=True):
    check(np.max(np.abs(j)) <= LIM)
    return arr[LIM+j] + (2 if up else -1)


def si(j, up=True):
    return at(ST, j, up)


def co(j, up=True):
    return at(CT, j, up)


def ceildiv(a, b):
    return -((-a)//b)


def fq(j):
    # f(t) = -8 sin(t/2)(1+sin(t/2)), t=j/80, j even
    check(np.all(j % 2 == 0))
    s = si(j//2)
    return ceildiv(-8*s*(S+s), S) + 75


def extension(ti, b, mu, C, nside):
    """Upper bound, times S, for Q(t); no trigonometric float operations."""
    lam = b*b
    d = (1+lam)/nside
    # Lower bounds on the pure second derivatives for multilinear interpolation.
    # The s=0 cusp of p=max(0,s) is convex.
    if C is not None:
        gap = C-2*lam
        check(gap > 0)
        slope = 8*lam+4*lam**2*(4/gap+4*lam/gap**2)
        xloss = 8*lam+96*lam**2/gap
    else:
        slope, xloss = 8*lam, 8*lam
    check(slope <= Q(8, 5) and xloss <= 5)
    check(24*lam + 2*(d+mu)+2*slope <= 7)
    # a,b in [-pi,pi] on the extended mesh [-3.15,3.15], X,Y in [0,1].
    ai = np.arange(-252, 253, 2, dtype=np.int64)
    X = [Q(i, 32) for i in range(33)]
    li = np.arange(-LIM, LIM+1, dtype=np.int64)
    agrid = np.array([[ceilq(2*(d*int(c)+mu*int(s))*x) for x in X]
                      for c,s in zip(co(ai), si(ai))], dtype=np.int64)
    # p rounded up to the next multiple of 1/1000. R is nondecreasing in p.
    pgrid = np.minimum(1000, ceildiv(np.maximum(si(li), 0)*1000, S))
    rgrid = []
    for k in range(1001):
        p = Q(k,1000)
        z = 4*lam**2/(C-lam*(1+p)) if C is not None else Q(0)
        rgrid.append([ceilq(S*(8*lam*p*(1-x) + (4*lam + z*(p+x)**2)*(1-x*x)))
                      for x in X])
    rgrid = np.asarray(rgrid, dtype=np.int64)
    split = np.max(agrid[None, :, :] + rgrid[:, None, :], axis=2)
    # |d[-8 lam s(1+s)]/ds| < 2. Upward sine differs by at most 3/S.
    common = np.array([ceilq(-4*S*d - 8*lam*int(s)*(S+int(s))/S) + 6
                       for s in si(li)], dtype=np.int64)
    phase = ai[:, None]+ai[None, :]
    J = np.arange(len(ai), dtype=np.int64)
    values = []
    for t in ti:
        l = t//2 + phase
        check(t % 2 == 0 and np.max(np.abs(l)) <= LIM)
        m = pgrid[LIM+l]
        values.append(np.max(common[LIM+l] + split[m,J[:,None]] + split[m,J[None,:]]))
    err = ceilq(S*(2*Q(7,40**2) + 2*Q(5,32**2))/8)
    return np.array(values, dtype=np.int64) + err


def charged_face():
    ti = np.arange(188,253,8,dtype=np.int64)  # [2.35,3.15]
    b = Q(1,4)
    q = extension(ti,b,0,None,1)
    vals = fq(ti)+ceilq(S*(4*(5-Q(1,6))+16*(-2*b+5*b*b)))+4*q
    # -6 for f and -2 for each of four Q's
    hi = int(vals.max()) + ceilq(Q(14*S,800))
    print("one large toral face, upper x 10^6", hi)
    check(hi < -S//8)


def unit_cube():
    tf, th, mu, cf, ch = Q(11,50), Q(1,5), Q(31,200), Q(9,50), Q(3,25)
    t = np.arange(-188,189,8,dtype=np.int64)
    full = extension(t,tf,mu,cf,2)
    half = extension(t,th,0,ch,1)
    const = 2*(4-4*(tf+th)+8*tf**2+10*th**2)
    # Use pi > 3.14159 only on the upper side.
    shift = (15*S*t)//(2*A) - 7853975
    check(7853975 == Q(15,2)*S*Q(314159,300000))
    g = fq(t) + ceilq(S*const) + 2*full + half + shift
    z = ceilq(S*(1+2*cf+ch)) + np.maximum(0,si(t//2))
    u,v = np.triu_indices(len(t))
    # A bin consists of opposite pairs at distance <= .6*(i+1).
    bins = np.maximum(0,(v-u-1)//6)
    count = int(bins.max()) + 1
    row = np.stack((t[u],t[v],g[u]+g[v],z[u]+z[v],(v-u)**2),axis=1)
    boxes = [row[bins==i] for i in range(count)]
    check(sum(len(box) for box in boxes) == 1176 and count == 8)
    M = np.empty((count, count, count),dtype=np.int64)
    for i in range(count):
        for j in range(i+1):
            x,h,gx,zx,dx = boxes[i].T[:,:,None]
            y,k,gy,zy,dy = boxes[j].T[:,None,:]
            base = gx+gy+ceildiv(dx*zy+dy*zx,800)
            pairs = []
            for a,e,f,b in [(x,h,y,k),(x,h,k,y),(h,x,y,k),(h,x,k,y)]:
                # Safe at every point in the cell when sum at the vertex is >= 2.55.
                mask = a+f >= 204
                Dhi = (4*S+co(a)+co(f))[mask]
                slo = (si(a//2+(f-b)//8,False)+si(f//2+(a-e)//8,False))[mask]
                check(np.all(slo>=0) and np.all(Dhi>=5*S//2))
                pairs.append((mask,Dhi,slo))
            for l in range(count):
                # The other opposite pair can move by at most .2 from a vertex.
                diff = min(47,6*(l+1)+2)
                c = int(co(diff,False))
                w = 840000 + 2*int(co(2*diff,False))
                U = base.copy()
                for mask,Dhi,slo in pairs:
                    lo = np.maximum(0,w+(2*c*slo)//S-Dhi)
                    U[mask] -= (2*lo*lo)//Dhi
                M[i,j,l] = M[j,i,l] = U.max()
    tri = M+M.transpose(2,0,1)+M.transpose(1,2,0)
    # Pair interpolation error <= 4 * 100 * (.1)^2 / 8 = .5.
    hi = ceildiv(int(tri.max())+3*S//2,2)
    print("unit charged cube, max per bin x 10^6",list(map(int,tri.max(axis=(0,1)))))
    print("unit charged cube, upper x 10^6",hi)
    check(hi < -S//4)


def two_cube():
    f = Q(47,20) - 2*Q(314159,100000)/3
    excess = 30*f*f
    print("double charged cube, trace upper", -3+excess)
    check(excess < 2)


def su2_face():
    # No force condition. Central angle >= 2.625, standard angle costs.
    b = Q(7,48)
    a = np.arange(0,253,4,dtype=np.int64)
    check(co(210,False)>-7*S//8)
    H = (4*co(np.maximum(0,210-a))+8*co(np.maximum(0,230-a))+
         4*co(np.maximum(0,251-a)))
    vals = [4*(1-b)**2*int(c)+b*b*(16*S+int(h)) for c,h in zip(co(a//4),H)]
    check((1-b)**2/4+16*b*b < 1)
    price = max(vals)+Q(S,3200)
    total = int(fq(210)) + 4*price + 4*S*Q(15,23)
    print("one SU(2) face c <= -7/8, upper x 10^6",ceilq(total))
    check(total < -S//16)

    # Small forces at the four central edges. Central c <= -4/5.
    s = Q(94868,100000)
    b, r, tau = Q(3,20), Q(15,23), Q(1,20)
    a = (1-b)**2
    sec, ext, mult = Q(10131,10000), Q(4412,10000), Q(59,500)
    check(s*s < Q(9,10) and sec*sec >= 2/(1+s))
    check(ext*ext >= r**4 + a*a*(1-s)/(1+s))
    check(mult*mult >= a*a*(1-s)/(1+s))
    def upper(x):
        return 4*a*sec*x-16*b*b*(8*x**4-8*x**2+1)
    # T4''(x) <= 80 on [0,1].
    top = 16*b*b + max(upper(Q(i,200)) for i in range(201)) + 16*b*b*80/(8*200**2)
    q = -8*s*(1+s)-8*a*s*(1-s) + 4*(top+ext+r-r*r+tau*mult)
    norm = 4+16*b*b+4*((r/5)**2+2*(r/6)**2)
    print("SU(2) face c <= -4/5, F <= 1/20, upper x 10^6",ceilq(S*q))
    check(q < -Q(1,20) and norm < 5)


def certificates():
    # 3.14159 < pi < 3.15 checked from the sine/cosine power series.
    r = Q(314159,200000)
    check(sum((-1)**k*r**(2*k)/factorial(2*k) for k in range(8))>0)
    check(co(126)<0)  # 126/80 = 3.15/2
    check(co(188,False) > -3*S//4)
    charged_face()
    unit_cube()
    two_cube()
    su2_face()


# The following independent checks use direct 2x2 group matrices.
# They are not used to round or select any constant in the certificates above.
rng = np.random.default_rng(164)
I = np.eye(2, dtype=complex)
K = np.diag([1j,-1j])
stats = Counter()


def close(x,y,tag):
    gap = np.max(np.abs(np.asarray(x)-np.asarray(y)))
    check(gap < 1e-9,tag,gap,x,y)
    stats[tag] += 1


def diag(a):
    return np.diag([np.exp(1j*a),np.exp(-1j*a)])


def off(z):
    return np.array([[0,z],[-np.conj(z),0]],dtype=complex)


def random_u():
    x,y,z,w = rng.normal(size=4)
    return (x*I+y*K+off(z+1j*w))/(x*x+y*y+z*z+w*w)**.5


def add(x,i,h=1):
    return tuple(a+h*(i==k) for k,a in enumerate(x))


def edge(x,i,h):
    return ((x if h==1 else add(x,i,-1),i),h)


def face(x,i,j):
    return [((x,i),1),((add(x,i),j),1),((add(x,j),i),-1),((x,j),-1)]


def incident(e):
    x,i = e
    return [(a,min(i,j),max(i,j)) for j in range(4) if i!=j
            for a in [x,add(x,j,-1)]]


def layout(active):
    touching = sorted(set().union(*(incident(e) for e in active)))
    edges = sorted({g for f in touching for g,_ in face(*f)})
    count = Counter("".join(sorted(active[g] for g,_ in face(*f) if g in active))
                    for f in touching)
    for length in (6,7,12):
        def wrap(z):
            return (tuple(a % length for a in z[0]),*z[1:])
        check(len(set(map(wrap,touching))) == len(touching))
        check(len(set(map(wrap,edges))) == len(edges))
    return touching,edges,count


def read(U,e,h):
    return U[e] if h==1 else U[e].conj().T


def jet(w,U,V):
    # P, P', P'' in ambient matrices. V is dU/ds at 0, including inverse signs.
    p = I
    a = np.zeros((2,2),complex)
    b = a
    for e,h in w:
        x = read(U,e,h)
        if e in V:
            y = read(V,e,h)
            r = np.sum(np.abs(y[0])**2)
            p,a,b = p@x, a@x + p@y, b@x+2*a@y-r*(p@x)
        else:
            p,a,b = p@x,a@x,b@x
    return p[0,0].real,-a[0,0].real,-b[0,0].real


def cube_geometry():
    E = [(x+(0,),i) for x in product(range(2), repeat=3) for i in range(3) if x[i]==0]
    P = [(x+(0,),i,j) for x in product(range(2), repeat=3)
         for i,j in combinations(range(3),2) if x[i]==x[j]==0]
    W,D = [],np.zeros((6,12),dtype=int)
    for q,(x,i,j) in enumerate(P):
        k = 3-i-j
        w = face(x,i,j)
        if (-1)**k*(2*x[k]-1)<0:
            w = [(e,-h) for e,h in w[::-1]]
        W.append(w)
        for e,h in w:
            D[q,E.index(e)] = h
    return E,P,W,D


E,P,W,D = cube_geometry()
A0 = np.array([5,-5,0,1,-1,-5,0,-1,5,0,1,0])
Z0 = np.array([0,-6,-3,0,-6,0,3,0,-6,-9,-6,9])
V0 = np.exp(1j*pi*Z0/12)
OPP = [next(g for g in range(6) if not np.any(D[f]*D[g])) for f in range(6)]


def fixture():
    check(np.array_equal((D@A0)%24,[4]*6))
    check(np.array_equal((D@(2*A0))%24,[8]*6))
    for w in W:
        a = [h*A0[E.index(e)] for e,h in w]
        z = [Z0[E.index(e)] + 12*(h<0) for e,h in w]
        for i in range(4):
            j,k = (i+1)%4,(i+2)%4
            check((z[i]-z[j]+sum(a)-a[i]-a[j])%24 == 8)
            check((z[i]-z[k]+sum(a)-a[i]-a[k]-2*a[j])%24 == 12)


def core(t,charge):
    delta = t-charge*pi/3
    alpha = (delta+delta[OPP])/12 + (delta-delta[OPP])/8
    eta = D.T@alpha
    close(D@eta,delta,"curl")
    angles = (charge*pi/12)*A0+eta
    U = {e:diag(a) for e,a in zip(E,angles)}
    V = {e:off(z) for e,z in zip(E,V0)}
    return eta,angles,U,V


def density(t,u,v):
    return (4*np.cos(t)-8*np.sin(t/2)*np.cos(u/2)*np.cos(v/2)
            -2*np.cos(u)-2*np.cos(v))


def toral_cube(t):
    eta,angles,U,V = core(t,1)
    base = np.array([jet(w,U,V)[2] for w in W])
    amp = np.ones(12)
    gain = 0.
    for n in range(12):
        f,g = np.flatnonzero(D[:,n])
        h = next(j for j in range(6) if j not in [f,g,OPP[f],OPP[g]])
        u,v,z = [(t[OPP[j]]-t[j])/4 for j in [g,f,h]]
        x,y = t[f],t[g]
        if x+y >= 2.35:
            diag0 = 4+np.cos(x)+np.cos(y)
            r = (diag0-.84-2*np.cos(z)
                 -2*np.cos(z/2)*(np.sin((x-u)/2)+np.sin((y-v)/2)))
            amp[n] += max(0.,-r)/diag0
            gain += min(0.,r)**2/diag0
    VA = {e:amp[j]*V[e] for j,e in enumerate(E)}
    active = {e:"C" for e in E}
    for f,w in enumerate(W):
        a = [h*eta[E.index(e)] for e,h in w]
        close(base[f],density(t[f],a[0]-a[2],a[1]-a[3]),"core")
    brace = sum(jet(w,U,VA)[2] for w in W)-base.sum()
    brace += 4*np.sum(amp**2-1)-1.68*np.sum(amp-1)
    check(brace <= -gain+1e-9,"radial",brace,gain)
    stats["radial"] += 1
    expect = base.sum() -gain
    groups = [(3,h,list(range(6)),.22,"T") for h in (-1,1)]
    for f,(x,i,j) in enumerate(P):
        k = 3-i-j
        groups.append((k,2*x[k]-1,[f],.2,"R"))
    for k,h,ff,b,tag in groups:
        sel = sorted(set(n for f in ff for n in np.flatnonzero(D[f])))
        lateral = rng.uniform(-pi,pi,len(E))
        for n in sel:
            x,i = E[n]
            u = (add(x,k,h),i)
            for y in (x,add(x,i)):
                U[edge(y,k,h)[0]] = I
            U[u],VA[u],active[u] = diag(angles[n]+lateral[n]),b*V[E[n]],tag
            expect += ((1+b*b)*np.cos(lateral[n])-2*b+(3 if tag=="T" else 4)*b*b)
        for f in ff:
            a = [s*(eta[E.index(e)]+lateral[E.index(e)]) for e,s in W[f]]
            expect += b*b*density(t[f]+D[f]@lateral,a[0]-a[2],a[1]-a[3])
    touching,edges,count = layout(active)
    check(count == Counter({"CCCC":6,"TTTT":12,"RRRR":6,"CT":24,
                           "CR":24,"T":72,"R":96}),count)
    for e in edges:
        if e not in U:
            U[e] = diag(rng.uniform(-pi,pi))
    actual = 0.
    for p in touching:
        w = face(*p)
        c,_,q = jet(w,U,VA)
        aa = [e for e,_ in w if e in VA]
        if len(aa)==1:
            q += (1-c)*np.sum(np.abs(VA[aa[0]][0])**2)
        actual += q
    check(actual<=expect+1e-9,"all faces",actual,expect)
    check(expect<-.25,"bound",expect)
    stats["all faces"] += 1


def plane_hessian(angles):
    B = np.zeros((12,12),complex)
    for w in W:
        idx = [E.index(e) for e,h in w]
        sign = [h for e,h in w]
        a = np.array(sign)*angles[idx]
        for i,m in enumerate(idx):
            B[m,m] += np.cos(a.sum())
            for j in range(i+1,4):
                n = idx[j]
                v = sign[i]*sign[j]*np.exp(1j*(a.sum()-a[i]-a[j]-2*a[i+1:j].sum()))
                B[n,m] += v
                B[m,n] += np.conj(v)
    return B


def two_checks():
    A = plane_hessian(A0*pi/12)
    B = plane_hessian(A0*pi/6)
    close(np.linalg.eigvalsh(A),[-3]+[0]*8+[5]*3,"spectrum")
    close(np.linalg.eigvalsh(B),[-5]*3+[0]*8+[3],"spectrum")
    proj = (B@B-3*B)/40
    close(proj@proj,proj,"projector")
    close(proj.diagonal(),np.full(12,.25),"projector")
    for i in range(20):
        w = rng.dirichlet([.23]*6) if i else np.eye(6)[0]
        t = 2.35-(6*2.35-4*pi)*w
        eta,angles,U,_ = core(t,2)
        M = plane_hessian(angles)
        z = rng.normal(size=12)+1j*rng.normal(size=12)
        V = {e:off(r) for e,r in zip(E,z)}
        close(np.vdot(z,M@z),sum(jet(w,U,V)[2] for w in W),"polarization")
        check(np.trace(proj@(M-B)).real <= np.sum((t-2*pi/3)**2)+1e-9)
        stats["trace"] += 1


def orient_put(U,e,h,m):
    U[e] = m if h==1 else m.conj().T


def su2_check(theta,phase,b):
    chi = (pi-theta)/4
    J = off(np.exp(1j*phase))
    q,r = 15/23,5/46
    p = ((0,)*4,0,1)
    w = face(*p)
    active,U,V,VK = {},{},{},{}
    calc = -8*np.sin(theta/2)*(1+np.sin(theta/2))
    work = []
    for n,(e,h) in enumerate(w):
        x,i = e
        W0 = (-1 if n==3 else 1)*diag(-chi)
        orient_put(U,e,h,W0)
        orient_put(V,e,h,J@W0)
        orient_put(VK,e,h,K@W0)
        active[e] = "C"
        for j in range(4):
            if i==j:
                continue
            for side in (-1,1):
                ray = j<=1
                if ray and side != 2*x[j]-1:
                    continue
                a = (add(x,j,side),i)
                wa = random_u()
                orient_put(U,a,h,wa)
                orient_put(V,a,h,(q/5 if ray else b)*J@wa)
                active[a] = "R" if ray else "T"
                for k,y in enumerate([x,add(x,i)]):
                    yedge,sgn = edge(y,j,side)
                    U[yedge] = I
                    if ray:
                        mat = r*J if k==(h<0) else -r*W0.conj().T@J@W0
                        orient_put(V,yedge,sgn,mat)
                        active[yedge] = "S"
                sidep = (x if side==1 else add(x,j,-1),min(i,j),max(i,j))
                work.append((sidep,(W0@wa.conj().T)[0,0],ray))
    touching,edges,count = layout(active)
    check(count==Counter({"CCCC":1,"TTTT":4,"T":64,"CT":16,"S":32,"R":20,
                          "SS":4,"CRSS":4}),count)
    for e in edges:
        if e not in U:
            U[e] = random_u()
    close(jet(w,U,V)[2],calc,"circulation")
    calc += 4*(q-q*q)
    force = 4*np.sin(theta)
    for fp,number,ray in work:
        c,f,u = jet(face(*fp),U,V)
        close(c,number.real,"side")
        close(u,c*(q if ray else 1-b)**2,"side")
        close(jet(face(*fp),U,VK)[1],number.imag,"force")
        force += number.imag
        calc += u
    actual = 0.
    for fp in touching:
        word = face(*fp)
        _,_,u = jet(word,U,V)
        actual += u
        if all(active.get(e)=="T" for e,h in word):
            calc += u+16*b*b
    check(actual <= calc+1e-10,"su2 upper",actual,calc)
    if b==3/20:
        ell = (1-b)**2*np.tan(chi)
        check(calc-ell*force < -.07,calc,force)
    else:
        check(calc<-.09)
    stats["su2 upper"] += 1


def controls():
    # In a toral field multiply the two test velocities by i and check the form.
    B = plane_hessian(A0*pi/12)
    close(B@V0,-3*V0,"isotropic charge")
    close(np.vdot(V0,(B+4*np.eye(12))@V0).real,12,"no extension")
    for i in range(12):
        z = rng.normal(size=12)+1j*rng.normal(size=12)
        close(np.vdot(1j*z,B@(1j*z)),np.vdot(z,B@z),"transverse doublet")
        close(np.vdot(1j*z,B@z).real,0,"transverse doublet")
    # A finite normalizer defect: one odd edge gives six odd faces.
    e = ((0,0,0,0),0)
    odd = incident(e)
    deg = Counter(g for f in odd for g,_ in face(*f))
    check(Counter(deg.values())==Counter({1:18,6:1}))
    # Removing the index hypothesis: a single central minus link is stationary.
    U = {g:(-I if g==e else I) for g in deg}
    for f in odd:
        for g,_ in face(*f):
            for X in (K,off(1),off(1j)):
                close(jet(face(*f),U,{g:X@U[g]})[1],0,"central minus")
    close(sum(jet(face(*f),U,{e:K@U[e]})[2] for f in odd),-6,"central minus")
    # Maxwell comparisons, length ratio fixed before refinement.
    for k in (1,2,4,8):
        n = 4096*k
        close(2*sin(pi/n)**2*4*4096**2/(8*(pi/k)**2),
              1-(pi/n)**2/3,"Maxwell")
        close(2*asinh(sin(pi/n))*4096/(2*pi/k),
              1-(pi/n)**2/3,"Maxwell")


def window_constants():
    # PI35-44. Bounds normalized to D>=1 and r>=r0.
    check(10*int(si(188,False)) > 3*188*S//80)  # sin(47/20)/(47/20)>3/10
    q, gamma = Q(3,4), Q(9,10)
    check(q < gamma**2)
    check(4/(1-q/gamma**2)==54 and 4/(gamma**2-q)==Q(200,3))
    check((15+Q(800*8,3))/64**2+Q(3600,100000) < 1)
    check(Q(9,10)**2 < 1 and 36*54*200**2 < 10**8)
    K0 = 10**8
    r0 = 10**15
    h0 = Q(1,10**40)
    a0 = Q(1,10**36)
    check(800*h0 < a0 and r0*r0*h0+a0 < 1)
    check(Q(864000,K0)+K0**2*(10**8*(h0+a0**2)+Q(200,r0)**2)<Q(1,4))
    check(Q(1800*K0**2,10**64)<h0/4)
    check(Q(3,10**42) < h0)
    # For R>=1280, 2R+17 <= 3R. 8 sqrt(3) < 14.
    check(Q(14*9,10**5*64)<Q(1,100))
    check(Q(14*9*10**29,10**64)<Q(1,100))
    check(Q(315,100)**2*Q(101,100)**2/2<8)
    # n^2*||S_n||_{2->inf} <= pi. n^3*||partial S_n|| <= 8 pi^2/sqrt(12).
    check(64*Q(315,100)**4 < 12*24**2)
    for N in (1,2,7,64,251,10000):
        n = Q(N)
        seq = []
        while n>=1:
            seq.append(int(n))
            n *= gamma
        check(2*sum(seq) <= 20*N)
        check(q**len(seq) <= Q(1,N*N))
        check(sum(q**j/(v*v) for j,v in enumerate(seq))<=Q(54,N*N))
    # PI54-56, exponents in beta with fixed D and sigma = beta^(-1/6).
    sigma_pow = -Q(1,6)
    radius_pow = -sigma_pow/2
    comm_pow = 4*sigma_pow-2*radius_pow
    check(2*sigma_pow == -Q(1,3))
    check(radius_pow == Q(1,12) and 4*radius_pow == Q(1,3))
    check(comm_pow == -Q(5,6) and 1+comm_pow == Q(1,6))
    print("finite window integer constants OK")


PAX = list(combinations(range(4),2))


def d1(a):
    return np.array([(np.roll(a[j],-1,i)-a[j])-(np.roll(a[i],-1,j)-a[i])
                     for i,j in PAX])


def dstar(p):
    a = np.zeros((4,)+p.shape[1:])
    for z,(i,j) in zip(p,PAX):
        a[j] += np.roll(z,1,i)-z
        a[i] -= np.roll(z,1,j)-z
    return a


def scalar_apply(u,f):
    dims = (-4,-3,-2,-1)
    return np.fft.ifftn(np.fft.fftn(u,axes=dims)*f,axes=dims).real


def smooth_controls():
    for L in (6,9,12):
        amps = rng.normal(0,.17,(4,)+(L,)*4)
        theta = d1(amps)
        Y = np.sin(theta)
        F = dstar(Y)
        close(np.sum(Y*theta),np.sum(amps*F),"summation by parts")
        near = rng.normal(0,.002,(6,1,1,1,1))
        u = theta-near
        z = (theta-Y)-(near-np.sin(near))
        close(d1(dstar(u)),d1(dstar(z))+d1(F),"nonlinear split")
        k = np.arange(L)*pi/L
        lam = 4*np.sum(np.sin(k[np.indices((L,)*4)])**2,axis=0)
        close(scalar_apply(u,lam),d1(dstar(u)),"Hodge")
        alpha = np.arccos(np.clip(1-lam/8,-1,1))
        for n in (1,2,5):
            Sn = np.abs(sum(np.exp(1j*j*alpha) for j in range(n+1))/(n+1))**4
            q = np.divide(1-Sn,lam,out=np.zeros_like(lam),where=lam>0)
            Sn.flat[0]=1.
            check(np.max(q*np.sqrt(lam)) <= n+1e-12)
            check(np.max(q*lam) <= 1+1e-12)
            smooth = scalar_apply(u,Sn)
            rhs = smooth+scalar_apply(d1(dstar(z)),q)+scalar_apply(d1(F),q)
            close(rhs,u,"PI39")
            if L>4*n+1:
                kernel = np.fft.ifftn(Sn).real
                r = np.minimum(np.arange(L),L-np.arange(L))
                dist = np.max(r[np.indices((L,)*4)],axis=0)
                close(kernel[dist>2*n],0,"finite range")


def propagation():
    # One inward step in a half-space. Diagonal data plus an arbitrary SU(2)
    # lower link. The off-axis force is exactly the transported lower off-axis part.
    for it in range(100):
        a = diag(rng.uniform(-pi,pi))
        r = random_u()
        y = a@r.conj().T
        additions = sum((diag(ang) for ang in rng.uniform(-pi,pi,5)))
        g = y+additions
        close(abs(g[0,1]),abs(r[0,1]),"one layer")
        w = random_u()
        p = w@r-r@w
        h = np.array([w[0,0].imag,w[0,1].real,w[0,1].imag])
        j = np.array([r[0,0].imag,r[0,1].real,r[0,1].imag])
        close(np.linalg.norm(p[0]),2*np.linalg.norm(np.cross(h,j)),"axis test")


def oblique_controls():
    # PI50-51. Check both endpoints and all six incident faces, including the
    # first allowed time in the one-sided wedge, in all ordered axis frames.
    check(2*21**2 <= 31**2)
    for t,r in product(range(4),repeat=2):
        if t==r:
            continue
        for st,sr in product((-1,1),repeat=2):
            for m in range(4):
                b = 3-m
                def old(v):
                    return v[t]*st>=m and v[r]*sr-v[t]*st>=b
                def verts(f):
                    return {e[0] for e,h in face(*f)} | {add(e[0],e[1]) for e,h in face(*f)}
                for time in (m+1,m+2,m+8):
                    x = [0]*4
                    x[t],x[r] = st*time,sr*(time+b-1)
                    p = tuple(x)
                    a = add(p,r,sr)
                    n = add(a,t,st)
                    c = add(a,t,-st)
                    bt = add(p,t,-st)
                    check(old(a) and old(c) and old(bt) and not old(p))
                    def fresh(e):
                        return [set(v for v in verts(f) if not old(v)) for f in incident(e)
                                if not all(old(v) for v in verts(f))]
                    check(fresh(edge(a,t,-st)[0])==[{p}])
                    for z in range(4):
                        if z in (t,r):
                            continue
                        new = fresh((a,z))
                        check(len(new)==2 and {p,add(p,z)} in new and {n,add(n,z)} in new)
                    stats["oblique stencil"] += 1

    # Two separated oblique sheets with different colour axes. A bare stationary
    # countercheck to propagating a zero transverse component without decay.
    J = off(1)
    def link(e):
        x,i = e
        if i!=2:
            return I
        t,r = x[:2]
        s = r-t
        if s in (-1,-5):
            return (-1)**t * (J if s==-1 else K)
        return -I if -4<=s<=-2 else I

    def patch(active):
        T = sorted(set().union(*(incident(e) for e in active)))
        U = {e:link(e) for f in T for e,h in face(*f)}
        return T,U

    xlist = [(t,t+s,0,0) for t in (0,1) for s in range(-7,3)]
    for x,i in product(xlist,range(4)):
        e = (x,i)
        T,U = patch([e])
        for X in [K,J,off(1j)]:
            vals = [jet(face(*f),U,{e:X@U[e]}) for f in T]
            check(all(c in (0,1) for c,_,_ in vals))
            close(sum(first for _,first,_ in vals),0,"oblique stationary")
    for shift in (0,1,2):
        V = {((0,r,shift,j),2):(1 if r==-1 else .5)*K for j in range(10)
             for r in (-1,0)}
        T,U = patch(V)
        for e in V:
            close((U[e].conj().T@V[e]).trace().real,0,"tangent")
        close(sum(jet(face(*f),U,V)[2] for f in T),-2.5,"oblique negative")
    close(np.linalg.norm((J@K-K@J)[0]),2,"oblique colours")


def toral_single_check(t):
    p = ((0,0,0,0),0,1)
    w = face(*p)
    U,V,active = {},{},{}
    s = np.sin(t/2)
    pred = -8*s*(1+s)
    for j,(e,h) in enumerate(w):
        orient_put(U,e,h,diag(t/4))
        orient_put(V,e,h,off((-1j)**j))
        active[e] = "C"
    close(jet(w,U,V)[2],pred,"one toral face")
    for i in (2,3):
        for side in (1,-1):
            omega = rng.uniform(-pi,pi,4)
            b = .25
            for j,(e,h) in enumerate(w):
                x,k = e
                for v in (x,add(x,k)):
                    U[edge(v,i,side)[0]]=I
                top = (add(x,i,side),k)
                orient_put(U,top,h,diag(t/4+omega[j]))
                V[top] = b*V[e]
                active[top] = "T"
            pred += b*b*density(t+sum(omega),omega[0]-omega[2],omega[1]-omega[3])
            pred += (1+b*b)*np.sum(np.cos(omega))-8*b+16*b*b
    for j,(e,h) in enumerate(w):
        x,k = e
        i = 1-k
        side = 2*x[i]-1
        for v in (x,add(x,k)):
            U[edge(v,i,side)[0]]=I
        outedge = (add(x,i,side),k)
        U[outedge] = diag(rng.uniform(-pi,pi))
        V[outedge] = V[e]/6
        active[outedge] = "R"
        pred += (1+1/36)*(U[e]@U[outedge].conj().T)[0,0].real - 2/6 + 5/36
    touch,edges,count = layout(active)
    check(count == Counter({"CCCC":1,"CT":16,"TTTT":4,"CR":4,"T":64,"R":20}))
    for e in edges:
        if e not in U:
            U[e] = diag(rng.uniform(-pi,pi))
    act = 0.
    for f in touch:
        ww = face(*f)
        aa = [e for e,_ in ww if e in V]
        c,_,q = jet(ww,U,V)
        if len(aa)==1:
            q += (1-c)*np.sum(np.abs(V[aa[0]][0])**2)
        act += q
    close(act,pred,"toral ring")
    check(act <= -.125)


def shift_checks():
    for b,d0,C,mu in [(.25,1,None,0),(.22,2,.18,.155),(.20,1,.12,0)]:
        d = (1+b*b)/d0
        for _ in range(400):
            t = rng.uniform(-pi,pi)
            u,v = rng.uniform(-1.2,1.2,2) if C else (0.,0.)
            w = rng.uniform(-4*pi,4*pi,4)
            lam = b*b
            k = density(t+sum(w),u+w[0]-w[2],v+w[1]-w[3])
            lhs = lam*k-d*np.sum(1-np.cos(w))+mu*np.sum(np.sin(w))
            for j in (0,1):
                if np.cos((w[j]-w[j+2])/2)<0:
                    w[j] += 2*pi
            a = (w[:2]+w[2:])/2
            x = np.cos((w[:2]-w[2:])/2)
            s = np.sin(t/2+sum(a))
            p = max(0,s)
            rhs = -4*d -8*lam*s*(1+s) + np.sum(2*(d*np.cos(a)+mu*np.sin(a))*x)
            rhs += np.sum(8*lam*p*(1-x)+4*lam*(1-x*x))
            if C:
                rhs += 4*lam**2*np.sum((p+x)**2*(1-x*x))/(C-lam*(1+p))+C*(u*u+v*v)
            check(lhs<=rhs+1e-10,"dual",lhs,rhs)
            stats["PI17"] += 1

def finite():
    fixture()
    two_checks()
    shift_checks()
    for t in np.linspace(2.35,pi,20):
        toral_single_check(t)
    toral_cube(np.full(6,pi/3))
    toral_cube(np.array([2.35,.23,.23,2.35,(2*pi-5.16)/2,(2*pi-5.16)/2]))
    for it in range(32):
        x = rng.normal(size=6)
        x -= np.mean(x)
        radius = min((2.35-pi/3)/x.max(),(-2.35-pi/3)/x.min())
        toral_cube(pi/3+x*radius*(1 if it%2 else rng.random()))
        for t0,b in [(np.arccos(-.8),3/20),(np.arccos(-.875),7/48)]:
            theta = t0 if it%3==0 else rng.uniform(t0,pi)
            su2_check(theta,rng.uniform(0,2*pi),b)
    controls()
    smooth_controls()
    propagation()
    oblique_controls()
    print("finite controls",dict(stats))


if __name__ == "__main__":
    certificates()
    window_constants()
    finite()

