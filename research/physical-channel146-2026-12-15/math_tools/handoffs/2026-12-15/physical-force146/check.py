"""Deterministic finite checks for F1-F116. Python 3 standard library. Only stdout."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import cos, exp, factorial, lcm, log, pi, sin, sqrt
from functools import lru_cache

checks = 0


def check(test, explanation):
    global checks
    checks += 1
    if not test:
        raise ArithmeticError(explanation)


def exponents():
    # Test the vertices of the affine bounds; a few interior margins are tiny.
    eps = Q(-1, 2)
    for a in (Q(2601, 10000), Q(3, 10), Q(1, 3)-Q(1, 10**8)):
        eta = (Q(1, 3)-a)/100000
        u = a+2*eta
        e, h, d = eps+5*eta, eps+30*eta, eps+42*eta
        small = Q(249, 1000)+2*eta
        ds = eps+small+14*eta
        check(2*ds<e and e+ds+3*small<0, "F6 initial chart")
        check(6*eta+u+h+2*eta<0 and u+d<0, "F8 contraction")
        check(2*d+3*u<0 and 2*d+4*u<1, "F13 columns")
        check(1+5*u+4*d<1+168*eta, "F34 d^4 u^4 * u")
        check(-1+3*u+300*eta<0, "F34 fourth-order loss")
        for v in (Q(24, 100), u):
            sigma, zeta, n = 5*eta-v/2,5*eta-v,v-4*eta
            check(n+zeta>0 and n+sigma>0 and n<v, "F29 scale")
            check(h-sigma<-v and d<2*sigma and d<zeta, "F26,F28")
            check(n-3-2*zeta<-v and n-3-2*sigma<-v, "F33 boundary")
            check(6*eta+Q(3, 2)*v+eps+20*eta<0, "F38 open lift")
        check(4*Q(249, 1000)+34*eta<1 and 4*a+u+4*eta<2, "F42")
        check(4*3+1<14<38 and 10>6, "F37,F46 event costs")
    eta = Q(1, 10**6)
    for x in (Q(1,10), Q(1,8), Q(1,5)):
        u=(1-x)/3
        check(3*u-1+84*eta<0 and u>x, "F51 medium regime")
        terms=(eps+u+x/2, eps+Q(3,2)*u-x/2, eps+2*u-Q(3,2)*x)
        check(max(terms)+25*eta<0, "F53 chart")
        check(u>Q(24,100) and 3*u+x==1, "F54 final block")
    check(Q(7,2)*Q(1,10)-Q(36,100)==Q(-1,100), "F55 small regime")
    for gamma in (Q(1,10),Q(12499,100000),Q(1,8)-Q(1,10**8)):
        eta=min(Q(1,10**7),(Q(1,2)-4*gamma)/24)
        check(4*gamma-Q(1,2)+12*eta<0, "F49 open endpoint")
    check(3*Q(1,3)-1==0 and Q(1,2)-4*Q(1,8)==0,
          "Neither endpoint has a spare power")
    for a in (Q(17,50), Q(9,25), Q(3,8)-Q(1,10**8)):
        eta=(Q(3,8)-a)/1000000
        r=a+2*eta
        d,h=eps+42*eta,eps+30*eta
        check(r+d+6*eta<0 and 2*d+3*r>0, "new range old XY smallness fails")
        check(2*d+4*r<1 and r+eps+26*eta<0, "F13 and recursive gauge")
        check(8*r-3+1000*eta<0, "F68 strongest remainder")
        check(4*r-Q(3,2)+220*eta<-14*eta, "F68 cubic remainder")
        check(2*r-1+220*eta<-14*eta, "F68 finite-volume correction")
        check(5*a-2+6*eta<0, "F56 spatial rounding")
        for u in (Q(24,100), Q(1,4), r):
            sigma=25*eta+max(-Q(1,4),-u)
            n=eta-sigma
            check(2*sigma>d>h and n<u-2*eta, "F62 mass and locality")
            check(n-3-2*sigma<-2*u, "F62 boundary")
            check(-4*u+2*eta-sigma<2*sigma, "F65 low point modes")
        check(2*d+3*r>0 and eps+Q(3,2)*r+26*eta>0, "old proof barriers")
    check(8*Q(3,8)-3==0, "F68 endpoint")
    for x in (Q(1,10),Q(1,6),Q(1,5)):
        v=Q(1,10**7)
        r=(1+x)/3-300*v
        j=r-x
        d=eps+42*v
        sigma=-x+25*v
        check(r>Q(24,100)+3*v and r>x, "F71 interval nonempty")
        check(2*eps+2*r+j==-900*v and d+j/2<=-2*x-108*v,
              "F71 entropy absorption and point inverse")
        check(4*r+2*x-2<=-1200*v, "F71 column cancellation")
        check(max(3*eps,4*eps+3*j,6*eps+4*r)<=-1-2*x, "F72")
        check(2*sigma>d and v-sigma<x, "F74 mass and locality")
        check(3*r+x-1-2*x+220*v==-680*v,"F78 per-tile error")
        check(r+2*x<1,"F78 rounding")
    check(3*Q(1,6)==Q(1,2), "F70 endpoint")
    for rho in (Q(1,12000),Q(1,10**7)):
        eta=rho/2000000
        for x in (Q(0),Q(1,10),Q(1,6),Q(1,5),Q(24,100),Q(1,4),Q(1,3),Q(3,8)-rho):
            r=min((1+x)/3,(3-x)/7)-300*eta
            j=eta+r-x
            check(r>max(Q(24,100),x)+3*eta, "F81 bridge")
            check(r<=Q(2,5)-300*eta, "F81 chart upper")
            check(2*eps+2*r+j<=-899*eta, "F82 entropy")
            check(eps+42*eta+j/2<=-Q(2,7)-4*x/7-107*eta,"F82 point inverse")
            check(4*eps+3*j<=-1-2*x-897*eta, "F82 triple contraction")
            check(6*eps+4*r<=-Q(9,7)-4*x/7-1200*eta, "F82 pressure remainder")
            rate=max(-1-2*x,-Q(9,7)-4*x/7,-Q(3,2))
            check(rate+x+3*r==-900*eta,"F84 terminal balance")
            check(-2+r<rate, "F84 spatial rounding")
            r3=min((1+x)/3,Q(1,2)-x/3)-300*eta
            j3=eta+r3-x
            rate3=max(-1-2*x,-Q(3,2))
            check(r3>max(Q(24,100),x)+3*eta, "F88 terminal bridge")
            check(r3<=Q(5,12)-300*eta and r3>=r, "F88 peak and old terminal")
            check(2*eps+2*r3+j3<=-899*eta, "F89 absorption")
            check(4*eps+3*j3<=-1-2*x-897*eta, "F89 fourth-moment cost")
            check(rate3+x+3*r3==-900*eta, "F95 new volume balance")
            check(eps+r3+50*eta<0 and r3-2<rate3, "F90 chart and F95 rounding")
            check(6*eps+2*r3+4*j3<=4*eps+3*j3, "F92 average in place of sup")
            check(rate3<=rate, "F87 improvement")
            if x==Q(1,4):
                check(6*eps+4*r3>rate3, "F87 old cubic loss really too large")
                check(3*eps+j3/2>rate3, "F87 old point inverse loss really too large")
                check(rate3==rate-Q(1,14), "F87 gain at middle scale")
    print("F6-F95   exact power budgets and endpoint obstructions")


# Exact rational matrix operations. No external linear algebra package.
def eye(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]


def transpose(a):
    return list(map(list,zip(*a)))


def plus(a,b,c=1):
    return [[u+c*v for u,v in zip(x,y)] for x,y in zip(a,b)]


def mul(a,b):
    bt=transpose(b)
    check(len(a[0])==len(b), "matrix dimensions")
    return [[sum((u*v for u,v in zip(x,y) if u and v),Q(0))
             for y in bt] for x in a]


def chain(*args):
    a=args[0]
    for factor in args[1:]:
        a=mul(a,factor)
    return a


def inv(a):
    n=len(a)
    c=[list(x)+y for x,y in zip(a,eye(n))]
    for j in range(n):
        r=next(i for i in range(j,n) if c[i][j])
        c[j],c[r]=c[r],c[j]
        c[j]=[x/c[j][j] for x in c[j]]
        for i in range(n):
            if i!=j and c[i][j]:
                v=c[i][j]
                c[i]=[x-v*y for x,y in zip(c[i],c[j])]
    check([x[:n] for x in c]==eye(n), "exact inversion")
    return [x[n:] for x in c]


def trace(a):
    return sum(row[i] for i,row in enumerate(a))


def qmul(a,b):
    w,x,y,z=a
    s,i,j,k=b
    return (w*s-x*i-y*j-z*k, w*i+x*s+y*k-z*j,
            w*j+y*s+z*i-x*k, w*k+z*s+x*j-y*i)


def conj(a):
    return (a[0],-a[1],-a[2],-a[3])


def qsub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def curve():
    # Two neighboring, noncommuting plaquettes. D is injective on this open graph.
    vertices=list(product(range(3),range(2)))
    edges=[]
    for x,y in vertices:
        if x<2:
            edges.append(((x,y),(x+1,y)))
        if y<1:
            edges.append(((x,y),(x,y+1)))
    one=(Q(1),Q(0),Q(0),Q(0))
    u={e:one for e in edges}
    u[((0,0),(1,0))]=(Q(3,5),Q(4,5),Q(0),Q(0))
    u[((1,0),(2,0))]=(Q(5,13),Q(0),Q(12,13),Q(0))
    paths=[(((x,0),(x+1,0),(x+1,1)),((x,0),(x,1),(x+1,1))) for x in (0,1)]
    zero=(Q(0),)*4
    def basis(i,k):
        return (Q(0), Q(k==3*i),Q(k==3*i+1),Q(k==3*i+2))
    def derivative_on_points(k):
        data=[]
        for x,y in edges:
            z1,z2=basis(vertices.index(x),k),basis(vertices.index(y),k)
            h=u[x,y]
            data.extend(qsub(z1,qmul(qmul(h,z2),conj(h)))[1:])
        return data
    def path(p,k=None):
        a,b=p[:2],p[1:]
        if k is None:
            return qmul(u[a],u[b])
        if 3*edges.index(a)<=k<3*edges.index(a)+3:
            return qmul(basis(edges.index(a),k),qmul(u[a],u[b]))
        if 3*edges.index(b)<=k<3*edges.index(b)+3:
            return qmul(u[a],qmul(basis(edges.index(b),k),u[b]))
        return zero
    n,m=len(edges)*3,len(vertices)*3
    D=transpose([derivative_on_points(k) for k in range(m)])
    B=transpose([[v for a,b in paths for v in qsub(path(a,k),path(b,k))]
                 for k in range(n)])
    BD=mul(B,D)
    for k in range(m):
        expected=[]
        for a,b in paths:
            f=qsub(path(a),path(b))
            expected.extend(qsub(qmul(basis(vertices.index(a[0]),k),f),
                                 qmul(f,basis(vertices.index(a[-1]),k))))
        check(expected==[r[k] for r in BD], "F10 endpoint formula")
    dt,bt=transpose(D),transpose(B)
    G=plus(mul(bt,B),mul(D,dt))
    zh=mul(inv(mul(dt,D)),dt)
    H=mul(D,zh)
    I=eye(n)
    S=plus(I,H,-1)
    check(mul(S,S)==S and trace(S)==3, "F27 rank")
    Gm=plus(G,I,Q(1,7))
    R=inv(Gm)
    Cs=mul(inv(plus(chain(S,Gm,S),H)),S)
    lhs=plus(Cs,chain(S,R,S),-1)
    rhs=chain(Cs,bt,BD,zh,R,S)
    check(lhs==rhs, "F27 exact compressed resolvent identity")
    gap=trace(lhs)
    check(gap<0, "F27 dropping BD changes this Wilson pair")
    E=[row[:] for row in D]
    E[1][4]+=Q(1,17)
    zstar=mul(inv(mul(dt,E)),dt)
    perturb=plus(E,D,-1)
    zdelta=plus(zh,zstar,-1)
    check(zdelta==chain(zh,perturb,zstar)==chain(zstar,perturb,zh),
          "F94 two inverse perturbation orders")
    check(zdelta!=[[Q(0)]*n for i in range(m)], "F94 nonzero perturbation")
    J=inv(mul(transpose(E),E))
    J0=inv(mul(dt,D))
    cm=plus(mul(dt,perturb),mul(transpose(perturb),E))
    check(plus(J0,J,-1)==chain(J0,cm,J), "F90 compressed point inverse difference")
    l=[[Q(i==j==1) for j in range(m)] for i in range(m)]
    low=chain(Cs,bt,BD,l,zh,R,S)
    high=chain(Cs,bt,BD,plus(eye(m),l,-1),zh,R,S)
    check(plus(low,high)==lhs, "F93 low and high pieces add to full difference")
    v=next(col for col in transpose(low) if any(col))
    vv=sum(a*a for a in v)
    image=[[a*b/vv for b in v] for a in v]
    check(mul(image,low)==low and trace(image)==1, "F93 projected image rank")
    check(plus(mul(image,lhs),mul(plus(I,image,-1),high))==lhs,
          "F93 full difference on low image")
    for mass2 in (Q(1,7),Q(1,49)):
        RD=inv(plus(mul(dt,D),eye(m),mass2))
        ZD=mul(RD,dt)
        ZE=mul(inv(plus(mul(transpose(E),E),eye(m),mass2)),transpose(E))
        diff=plus(D,E,-1)
        rhs=plus(chain(RD,transpose(diff),plus(I,mul(E,ZE),-1)),
                 chain(ZD,diff,ZE),-1)
        check(plus(ZD,ZE,-1)==rhs, "F30 point inverse perturbation")
        RG=inv(plus(G,I,mass2))
        y=chain(RD,RD,dt)
        lhs=chain(RG,D,RD,dt)
        rhs=plus(mul(D,y),chain(RG,bt,BD,y),-1)
        check(lhs==rhs and lhs!=mul(D,y), "F64 resolvent commutator")
    print("F10,F27,F64  nonflat Wilson pair, tr(Cs-P R P) =",gap)


# Three independent Gaussian variables. Dictionaries encode exact polynomial coefficients.
ZERO=(0,0,0)
ONE={ZERO:Q(1)}


def const(c):
    return {ZERO:Q(c)} if c else {}


def add(*args):
    out={}
    for p in args:
        for k,v in p.items():
            out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if v}


def scale(p,x):
    return {k:v*x for k,v in p.items() if v*x}


def times(*args):
    p=ONE
    for q in args:
        out={}
        for a,v in p.items():
            for b,w in q.items():
                k=tuple(x+y for x,y in zip(a,b))
                out[k]=out.get(k,0)+v*w
        p={k:v for k,v in out.items() if v}
    return p


def derivative(p,i):
    return {tuple(j-(k==i) for k,j in enumerate(a)):v*a[i]
            for a,v in p.items() if a[i]}


def moment(k):
    return 0 if k%2 else factorial(k)//(2**(k//2)*factorial(k//2))


def mean(p):
    return sum((v*moment(a)*moment(b)*moment(c) for (a,b,c),v in p.items()),Q())


def substitute(p,x):
    return add(*(scale(times(*(x[i] for i,k in enumerate(keys) for _ in range(k))),v)
                 for keys,v in p.items()))


def transport():
    axis=range(3)
    variables=[{tuple(int(i==j) for i in axis):Q(1)} for j in axis]
    # Four signed edge logarithms with the same three independent modes.
    L=[((1,0,2),(2,-1,0),(0,2,1)),((1,2,-1),(-2,0,1),(1,2,3)),
       ((-1,2,1),(1,-1,2),(-3,1,0)),((2,2,-2),(1,0,1),(2,-1,2))]
    edges=[[add(*(scale(x,Q(c,10)) for c,x in zip(row,variables))) for row in e]
           for e in L]
    def triple(x,y,z):
        return add(*(add(times(x[i],y[(i+1)%3],z[(i+2)%3]),
                         scale(times(x[i],y[(i+2)%3],z[(i+1)%3]),-1)) for i in axis))
    cubic=add(*(triple(*p) for p in combinations(edges,3)))
    grad=[derivative(cubic,i) for i in axis]
    b=[scale(add(p,const(-mean(p))),Q(1,3)) for p in grad]
    bp=[derivative(p,k) for p in b for k in axis]
    check(all(mean(p)==0 for p in b), "F18 centered")
    check(all(bp[i*3+j]==bp[j*3+i] for i,j in product(axis,repeat=2)), "F20 symmetric")
    var=sum(mean(times(p,p)) for p in b)
    jac=sum(mean(times(p,p)) for p in bp)
    check(jac==2*var and var>0, "F21 centered pairings")
    check(sum(mean(times(p,x)) for p,x in zip(grad,b))==3*var, "F19 lower")
    uncentered=mean(times(cubic,cubic))/2
    normal=add(cubic,*(scale(x,-mean(p)) for x,p in zip(variables,grad)))
    check(mean(times(normal,normal))==var+jac, "F22 projected cubic")
    check(uncentered>(jac+var)/2, "F18 discarded linear term is real")
    J3=add(*(times(p,p) for p in b+bp))
    J4=add(*(times(p,p,p,p) for e in edges for p in e))
    for J in (J3,J4):
        first=add(*(times(derivative(J,i),b[i]) for i in axis))
        second=add(*(times(derivative(derivative(J,i),j),b[i],b[j])
                     for i,j in product(axis,repeat=2)))
        check(mean(first)==0 and mean(second)!=0, "F24 zero linear, nonzero quadratic")
    check(mean(add(*(times(bp[3*i+j],b[i],b[j]) for i,j in product(axis,repeat=2))))==0,
          "F19 odd term in trial expansion")
    tensor=[[[mean(derivative(bp[3*i+j],k))/2 for k in axis]
             for j in axis] for i in axis]
    gram=[[trace(mul(x,y)) for y in tensor] for x in tensor]
    trace2=trace(mul(gram,gram))
    bz=[add(*(times(bp[3*i+j],b[j]) for j in axis)) for i in axis]
    norm_sq=sum(mean(times(x,x)) for x in bz)
    check(norm_sq<=40*trace2, "F58 cubic Wick projection norm")
    for i,j in product(axis,repeat=2):
        check(mean(times(b[i],b[j]))==2*gram[i][j], "F58 second-chaos covariance")
        check(mean(times(bz[i],variables[j]))==4*gram[i][j],
              "F58 first-chaos projection")
    for i in axis:
        check(derivative(J3,i)==add(scale(bz[i],2),
              *(scale(variables[j],8*gram[i][j]) for j in axis)), "F58 J3 gradient")
    tet=sum(tensor[i][j][k]*trace(chain(tensor[i],tensor[j],tensor[k]))
            for i,j,k in product(axis,repeat=3))
    check(mean(substitute(cubic,b))==8*tet and abs(tet)<=trace2, "F58 tetrahedron")
    check(tet!=0, "F58 nonzero tetrahedron")
    for v in [[Q(c,10) for c in row] for e in L for row in e]:
        val=add(*(scale(p,c) for p,c in zip(b,v)))
        matrix=[[sum(v[i]*tensor[i][j][k] for i in axis)
                 for k in axis] for j in axis]
        square=mul(matrix,matrix)
        m2=mean(times(val,val))
        m4=mean(times(val,val,val,val))
        check(m2==2*trace(square), "F92 centered quadratic variance")
        check(m4==12*trace(square)**2+48*trace(mul(square,square)),
              "F92 exact centered fourth moment")
        check(m4<=15*m2*m2, "F92 fourth-moment upper bound")
    bz2=[add(*(times(substitute(bp[3*i+j],b),b[j]) for j in axis)) for i in axis]
    for i in axis:
        trial=scale(add(substitute(b[i],b),const(-mean(b[i])+mean(grad[i])/3)),2)
        check(trial==bz2[i], "F92 Hessian times trial")
    print("F92      E||B'(z)z||^2 =",sum(mean(times(p,p)) for p in bz2))
    print("F18-F24  exact centered correction =", (var+jac)/2,
          "uncentered =", uncentered)
    print("F58      E[P3(B(g))] =",8*tet,"Tr(A^2) =",trace2)


def determinant3(t):
    return (t[0][0]*(t[1][1]*t[2][2]-t[1][2]*t[2][1])
            -t[0][1]*(t[1][0]*t[2][2]-t[1][2]*t[2][0])
            +t[0][2]*(t[1][0]*t[2][1]-t[1][1]*t[2][0]))


def low_frequency_triples():
    # A tiny dyadic model of F76. The positive mass difference does not
    # commute with the matrix dominating all covariances.
    n=4
    U=[[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]]
    def outer(v,c):
        return [[c*x*y for y in v] for x in v]
    frequencies=(Q(1),Q(1,2),Q(1,4),Q(1,8))
    bands=[outer(v,1/(n*w*w)) for v,w in zip(U,frequencies)]
    R=plus(plus(bands[0],bands[1]),plus(bands[2],bands[3]))
    E=outer((1,0,1,2),Q(1,12))  # E <= I/2 <= R
    check(mul(E,R)!=mul(R,E),"F76 noncommuting positive matrices")
    I=eye(n)
    tensor=[]
    for i,j,k in product(range(n),repeat=3):
        s=sorted((i,j,k))
        if s[-1]-s[0]<=1:
            tensor.append((i,j,k,Q((-1)**sum(s)*(1+s[1]),5)))
    def q(a,b,c):
        return sum(x*y*a[i][p]*b[j][r]*c[k][s]
                   for i,j,k,x in tensor for p,r,s,y in tensor
                   if a[i][p] and b[j][r] and c[k][s])
    total=Q()
    for i,j in product(range(n),repeat=2):
        w,v=frequencies[i],frequencies[j]
        value=q(E,bands[i],bands[j])
        total+=value
        check(value>=0, "F76 positive contraction")
        if max(w,v)>=Q(1,2):
            small=bands[j] if w>=v else bands[i]
            check(value<=q(E,I,small)/max(w,v)**2,"F76 replace high root first")
        else:
            limit=Q()
            for k in range(n):
                order=sorted((i,j,k))
                highest=frequencies[order[0]]
                bound=q(I,bands[order[1]],bands[order[2]])/highest**2
                check(q(bands[k],bands[i],bands[j])<=bound,"F76 order all three roots")
                limit+=bound
            check(value<=q(R,bands[i],bands[j])<=limit, "F76 fully low contraction")
    check(total==q(E,R,R), "F76 decomposition")
    print("F75-F77  noncommuting positive triple =",total)


def exact_flat(n):
    """H48, all five terms. Cyclotomic ring arithmetic, no floating Fourier sums."""
    # z = exp(2 pi i/n), z^2 = c z - 1. Each integer pair represents a+b z.
    c={2:-2,3:-1,4:0,6:1}[n]
    def star(x):
        return (x[0]+c*x[1],-x[1])
    def prod(x,y):
        a,b=x
        d,e=y
        return (a*d-b*e,a*e+b*d+c*b*e)
    roots=[(1,0)]
    root=(-1,0) if n==2 else (0,1)
    for j in range(n):
        roots.append(prod(roots[-1],root))
    check(roots.pop()==(1,0), "cyclotomic closure")
    check(all(prod(z,star(z))==(1,0) for z in roots), "roots are unit")
    sites=list(product(range(n),repeat=4))
    vol=n**4
    axis=range(4)
    step=[n**(3-i) for i in axis]
    @lru_cache(None)
    def shift(x,i,sign=1):
        j=step[i]
        return x + (((x//j+sign)%n)-(x//j)%n)*j
    neg=[sum((-k%n)*s for k,s in zip(coord,step)) for coord in sites]
    phase=[[roots[x*y%n] for y in range(n)] for x in range(n)]
    def ifft(vals):
        # The inverse factor 1/vol is in the common denominator below.
        for j in step:
            w=[None]*vol
            for row in range(vol):
                col=(row//j)%n
                begin=row-col*j
                a=b=0
                for y in range(n):
                    r,t=prod(vals[begin+y*j],phase[col][y])
                    a+=r
                    b+=t
                w[row]=(a,b)
            vals=w
        check(all(b==0 for a,b in vals), "real position coefficients")
        return [a for a,b in vals]
    width=lcm(*range(1,17))
    den=vol*width**2
    C=[[[] for j in axis] for i in axis]
    Z=[[] for i in axis]
    laplace_trace=Q()
    for k in sites:
        d=[(1-roots[x][0],-roots[x][1]) for x in k]
        lam=sum(prod(w,star(w))[0] for w in d)
        v=width//lam if lam else 0
        if lam:
            laplace_trace+=Q(1,lam*vol)
        for i in axis:
            Z[i].append(tuple(r*v*width for r in star(d[i])))
            for j in axis:
                a,b=prod(d[i],star(d[j]))
                C[i][j].append((v*width*(i==j)-v*v*a,-v*v*b))
    C=[[ifft(t) for t in r] for r in C]
    Z=[ifft(z) for z in Z]
    cii=Q(C[0][0][0],den)
    long=Q(vol-1,4*vol)
    check(4*cii==3*laplace_trace, "F18 transverse count")
    check(Q(Z[0][0]-Z[0][step[0]],den)==long, "F31 longitudinal count")
    cross=0
    for i,j in product(axis,repeat=2):
        check(all(C[i][j][x]==C[j][i][neg[x]] for x in range(vol)), "transpose")
        for x in range(vol):
            a=Z[j][x]+Z[j][shift(x,i)]
            b=Z[i][neg[x]]+Z[i][shift(neg[x],j)]
            cross+=3*C[i][j][x]*a*b
    faces=[((i,None,1),(j,i,1),(i,j,-1),(j,None,-1)) for i,j in combinations(axis,2)]
    def covariance(p,q,x):
        out=[]
        for i,r,u in p:
            y=x if r is None else shift(x,r)
            out.append([u*v*C[i][j][y if s is None else shift(y,s,-1)] for j,s,v in q])
        return out
    quartic=Q()
    # Expand four quaternion exponentials by degree partitions without using
    # the dot-product version of the quartic in H48.
    for p in faces:
        a=covariance(p,p,0)
        check(Q(sum(map(sum,a)),den)==2*long, "flat face stiffness")
        for degrees in product(range(5),repeat=4):
            if sum(degrees)!=4:
                continue
            i,j,k,l=[h for h,dg in enumerate(degrees) for _ in range(dg)]
            # Wick of Re[(i.color)(j.color)(k.color)(l.color)].
            v=(9*a[i][j]*a[k][l]-3*a[i][k]*a[j][l]+9*a[i][l]*a[j][k])
            div=1
            for dg in degrees:
                div*=factorial(dg)
            quartic+=Q(v,den*den*div)
    triples=list(combinations(axis,3))
    cubic=0
    # Direct all sixteen minors compared with expansion along the fourth column.
    sign=(1,-1,1)
    for p,q in product(faces,repeat=2):
        for x in range(vol):
            a=covariance(p,q,x)
            s=determinant3([[a[i][j]+sign[i]*a[3][j]+sign[j]*a[i][3]
                            +sign[i]*sign[j]*a[3][3] for j in range(3)] for i in range(3)])
            cubic+=3*s
            if n==2 or x in (0,1,vol-1):
                direct=sum(determinant3([[a[i][j] for j in cols] for i in rows])
                           for rows,cols in product(triples,repeat=2))
                check(s==direct, "H48 minors")
    terms=(-4*cii,-8*cii*long,Q(cross,den**3),quartic,Q(cubic,den**3))
    value=sum(terms)
    print("H48 N=%d  %s, %.10f"%(n,value,float(value)))
    if n==2:
        print("          five terms", " ".join(map(str,terms)))
    return terms


def local_polynomial():
    # On the long cycle T_m(1-Laplace/2) is half the sum of the two m-step shifts.
    size=23
    I=eye(size)
    def shifts(k):
        return [[Q((i-j)%size in (k%size,-k%size),2) for j in range(size)]
                for i in range(size)]
    lap=plus(plus(I,I),shifts(1),-2)
    inv_mass=inv(plus(lap,I,Q(1,2)))
    x=plus(I,lap,Q(-1,2))
    a,b=I,x
    for n in range(1,9):
        t=plus(mul(x,b),a,Q(-1))
        t=plus(t,mul(x,b))
        a,b=b,t
        check(t==shifts(n+1), "F29 Chebyshev cycle")
        denom=(Q(2**(n+1))+Q(1,2**(n+1)))/2
        p=mul(inv_mass,plus(I,t,-1/denom))
        check(all(not p[0][i] for i in range(n+1,size-n)), "F29 exact support")
        check(sum(abs(v-w) for v,w in zip(inv_mass[0],p[0]))==2/denom,
              "F29 exact row residual")
    print("F29      n=8, exact row error =",2/denom)


def mat_power(a,k):
    p=eye(len(a))
    while k:
        if k%2:
            p=mul(p,a)
        k//=2
        if k:
            a=mul(a,a)
    return p


def chess():
    # A is an entrywise positive insertion, self-adjoint but not positive semidefinite.
    S=[[4,1],[1,2]]
    A=[[1,2],[2,1]]
    for R in range(5,28):
        for d in range(2,R//2+1):
            m=2*(R//(2*d))
            check(R<=2*m*d and m*d<=R and m%2==0, "F40 time floor")
            Z=trace(mat_power(S,R))
            za=trace(mat_power(A,m))
            ins=trace(mul(A,mat_power(S,R-d)))
            check(ins**(m*R)<=za**R*Z**(m*(R-d)), "F40 time leftover")
            for r1 in range(0,d):
                for r2 in (0,d-r1):
                    # A subinterval [r1,r1+r2] and its mirror in the next tile.
                    starts=[j*d+(r1 if j%2==0 else d-r1-r2) for j in range(4)]
                    check(all(x+r2<=y for x,y in zip(starts,starts[1:]+[4*d+starts[0]])),
                          "F46 reflected witness intervals")
    matrices=([[1,5],[2,4]],[[3,1],[6,1]],[[2,3],[1,5]],[[1,5],[3,2]])
    lhs=trace(chain(*matrices))**4
    rhs=1
    for m in matrices:
        rhs*=trace(mat_power(mul(transpose(m),m),2))
    check(lhs<=rhs,"F46 mirror product when the marked event is off-center")
    print("F40,F46  even powers with time leftovers and off-center mirrors")


def qexp(x):
    r=sqrt(sum(u*u for u in x))
    a=sin(r)/r if r else 1
    return (cos(r),*(u*a for u in x))


def qlog(w):
    from math import atan2
    r=sqrt(sum(v*v for v in w[1:]))
    a=atan2(r,w[0])/r if r else 1
    return tuple(a*u for u in w[1:])


def qchain(*args):
    out=args[0]
    for b in args[1:]:
        out=qmul(out,b)
    return out


def qclose(a,b,label):
    check(max(abs(x-y) for x,y in zip(a,b))<3e-12,label)


def seam():
    for r in (2,3,7,17):
        for theta in (1e-5,.6,pi-1e-5):
            target=qexp((0.,theta,0.))
            h=qchain(qexp((.0002,-.0003,.0005)),target)
            a=qlog(qmul(target,conj(h)))
            gauges=[qexp(tuple(c*t/r for c in a)) for t in range(r)]
            temporal=[(1.,0.,0.,0.)]*(r-1)+[h]
            residual=qexp(tuple(-c/r for c in a))
            changed=[]
            for t in range(r):
                b=qchain(gauges[t],temporal[t],conj(gauges[(t+1)%r]))
                qclose(b,residual if t<r-1 else qmul(residual,target),
                       "F51 seam distributed on the left")
                changed.append(b)
            qclose(qchain(*changed),h,"F51 temporal product")
            first=qexp((.2,.3,.4))
            other=qexp((.7,-.5,.1))
            q1=qexp((-.3,.2,.8))
            q2=qexp((.6,-.1,.4))
            j0=qmul(first,conj(other))
            jr=qmul(qmul(q1,first),conj(qmul(q2,other)))
            qclose(jr,qchain(q1,j0,conj(q2)),"F51 closed face stitching")
            d=100*r
            lows=[]
            for phase in (0.,2*theta,-2*theta):
                masses=[4*sin((2*pi*j+phase)/(2*r))**2 for j in range(r)]
                lows.append(sum(x<1/d**2 for x in masses))
            check(lows in ([1,1,1],[1,0,0]), "F53 low holonomy projections")
            check(sum(lows)==(1 if theta==.6 else 3),"near-center low modes are retained")
    n0=(0.,0.,1.,0.)
    for a in (.003,.12,-.02):
        n=(0.,sin(a),cos(a),0.)
        h=qsub((1.,0.,0.,0.),qmul(n0,n))
        norm=sqrt(sum(v*v for v in h))
        g=tuple(v/norm for v in h)
        qclose(qchain(g,n,conj(g)),n0,"F52 simultaneous spatial alignment")
    print("F51-F53  seam product unchanged, one or three low time colors retained")


def force():
    # Positive transfer family S_x = [[1,q],[q,1]], q=exp(-x).
    # A_q and p'' computed directly from the even binomial expansion.
    from math import comb
    def p(r,x):
        q=exp(-x)
        a=[2*comb(r,k)*q**k if k%2==0 else 0. for k in range(r+1)]
        z=sum(a)
        mean=sum(k*v for k,v in enumerate(a))/z
        var=sum((k-mean)**2*v for k,v in enumerate(a))/z
        return log(z)/r,mean/r,var/r
    for r in (2,3,4,11):
        for x in (.2,.5,.8,2.):
            a,b,c=p(r,x)
            d,e,f=p(2*r,x)
            h=1e-5
            dp=(p(r,x+h)[0]-p(2*r,x+h)[0]-p(r,x-h)[0]+p(2*r,x-h)[0])/(2*h)
            check(a>=d and c>=0 and f>=0, "F47 convexity")
            check(abs(dp-(e-b))<2e-9,"F47 force sign")
    # Sharp square-root interpolation example on 0 <= x <= 1.
    for m in (2,11,29):
        q=1/(2*pi*m)
        unit=q*q
        check(abs(2*pi*m*unit-sqrt(unit))<1e-14,"F48 convex ripple")
        check(unit<sqrt(unit),"F48 one cannot differentiate a sup error")
    print("F47-F49  positive trace derivative and a square-root loss example")


def controls():
    for y in (1,3,17):
        for ratio in (1,20,100):
            x=y*ratio
            check(abs(y*(2*pi/x)-2*pi/ratio)<1e-13,"Maxwell aspect ratio")
    phases=[2*pi*j/64 for j in range(64)]
    check(abs(sum(sin(t)**2 for t in phases)/64-.5)<1e-14,"Abelian seam phase")
    for theta in (0.,.17,pi/2,pi-.2,pi):
        trunc=4/pi**2*sum((1-cos(2*j*theta))/j**4 for j in range(1,1001))
        closed=4*theta**2*(pi-theta)**2/(3*pi*pi)
        check(abs(trunc-closed)<8/(3*pi*pi*1000**3)+1e-14,"F43 Fourier tail")
    print("F43      Fourier tail, U(1) phase, Maxwell aspect-ratio check")


def thermal_corrections():
    # Direction moments from E(G^a)=E(|G|^a)E(n^a), G isotropic in three dimensions.
    def sphere(a,b=0,c=0):
        den=1
        for k in range(3,3+a+b+c,2):
            den*=k
        return Q(moment(a)*moment(b)*moment(c),den)
    A=3*sphere(4)
    B=3*sphere(6)
    A2=3*sphere(8)+6*sphere(4,4)
    alpha=-(1+A)/24
    alpha2=(1+2*A+A2)/(24**2)
    kappa=(B-1)/720-alpha2/2-alpha/6
    check((alpha,alpha2,kappa)==(Q(-1,15),Q(17,3780),Q(61,7560)), "F86 moments")
    coefficients=(1,-factorial(5)*alpha/2,
                  (factorial(8)*alpha2/2-factorial(7)*kappa)/2)
    check(coefficients==(1,4,25), "F86 dispersion")
    k=[6*Q(v,z) for v,z in zip(coefficients,[90,945,9450])]
    x=[v*(2-Q(1,2**(3+2*i))) for i,v in enumerate(k)]
    check(k==[Q(1,15),Q(8,315),Q(1,63)], "F86 heat coefficients")
    check(x==[Q(1,8),Q(1,20),Q(85,2688)], "F86 X coefficients")
    for n,answer in ((4,Q(3,8)),(6,Q(9,38)),(8,Q(1,6))):
        check(min(Q(1,n-2),Q(9,7*n-4),Q(3,2*n))==answer,"F86 resolution")
    for n,answer in ((4,Q(3,8)),(6,Q(1,4)),(8,Q(1,6))):
        check(min(Q(1,n-2),Q(3,2*n))==answer,"F87 improved resolution")
    print("F86      K:",*k,"X:",*x,"after removal of powers of pi")


def spectral_counts():
    # A finite positive spectrum checks the finite inequalities before taking limits.
    roots=[Q(1),Q(3,4),Q(2,3),Q(1,2),Q(1,2),Q(1,7)]
    def heat(t):
        return sum(r**t for r in roots)
    for n in (2,3,10,31):
        p=[r**n/heat(n) for r in roots]
        check(heat(n)**2<=heat(n-1)*heat(n+1), "F96 convexity")
        shannon=-sum(float(x)*log(x) for x in p)
        check(abs(shannon-log(heat(n))+n*sum(float(x)*log(r) for x,r in zip(p,roots)))
              <1e-13, "F96 entropy identity")
        for r in roots:
            lower=sum(x for x,y in zip(p,roots) if y>=r)
            upper=sum(x for x,y in zip(p,roots) if y<=r)
            check(lower<=heat(n+1)/heat(n)/r, "F97,F99 tilt to lower energies")
            check(upper<=heat(n-1)/heat(n)*r, "F97,F99 tilt to higher energies")
            count=sum(y>=r for y in roots)
            check(count*r**n<=heat(n), "F98,F102 integrated count")
        for d in range(1,len(p)+1):
            check(max(sum(x) for x in combinations(p,d))==sum(p[:d]),
                  "F100 highest weights maximize trace")
        check(heat(n)**2/heat(2*n)==1/sum(x*x for x in p), "F101 collision inverse")
    # Normalize the universal coefficient A to one. All Legendre identities are rational.
    for t in (Q(1,4),Q(2,3),Q(1),Q(9,7),Q(2),Q(20)):
        e=3/t**4
        s=t*e+t**(-3)
        check(s==4/t**3 and s**4==Q(256,27)*e**3, "F98 Legendre pair")
        check(1+e-s==(t-1)**2*(t*t+2*t+3)/t**4, "F99 rate nonnegative")
        check(1+e-s==-(t-1)*e-t**(-3)+1, "F99 tilt sign")
        for z in (Q(1,2),Q(3,2),Q(3),Q(7)):
            check(z*e+z**(-3)>=s, "F98 minimizing tilt")
    check(2-Q(1,8)==Q(15,8), "F101 collision exponent")
    check(27*Q(15,32)**4>Q(7,8)**3, "F101 strict loss of collision budget")
    for rho in (Q(1,100),Q(1,1000000)):
        a=Q(3,8)-rho/4
        for density in (0,-4*a,-2,-3):
            s=min(-Q(density)/4,a)
            check(max(s+density,-3*s)<=max(3*Q(density)/4,-Q(9,8)+rho),
                  "F102 low-energy optimization")
    print("F96-F102 trace tilts, entropy, Legendre pairing and collision-rank loss")


def integer_time_barrier():
    # The power-law surrogate h(n)=n^-3 has exactly rational tilt costs.
    for length in (5,13):
        for r in (2,length//2,length):
            slopes=[]
            for sign in (-1,1):
                def tilt(n):
                    return Q(3,n**4)+Q(sign if n==r else 0,8*r**5)
                slopes.append(tilt(r)*r**4)
                for n,m in product(range(2,length+1),repeat=2):
                    tangent=Q(1,n**3)+(n-m)*tilt(n)
                    gap=Q(1,m**3)-tangent
                    check(gap>=Q((n-m)**2,length**5) and (gap==0)==(n==m),
                          "F104 perturbed spectral tangent separation")
            check(slopes[1]-slopes[0]==Q(1,4*r), "F104 unavoidable first difference")
    roots=[Q(1),Q(3,4),Q(2,3),Q(2,3),Q(1,9),Q(1,10)]
    n=len(roots)
    projections=[]
    for k in range(n):
        projections.append([[Q(i==j) if min(i,j)<k else Q(1,n-k)
                             for i in range(n)] for j in range(n)])
    op=[[roots[-1]*a for a in row] for row in eye(n)]
    for j in range(n-1):
        op=plus(op,projections[j],roots[j]-roots[j+1])
    check(min(min(row) for row in op)>0 and op==transpose(op),"F104 strict kernel")
    prev=[[Q(0)]*n for j in range(n)]
    for s,p in zip(roots,projections):
        band=plus(p,prev,-1)
        check(trace(band)==1 and mul(band,band)==band,"F104 orthogonal spectral layer")
        check(mul(op,band)==[[s*a for a in row] for row in band],"F104 exact eigenpair")
        prev=p
    print("F103-104 perturbed tangents and strictly positive transfer realization")


def rank_approximation():
    roots=[Q(1),Q(5,6),Q(1,2),Q(1,2),Q(1,3),Q(2,7)]
    for p,r in product((1,2,3,7),(2,3,11)):
        weights=[v**(p*r) for v in roots]
        for k in range(len(roots)+1):
            tail=sum(weights[k:])/sum(weights)
            best=max(sum(x) for x in combinations(weights,k))/sum(weights)
            check(tail+best==1, "F105 optimal retained and discarded weights")
        check(Q(4,p**3)*Q(1,15)==Q(4,15*p**3),"F106 rank exponent")
    check(Q(4,15*2**3)==Q(1,30), "F106 Hilbert-Schmidt exponent")
    for p in (Q(1),Q(5,4),Q(4,3),Q(2),Q(3)):
        check((Q(4,p**3)>Q(15,8))==(p**3<Q(32,15)), "F107 transition")
        for y in (Q(1,3),Q(3,4),Q(5,4)):
            e=3*y**4
            s=4*y**3
            check(p**(-3)+p*e-s==p**(-3)*(1+3*(p*y)**4-4*(p*y)**3),
                  "F107 rescaled rate")
    print("F105-107 Schatten rank thresholds and rescaled tail exponents")


def maximal_forces():
    # f(x)=x^2/2-4x.  Each tangent cap gives a different convex comparison.
    for m in (8,16,32):
        w=Q(1,m)
        d=w*w
        bounds=[]
        for i in range(8*m+1):
            x=1+i*w/8
            z=Q((x+w)*4//w,4)*w
            if z<x+w:
                z+=w/4
            check(x+w<=z<=x+5*w/4, "F111 mesh")
            check(abs(x-z)+w/8<2*w, "F111 tangent survives regularization")
            check(d<=(z-x)**2<4*d, "F111 sharp simultaneous scale")
            for j in range(5):
                slope=x-4+Q(j,4)*(z-x)
                a=slope+4
                gap=(x*x/2-4*x-slope*x)-(a*a/2-4*a-slope*a)
                check(0<=gap<=2*d, "F111 supporting slope offset")
            bounds.append((z-x)**2)
        check(d<=sum(bounds)/len(bounds)<=8*4*d, "F111 total slope costs")
    for x in (Q(0),Q(1,4),Q(3,8),Q(1),Q(10)):
        rate=max(-1-2*x,-Q(9,8)-max(Q(3,8),x))
        if x<=Q(3,8):
            check(rate==max(-1-2*x,-Q(3,2)), "F110 short window")
        else:
            check(rate+x==-Q(9,8),"F110 long window")
    for d in (Q(1,16),Q(1,256),Q(1,4096)):
        for u in (1,4,16,256):
            step=sqrt(d/u)
            check(step<=.5 and abs((2*d/step+2*step*u)**2-16*d*u)<1e-12,
                  "F109 optimized two-sided slope")
    for end in (3,10,100):
        margin=Q(1,16*2**end)
        value=Q(0)
        last=Q(1)
        for j in range(2,end+1):
            d=Q(1,2**j)
            lo,hi=Q(5,8)*d,Q(7,8)*d
            check(lo>margin and hi+margin<d and hi<last, "F109 disjoint cusp intervals")
            value+=(hi-lo)/d
            last=lo
        check(value==Q(end-1,4), "F109 logarithmic cost at the second moment")
    print("F108-111 simultaneous force slopes, tangent caps and maximal normalization")


def rectangular_boxes():
    # Finite arithmetic of the four one-axis steps and of the length weights.
    boxes=list(product((5,13),repeat=4))+[(7,9,11,37),(17,8,7,101)]
    def cost(b):
        return sum(Q(1,n) for n in b)
    for n in boxes:
        check(cost(n)<=Q(4,min(n)), "F112 sum of directional bounds")
        for m in boxes:
            common=tuple(max(i,j) for i,j in zip(n,m))
            for q in (n,m):
                path=[common[:i]+q[i:] for i in range(5)]
                check(all(cost(a)>=cost(b) for a,b in zip(path,path[1:])),
                      "F112 coordinatewise monotonicity")
                check(sum(cost(a)-cost(b) for a,b in zip(path,path[1:]))
                      ==cost(q)-cost(common), "F112 telescope")
            ref=(max(common),)*4
            check(abs(cost(n)-cost(ref))<=Q(4,min(n)), "F113 common cube comparison")
            check(abs(cost(n)-cost(m))*min(n+m)<=4,"F114 shorter length weight")
    print("F112-114 simultaneous rectangular periods and common reference cube")
    for alpha in (Q(0),Q(1,20),Q(1,16)-Q(1,10**8)):
        delta=Q(1,16)-alpha
        check(1-Q(9,8)+delta+2*alpha<0, "F115 geometric summability")
    check(1-Q(9,8)+2*Q(1,16)==0, "F115 strict endpoint")
    points=[Q(3*j,5) for j in range(50)]
    for n in range(300):
        s=Q(n,10)
        check(sum(t<=s<=t+2 for t in points)<=4, "F116 bounded overlap")
    print("F115-116 exceptional-coupling tail and common shifts")


def main():
    exponents()
    curve()
    transport()
    local_polynomial()
    low_frequency_triples()
    chess()
    seam()
    force()
    controls()
    thermal_corrections()
    spectral_counts()
    integer_time_barrier()
    rank_approximation()
    maximal_forces()
    rectangular_boxes()
    expected={2:Q(11833,16384),3:Q(17011,19683),4:Q(3856896829,4315938816),
              6:Q(25340216870670782027,27991271993997312000)}
    for n in expected:
        check(sum(exact_flat(n))==expected[n],"exact H48 regression")
    print("passed",checks,"checks")


if __name__=="__main__":
    main()
