"""GF. Exact rational finite recurrence checks and floating mode sums (stdlib)."""
from fractions import Fraction as Q
from math import comb, tan, tanh, log1p
from math import asinh, atanh, ceil, exp, fsum, log, pi, prod, sin, sqrt


def check(v, msg):
    if not v:
        raise ArithmeticError(msg)


def det_path(n, diag):
    a,b=Q(1),diag
    for _ in range(n):
        a,b=b,diag*b-a
    return a


def recurrence():
    trials=0
    for r in (Q(1,10),Q(1,2),Q(9,10)):
        h=r+1/r
        for N in (4,6,12,18,32):
            # Verify the full inverse column without assuming circulant eigenvalues.
            G=[(r**j+r**(N-j))/((1/r-r)*(1-r**N)) for j in range(N)]
            for j in range(N):
                check(h*G[j]-G[j-1]-G[(j+1)%N]==int(j==0),"periodic inverse")
            for k in range(1,N//2+1):
                # Middle diagonal of inverse of Dirichlet tridiagonal via minors.
                cond=det_path(k-1,h)**2/det_path(2*k-1,h)
                schur=G[0]-2*G[k]**2/(G[0]+G[2*k%N])
                check(cond==schur,"conditional variance")
                u=(1-r**(2*k))/(1+r**(2*k))
                v=(1-r**N)/(1+r**N)
                check(cond/G[0]==u*v,"swap")
                trials+=1
    return trials


def axes(length,n,cut=None):
    """Real mode multiplicity including unpaired Nyquist."""
    M=length*n if n else None
    stop=M//2 if n else ceil(cut*length/(2*pi))
    a=[]
    for j in range(stop+1):
        w=1 if j==0 or (n and 2*j==M) else 2
        p=2*n*sin(pi*j/M) if n else 2*pi*j/length
        a.append((p*p,w))
    return a


def cost(n, lengths=(8,8,32), mass=0, d=1, tau=2, cut=24):
    """Per real polarisation. n=0 gives a truncated continuum sum."""
    check(type(n) is int and n>=0 and len(lengths)==3 and
          all(type(x) is int and x>0 for x in lengths),"geometry")
    check(0<d<=tau and mass>=0 and cut>0,"parameters")
    if n:
        check(n*d==int(n*d) and n*tau==int(n*tau),"non-grid time")
    X,Y,Z=[axes(t,n,cut) for t in lengths]
    def terms():
        for x,i in X:
            for y,j in Y:
                rem=mass*mass+x+y
                for z,k in Z:
                    if rem+z==0:
                        continue
                    w=sqrt(rem+z)
                    if n:
                        w=2*n*asinh(w/(2*n))
                    yield i*j*k*(atanh(exp(-2*d*w))+atanh(exp(-2*tau*w)))
    return fsum(terms())


def tail(lengths,d,cut):
    """Analytic bound on omitted continuum modes evaluated in floating point."""
    qs=[exp(-4*pi*d/(sqrt(3)*t)) for t in lengths]
    return 2/(1-exp(-4*d*cut))*prod((1+q)/(1-q) for q in qs)*sum(
        2*q**(ceil(cut*t/(2*pi))+1)/(1+q) for t,q in zip(lengths,qs))


def second(T,n,mass):
    f=[cost(n,(j*T,8,32),mass) for j in (1,2,4)]
    return f[2]-3*f[1]+2*f[0]


def correction(n, lengths=(8,8,32), mass=0, d=1, tau=2, cells=512):
    # W/A using t=tan(theta); monotone Riemann bounds before floating errors.
    X,Y,Z=[axes(t,n) for t in lengths]
    modes=[]
    for x,i in X:
        for y,j in Y:
            for z,k in Z:
                rem=x+y+z+mass*mass
                if rem:
                    w=2*n*asinh(sqrt(rem)/(2*n))
                    modes.append((1-tanh(d*w)*tanh(tau*w),i*j*k))
    def integrand(l):
        t2=tan(l*pi/(2*cells))**2
        return exp(-.5*fsum(mult*log1p(r*t2) for r,mult in modes))
    lower=fsum(integrand(l) for l in range(1,cells))/cells
    return lower, lower+1/cells


if __name__=="__main__":
    print("GF PASS |",recurrence(),"exact periodic and Dirichlet checks")
    print("n | d=1 | d=2 | d=1/n | n^-3 cost at one step (per real polarisation)")
    for n in (1,2,4,8):
        a,b,c=[cost(n,d=d) for d in (1,2,1/n)]
        print(n,*(format(v,".9f") for v in (a,b,c,c/n**3)))
        check(c>=a>=b>0,"nested")
    print("continuum (truncated) |",format(cost(0),".9f"),format(cost(0,d=2),".9f"))
    print("analytic d=1 tail, float evaluation",format(tail((8,8,32),1,24),".4g"))
    print("n=2 T | length difference, m=0 and m=1")
    for T in (8,16,32,64):
        a,b=second(T,2,0),second(T,2,1)
        print(T,format(a,".9f"),format(b,".9f"))
    check(abs(a-log(2))<.001 and abs(b)<.001,"length test")
    lo,hi=correction(1)
    check(0<lo<hi<1,"overlap factor")
    print("W/A n=1 (floating lower/upper)",format(lo,".7f"),format(hi,".7f"))
    m=512
    check(abs(sqrt(2*m)*(comb(2*m,m)/(4**m))-sqrt(2/pi))<.0003,"asymptotic control")
