"""Finite arithmetic, synthetic threshold tests and numerical diagnostics, no chain fitting."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import json, math, argparse

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]


def root(v,places=22):
    t=10**places
    q=math.isqrt(v.numerator*t*t//v.denominator)
    return F(q+int(q*q*v.denominator!=v.numerator*t*t),t)


def gram_upper(a,degree=18,even=24):
    """Upper endpoint for (tr sqrt(G_b))^2/b in SHARP, a=mass*b*b/4."""
    assert a>=0 and even%2==0 and a<degree+2
    total=F(0)
    for n in range(degree+1):
        val=sum((-a)**j/(math.factorial(j)*(2*n+2*j+1)) for j in range(even+1))
        total+=root(val*a**n/math.factorial(n))
    n=degree+1
    tail=root(a**n/((2*n+1)*math.factorial(n)))/(1-root(a/(n+1)))
    return (total+tail)**2


def witness(d):
    """Certified lower bound (23), d=Delta*s^2, no exponentials in evaluation."""
    assert d>0
    lhs2=4*d/(1+2*d)
    rem2=F(0)
    # Keep only the range where the remainder consumes <= half the amplitude.
    for n in range(1,10000):
        l=n+1
        rem2=(32*math.comb(2*n+1,l)*d**l*math.factorial(2*l)
              / (2**l*math.factorial(l)**3))
        if 4*rem2<=lhs2:
            L=F((4*n)**n,math.factorial(n))
            low=lhs2/(32*L**2*(2*n+1))
            return n,low
    raise ValueError("Increase the interpolation order")


def path():
    cases=0
    for k in range(1,7):
        for x in product(range(-2,3),repeat=k+1):
            tv=sum(abs(a*a-b*b) for a,b in zip(x,x[1:]))
            err=sum((a-b)**2 for a,b in zip(x,x[1:]))
            assert (x[0]-x[-1])**2<=2*tv+err
            cases+=1
    return cases


def signs():
    checks=0
    for n in range(3,8):
        for x in product(range(-1,2),repeat=n):
            mass=sum(a*a for a in x)
            if not mass: continue
            tv=F(sum(abs(x[i]**2-x[(i+1)%n]**2) for i in range(n)),2*mass)
            c=[F(sum(x[i]*x[(i+k)%n] for i in range(n)),mass) for k in range(n+1)]
            assert tv**2+c[1]**2<=1
            for k in range(1,n):
                best=[int(x[i]**2>x[(i+k)%n]**2) for i in range(n)]
                gains=sum(best[i]*(x[i]**2-x[(i+k)%n]**2) for i in range(n))
                avg=[sum(best[(i-j)%n] for j in range(k)) for i in range(n)]
                assert sum(avg[i]*(x[i]**2-x[(i+1)%n]**2) for i in range(n))==gains
                assert gains<=k*mass*tv
                assert (1-c[k])/(2*k)-(1-c[1])/2<=tv
                checks+=1
    return checks


def upper_report(a):
    v=gram_upper(a)
    return [str(a),str(-(-v*10**10//1))]


def arithmetic():
    partial=sum(F(32,25)**n/math.factorial(n) for n in range(7))
    assert partial>F(25,7)
    assert (1-F(4,5)**4)/4-(1-F(4,5))/2==F(119,2500)
    interp=[]
    for d in (F(1,8),F(1,2),F(1),F(4),F(10)):
        n,v=witness(d)
        digits=len(str(v.denominator))-len(str(v.numerator))+1
        assert v>F(1,10**digits)
        interp.append([str(d),n,digits])
    return dict(paths=path(),cycles=signs(),exp_lower=str(partial),interpolation=interp,
                upper_1e10=[upper_report(q) for q in (F(0),F(1,64),F(1,16),F(1,4),F(1),F(4))])


def rounded(x):return float('%.7g'%x)


def numerical():
    import numpy as np
    rng=np.random.default_rng(111207)
    ncases=0
    for n in range(2,26):
        for rank in (1,n//2,n,n+1):
            v=rng.normal(size=(rank,n))+1j*rng.normal(size=(rank,n))
            v/=np.linalg.norm(v,axis=0)
            b=rng.normal(size=v.shape)+1j*rng.normal(size=v.shape)
            b/=np.linalg.norm(b,ord=2)
            w=rng.uniform(size=n)
            w/=w.sum()
            a=abs((v.conj()*b).sum(axis=0))
            u,d,vh=np.linalg.svd(v*w,full_matrices=False)
            assert a@w<=d.sum()+1.e-10
            assert abs(np.trace((u@vh).conj().T@(v*w)).real-d.sum())<1.e-10
            ncases+=1
    mixed=[]
    for n in (12,16,32,64):
        v=rng.normal(size=(5,n))
        Y=np.fft.fft(v,axis=1,norm="ortho")
        w=(abs(Y)**2).sum(axis=0)/(v*v).sum()
        for j in range(n):
            direct=2/math.pi*(w*abs(np.sin(2*math.pi*j*np.arange(n)/n))).sum()
            c=np.array([(v*np.roll(v,k,axis=1)).sum()/(v*v).sum() for k in range(n)])
            h=np.arange(1,2501)
            approx=8/math.pi**2*((1-c[(2*j*h)%n])/(4*h*h-1)).sum()
            assert -1.e-11<direct-approx<=8/math.pi**2/(2*len(h)+1)+1.e-11
        mixed.append([n,rounded(direct),rounded(approx)])
    grid=np.arange(720)*math.pi/720
    v=np.array([abs(np.sin(2*x+np.arange(12)*math.pi/3+math.pi/6)).mean()/2 for x in grid])
    assert abs(v.min()-math.sqrt(3)/6)<1.e-13 and abs(v.max()-1/3)<1.e-13
    profile=[]
    for K in (12,48,192):
        b=6
        eps=b/K
        x=np.arange(K)*eps
        G=np.exp(-.5*(x[:,None]-x[None,:])**2)
        s=np.linalg.eigvalsh(G)
        tr=np.sqrt(np.maximum(s,0.)).sum()
        out=(tr/K)**2/eps
        assert out>math.sqrt(2/math.pi)
        delta=eps/4
        blind=(math.sqrt(1-delta+delta/K)+(K-1)*math.sqrt(delta/K))**2/b
        profile.append([K,rounded(out),rounded(blind)])
    return dict(polar=ncases,fourier=mixed,gaussian=profile)


def data():return {**arithmetic(),**numerical()}


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--candidate",nargs=2,type=F,metavar=("MASS","B"))
    p.add_argument("--shift",type=F,metavar="D")
    args=p.parse_args()
    if args.candidate:
        mass,b=args.candidate
        assert b>0 and mass>=0
        a=mass*b*b/4
        v=gram_upper(a,degree=max(18,math.ceil(2*a)),even=max(24,2*math.ceil(3*a)))/b
        print("Upper bound for eta_b under Delta <= candidate",v)
        print("Ceiling in units of 1e-10:",math.ceil(v*10**10))
    elif args.shift is not None:
        if args.shift<=0:p.error("--shift requires a positive rational")
        n,v=witness(args.shift)
        print("Order",n,"certified lower bound on liminf TV",v)
    else:
        print(json.dumps(data(),indent=2))

