"""Scalar checks for the interval, the neighboring direction and moving slabs."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from math import factorial,pi,cos,sin
import hashlib,json,re,subprocess,sys
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__: raise ValueError("assertions required")

def threshold():
    # exp and cosh use upper and lower rational series bounds.
    def ch(x):
        u=sum(x**(2*k)/factorial(2*k) for k in range(20))
        return u,u+x**40/factorial(40)/(1-x*x/(41*42))
    lo=Q(243065844658,10**11)
    hi=lo+Q(1,10**11)
    assert (1+ch(lo)[1])**4<2**11<(1+ch(hi)[0])**4
    return [str(lo),str(hi)]

def contour():
    # Negative times are deliberately unrelated to the positive spectral weights.
    # Include exactly zero, one and one pole on either side.
    rho=.55
    cases=0
    for k in range(17):
        w=[complex(cos(j*k),sin(j*k))/(j+2) for j in range(4)]
        h=0j
        for i in range(256):
            z=rho*complex(cos(2*pi*i/256),sin(2*pi*i/256))
            f=sum(a/(z-x) for a,x in zip(w,[0,.25,.8,1.]))
            f+=z**2/(1-.91*z)+.1/(1-z)+4*z+5
            h+=z*f/256
        assert abs(h-w[0]-w[1])<1e-12
        cases+=1
    return cases

def adjacent():
    a,b,q=Q(3,10),Q(9,10),Q(3,5)
    def c(i,e):
        return (1-e)*(a**i+b**i)/2+e*b**i/(i+1)
    trials=[]
    for bits in [0,8,40,120,240]:
        e=Q(1,2**bits) if bits else Q(0)
        first=None
        prev=Q(0)
        for n in range(121):
            x,y,z,t=(c(2*n+i,e) for i in range(4))
            d=x*z-y*y
            f=y*t-z*z
            Y=(x*x*t-2*x*y*z+y**3)/(x*d)
            assert y*Y/x-d/x**2==f/d
            assert prev<=f/d<=b**2 and d>0 and 0<Y<=b
            if not bits: assert f/d==a*b
            if first is None and f>q*q*d:first=n
            prev=f/d
        assert (first is None)==(bits==0)
        trials.append([bits,first])
    assert trials[3][1]>25
    # A moving prefix with two formerly missing bands. Direct sum, not coherent sum.
    p=[(Q(1,8),Q(1,4)),(Q(1,4),Q(1,4)),(Q(7,8),Q(1,8)),(Q(15,16),Q(1,16))]
    count=0
    for m,n in product([2,3,4],range(21)):
        x,y,z,t=(sum(w*r**(2*n+i) for r,w in p[:m]) for i in range(4))
        d=x*z-y*y
        for j in (0,1):
            e=sum(w*v*(r*s)**(2*n+j)*(r-s)**2 for r,w in p[:m] for s,v in p[:m])/2
            assert e==[d,y*t-z*z][j]
        assert d>0
        count+=1
    return dict(uniform_bits_first_failure=trials,prefixes=count)

def slab():
    # Unit normalizations cancel in the squared projection. A discrete gradient
    # has negative adjacent translate correlations and zero other off-diagonals.
    for n in range(1,80):
        g=[1]+[0]*(n-1)+[-1]
        assert Q(sum(a*a for a in g),2*n*n)<=Q(1,n)
    # Arbitrarily oriented Euclidean pair checks for the homogeneous residual.
    num=0
    for a,b,c in product(range(1,9),repeat=3):
        x,y=Q(a,9),Q(b,9)
        r=Q(c,10)
        assert (x-y)**2==x*x-2*x*y+y*y
        assert (1-r*x)**2-(r-x)**2==(1-x*x)*(1-r*r)
        num+=1
    return [79,num]

def pair():
    c=Q(4,10**9)
    delta=Q(1,10**11)
    # e < 2.72, so e^61 < 10^27.
    e_up=sum(Q(1,factorial(i)) for i in range(12))+Q(13,12*factorial(12))
    assert e_up<Q(272,100) and Q(272,100)**61<10**27
    for beta in [Q(2299188,10**6),Q(2510363,10**6)]:
        assert 24*beta<61 and 28*beta*delta<c
    assert 3*16<49 and 3*49>4*36
    p=delta/4/10**27
    eta=p*c**2/4
    assert eta==Q(1,10**56)
    # The TV bound uses the ratio of the largest and smallest likelihood.
    trials=0
    for i,j in product(range(1,25),range(26,65)):
        x,y=Q(i,25),Q(j,25)
        l,L=x*x,y*y
        tv=(L-1)*(1-l)/(L-l)
        assert (y-x)/(y+x)-tv==(1-x*y)**2/(y*y-x*x)
        trials+=1
    # A true central correction applied to an abstract binary observation.
    for j in range(1,25):
        a=Q(j,25)
        m=2*a-1
        u,v=Q(j,31),Q(4-j,28)
        assert a*(1-m)*u+(1-a)*(-1-m)*v==(1-m*m)*(u-v)/2
    return dict(c=str(c),delta=str(delta),new_fraction=str(eta),
                added_to_exterior=str(eta/2),tv_checks=trials)

def run():
    for line in (here/'inputs.sha256').read_text().splitlines():
        h,name=line.split()
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
    out=dict(threshold=threshold(),contour=contour(),residual=adjacent(),slab=slab(),pair=pair())
    if '--write' in sys.argv:(here/'report.json').write_text(json.dumps(out,indent=2)+'\n')
    assert out==json.loads((here/'report.json').read_text())
    print(out)
    if '--full' in sys.argv:
        subprocess.run([sys.executable,'-B',str(here.parent/'mirror-state/check.py'),'--full'],cwd=root,check=True)
        for x in ('proof','explore','sources'):
            subprocess.run([sys.executable,'-B',str(here.parent/('corner-team/seed20-%s.py'%x))],cwd=root,check=True)
    if '--lean' in sys.argv:
        s=(here/'SpectralInterval.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==20
        s+='\n'+''.join('#print axioms SpectralInterval.'+x+'\n' for x in names)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,
                         cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('SpectralInterval.'+x in p.stdout for x in names)
        print(len(names),'Lean scalar declarations checked without sorryAx.')
if __name__=='__main__':run()
