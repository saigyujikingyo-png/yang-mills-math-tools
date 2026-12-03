"""Reproduce scalar bounds, geometry and stress tests. No Monte Carlo input added."""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from math import pi, sin, cos, sqrt, asinh, factorial
import hashlib, json, re, subprocess, sys
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__: raise ValueError("assertions required")

def band():
    def logup(t):
        k=0
        while t>=2: t/=2; k+=1
        def L(t):
            u=(t-1)/(t+1)
            return 2*(sum(u**n/n for n in range(1,32,2))+u**33/(33*(1-u*u)))
        return k*L(Q(2))+L(t)
    def atanlo(t):
        return sum((-1)**j*t**(2*j+1)/(2*j+1) for j in range(10))
    pil=16*atanlo(Q(1,5))-4*Q(1,239)
    lo,hi=Q(44721359,10**8),Q(44721360,10**8)
    rt=Q(14142136,10**7)
    assert 5*lo**2<1<5*hi**2 and rt**2>2
    out=[]
    for x,y in [(Q(1039,10**5),Q(4,5)),(Q(3302,10**5),Q(9,10))]:
        d=rt*x
        G=d*(logup(1+1/d**2)+2)/pil
        U=1/(3*lo)+4*hi*x/3+(1-lo)*(Q(56,15)*x+G)
        p=-((-10**10*U)//1)
        assert Q(p,10**10)<y
        out.append([str(x),p,str(y)])
    assert Q(7,3)*lo+(1-hi)*(Q(28,15)+Q(1,2))>Q(7,3)
    return out

def geometry():
    count=0
    for sig in (-1,1):
        height=lambda v:v[0]+sig*v[1]
        def flip(v,k):
            a=height(v)-k
            return (v[0]-a,v[1]-sig*a,*v[2:])
        for t,x in product(range(-4,5),repeat=2):
            for i,j in combinations(range(4),2):
                face=[tuple(v+(h==i)*a+(h==j)*b for h,v in enumerate((t,x,0,0)))
                      for a,b in product((0,1),repeat=2)]
                ds=sorted(map(height,face))
                assert ds[-1]-ds[0]==(i<2)+(j<2)
                if (i,j)==(0,1):
                    k=ds[1]
                    assert sorted(flip(v,k) for v in face)==sorted(face)
                    assert sum(flip(v,k)==v for v in face)==2
                count+=1
    for n in (4,6,8,10):
        fold={}
        for a,b in product(range(n),repeat=2):
            p=((a-b)%n,(a+b)%n)
            fold[p]=1+fold.get(p,0)
        assert set(fold.values())=={2} and len(fold)==n*n//2
    return count

def costs():
    C0=16*6*19**3
    C1=C0//16+19**3
    C2=C0+7*C1
    fee=Q(3*C2,2*64**4)
    assert C2==994555 and fee<Q(89,1000)<Q(299,1000)**2
    gain=Q(99,100)-Q(399,1000)**2
    assert gain>Q(83,100)
    n=0
    for a,x,y in product(range(1,17),range(9),range(9)):
        if y<x: continue
        a,x,y=Q(a,32),Q(x,8),Q(y,8)
        for s in [a-a*a/8,a,2*a]:
            diff=(a+x)/(s+x)-(a+y)/(s+y)
            assert diff==(a-s)*(y-x)/((s+x)*(s+y)) and diff<=y-x
            n+=1
    # Time tail of arbitrary delayed sign and the zero transfer mode.
    c=0
    for w,b,k,l in product([1,2,4,32], [0.,.1,.9999],range(49),[0,.3,.99999,1.]):
        z=b*complex(cos(pi*k/24),sin(pi*k/24))
        d=1-l*z
        R=2*(z**w/d).real-1-(1-(l*b)**2)/abs(d)**2
        assert abs(R)<=4*w+1e-6
        c+=1
    # A true massless positive spectrum: dν(E)=4 E^3 dE on [0,1].
    # P(0,r]=r^4; changing the exponent of the Laplace test loses a factor 24.
    assert Q(factorial(4),2**4)==Q(3,2)
    # Odd spatial difference of the massless free lattice covariance.
    for j in range(1,80):
        p=2.**(-j)
        u=4*sin(p/2)**2
        E=2*asinh(sqrt(u)/2)
        assert 0<E<=p and u/(u+0)==1
    return dict(C=[C0,C1,C2],old=str(fee),new_strict=str(gain),secants=n,abel=c)

def run():
    for line in (here/'inputs.sha256').read_text().splitlines():
        h,name=line.split()
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
    out=dict(band_upper_1e10=band(),faces=geometry(),costs=costs())
    if '--write' in sys.argv:(here/'report.json').write_text(json.dumps(out,indent=2)+'\n')
    assert out==json.loads((here/'report.json').read_text())
    print(out)
    if '--full' in sys.argv:
        for name in ['adaptive-seed/check.py','corner-team/seed5-sources.py']+[
            'corner-team/seed%d-%s.py'%(i,s) for i in [18,19] for s in ['proof','sources','explore']]:
            subprocess.run([sys.executable,'-B',str(here.parent/name)]+(['--check-265'] if 'seed5-' in name else []),
                           cwd=root,check=True)
    if '--lean' in sys.argv:
        s=(here/'MirrorState.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)>=12
        s+='\n'+''.join('#print axioms MirrorState.'+x+'\n' for x in names)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,
                         cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('MirrorState.'+x in p.stdout for x in names)
        print(len(names),'Lean scalar declarations checked without sorryAx.')
if __name__=='__main__':run()
