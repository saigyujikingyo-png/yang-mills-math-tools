"""Offline checks of the finite algebra of the main 168 note. Python 3."""
import argparse
from fractions import Fraction as F
from math import sin, cos, pi
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory


def verify(ok, label):
    if not ok:
        raise ArithmeticError(label)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def mul(A,x):
    return [dot(r,x) for r in A]


def plus(x,y,s=1):
    return [a+s*b for a,b in zip(x,y,strict=True)]


def n2(x):
    return dot(x,x)


def sums():
    count = 0
    rng = Random(16817)
    for i in range(1024):
        a,b,c,d = [F(rng.randint(-17,17), rng.randint(1,9)) for j in range(4)]
        s = F(i%33,32)
        x,y = a+c, b+d
        verify(a*a+b*b+c*c+d*d+2*(a*c+b*d+s*x*y) ==
               (1-s)*(x*x+y*y)+s*(x+y)**2,'ST7 flat')
        verify((a*a+c*c)/2+a*c+x*y/4+(x+y)**2/16 ==
               (2*x+x+y)**2/16,'ST10 flat')
        count+=2
    print("ST7, ST10 exact plaquette identities",count)


def calibrated():
    """Ordered vs unordered edge pairs and midpoint normalization. No small-field assumption."""
    worst = 0.0
    cnt = 0
    for L in range(8,257,8):
        dd = 4*sin(pi/L)**2
        factor = 1/(2*cos(pi/(2*L))**2)
        for z in range(2*L):
            chord = 2*abs(sin(pi*z/(2*L)))
            verify(chord + 3e-14 >= 4*min(z,2*L-z)/(2*L), 'midpoint lower')
            cnt += 1
        for p0 in (0,L-1):
            for p1 in (0,L-1):
                pts = [(p0+.5,p1),(p0+1,p1+.5),(p0+.5,p1+1),(p0,p1+.5)]
                pts = [(i%L,j%L) for i,j in pts]
                for i,(x,y) in enumerate(pts):
                    for j,(u,v) in enumerate(pts[:i]):
                        w = 4*(sin(pi*(x-u)/L)**2+sin(pi*(y-v)/L)**2)/dd
                        target = 1 if i-j == 2 else factor
                        worst=max(worst,abs(w-target))
                        cnt+=1
        phi = [F(i*(q-i),2*L*L) for q in (L//4,3*L//4) for i in range(q)]
        jbar=sum(phi)/L
        var=sum((v-phi[i-1])**2 for i,v in enumerate(phi))/L
        verify(jbar == F(7,192)-F(1,12*L*L) and var == jbar/L**2, 'EX6')
    verify(worst < 1e-12, 'ST6 phase')
    print("ST6 midpoint and EX6",cnt, "max chord factor error",f"{worst:.2e}")


def filters():
    """Signed entries of rectangular tests; T need not commute with E."""
    rng=Random(168190)
    cnt=0
    for n in range(1,9):
        for idx in range(16):
            E=[F(rng.randint(1,29),10) for i in range(n)]
            l=F(rng.randint(1,30),12)
            C=[(1-l*x)/(1+l*x) for x in E]
            rho=max(map(abs,C))
            d=1+(1-rho**2)/2
            verify(d>1 and d*rho**2<1, 'ST15 convergence')
            A=[[F(rng.randint(-11,11),5) for j in range(n)] for i in range(1+idx%4)]
            x=[F(rng.randint(-19,19),11) for j in range(n)]
            xt=x.copy()
            total=cost=inputs=inverses=0
            R=n2(mul(A,x))
            for k in range(1,11):
                y=[c*t for c,t in zip(C,xt)]
                v=plus(xt,y)
                z=plus(xt,y,-1)
                weight=d**(k-1)
                verify(z==[l*e*t for e,t in zip(E,v)], 'ST14 inverse')
                total+=weight*dot(mul(A,v),mul(A,z))
                D=weight*n2(mul(A,y))
                verify(total+D==R,'ST14 sum')
                cost+=weight*l*n2(mul(A,v))
                verify(cost<=2*l*(d+1)/(d-1)*(R+D),'ST15 bound')
                inputs+=weight*n2(z)/l
                inverses+=weight*l*n2(v)
                m=[(1-c*c)*(1-(d*c*c)**k)/(1-d*c*c) for c in C]
                verify(inputs==sum(a*e*t*t for a,e,t in zip(m,E,x)),'ST18 input')
                verify(inverses==sum(a/e*t*t for a,e,t in zip(m,E,x)),'ST18 left')
                xt=y
                R+=(d-1)*D
                cnt+=5
    print('ST14–18 exact filter checks',cnt)

def lean():
    src=Path(__file__).resolve().with_name('Audit.lean')
    cmd=['elan','run','leanprover/lean4:v4.32.0','lean','-j2','-DwarningAsError=true']
    def call(path):
        r=run(cmd+[str(path)],capture_output=True,text=True)
        return r.returncode,r.stdout+r.stderr
    rc,out=call(src)
    verify(rc==0 and 'sorryAx' not in out and out.count('depends on axioms')==7,out)
    mods=[('8*(a^2+c^2)','7*(a^2+c^2)'),
          ('(x+y)*(x-y)+d*mixed','(x+y)*(x+y)+d*mixed'),
          ('d*endCost d y ys','endCost d y ys')]
    with TemporaryDirectory(prefix='stride-lean-') as temp:
        file=Path(temp)/'Breaking.lean'
        original=src.read_text()
        for a,b in mods:
            verify(original.count(a)==1,a)
            file.write_text(original.replace(a,b))
            status,txt=call(file)
            verify(status!=0 and 'error:' in txt,(a,txt))
    print("ST finite Lean statements",out.count('depends on axioms'),"breaking edits rejected",len(mods))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--lean', action='store_true')
    args=p.parse_args()
    sums()
    calibrated()
    filters()
    if args.lean:
        lean()
