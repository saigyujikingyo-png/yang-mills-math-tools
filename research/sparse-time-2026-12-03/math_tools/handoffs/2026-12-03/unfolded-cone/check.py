"""Rational checks. Normal invocation is read-only. --write freezes the per-stage output."""
from math import factorial,comb
from fractions import Fraction as Q
from pathlib import Path
import sys,hashlib,re,json,subprocess
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise ValueError("enable assertions")

# Use the exact rational pair a + ib for the disk calculations.
def plus(z,w):return z[0]+w[0],z[1]+w[1]
def times(z,w):return z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0]
def scale(z,p):return z[0]*p,z[1]*p
def conj(z):return z[0],-z[1]
def abs2(z):return times(z,conj(z))[0]
def div(z,w):return scale(times(z,conj(w)),1/abs2(w))
def square(z):return times(z,z)
one=(Q(1),Q(0))
def J(z):return div(square(plus(one,z)),scale(z,4))
def B(z,q):return div(times(z,plus((q,0),scale(z,-1))),plus(one,scale(z,-q)))
def grids():
    c=d=w=0
    for x in range(-20,21):
        for y in range(-20,21):
            z=Q(x,20),Q(y,20)
            s=abs2(z)
            if s>1:continue
            m=abs2(plus(one,z))
            if m*m>=16*s:
                assert abs2(plus(scale(z,5),(-2,0)))<=9
                assert 2*abs(z[1])<=1-s
                assert abs2(plus(one,square(z)))/4-s==2*(m*m/16-s)+abs2(plus(one,scale(z,-1)))**2/8
                c+=1
            if s==0:continue
            for u in [Q(1,5),Q(1,2),Q(2,3),Q(7,8)]:
                q=2*u/(1+u*u)
                v=B(z,q)
                assert abs2(v)<=1
                if abs2(v)==0:continue
                a=J(z);b=J(v);r2=(1+q)**2/(4*q)
                assert b==div(times(a,plus(a,(-1,0))),scale(plus(a,(-r2,0)),q))
                if abs2(a)<r2:
                    assert q*q*abs2(b)<=abs2(a)/r2
                    w+=1
                d+=1
    z=(-Q(3,5),0)
    assert B(z,Q(4,5))==(-Q(21,37),0)
    assert abs2(z)<Q(4,5) and abs2(B(z,Q(4,5)))>Q(1,4)
    return dict(sector=c,quadratic_map=d,violating=w)

def product(a,b):
    t=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):t[i+j]+=x*y
    return t
def poly_pow(a,k):
    t=[Q(1)]
    for _ in range(k):t=product(t,a)
    return t
def cut(l):
    u=[Q(4,49),-Q(20,49),Q(25,49)]
    a=poly_pow([1-u[0],-u[1],-u[2]],l)
    s=[Q(0)]*(2*l-1)
    for j in range(l):
        for i,x in enumerate(poly_pow(u,j)):s[i]+=comb(l-1+j,j)*x
    return product(a,s)
def cost():
    out=[]
    for l in range(1,6):
        p=cut(l)
        assert len(p)==4*l-1
        for i in range(l):
            assert sum(c*comb(j,i)*(-1)**(j-i) for j,c in enumerate(p) if j>=i)==0
        # A purely algebraic cost check at R=400*l, using repeated roots at 1.
        # Normalized autocorrelation of (1-z)^R at distance j is (-1)^j binom(2R,R+j)/binom(2R,R).
        r=400*l
        corr=[Q(1)]
        for j in range(1,len(p)):corr.append(-corr[-1]*(r-j+1)/(r+j))
        val=sum(x*y*corr[abs(i-j)] for i,x in enumerate(p) for j,y in enumerate(p))
        assert 0<val<2*Q(1,4)**l
        out.append([l,r,str(val)])
    assert Q(2088,2401)**3/2<Q(1,3)
    assert Q(9,49)**2*(3+Q(18,49))<Q(1,3)
    return out
def threshold():
    x=Q(1,20)
    lo=sum(x**(2*i)/factorial(2*i) for i in range(6))
    hi=lo+2*x**12/factorial(12)
    assert Q(5010,10**6)<lo**4-1<hi**4-1<Q(5011,10**6)
    t=10**15
    return [((lo**4-1)*t).__floor__(),((hi**4-1)*t).__ceil__()]
def accuracy():
    t=Q(341,250)
    left,right,c=Q(7,8),Q(137,64),Q(5,128)
    assert right**2>Q(73,16)
    a=t/10
    p,r=1,0
    for n in range(138):
        h=((2*n+6)*a.denominator-a.numerator)*p-a.denominator**2*n*(n+5)*r
        assert h>0
        r,p=p,h
    u=max(abs((x-t)/(x+t-2*c)) for x in [left,right])
    assert u==Q(6213,27412),u
    err=2/c**6*u**276/left**2
    tail=left**(-8)*Q(10,27)**525*sum(Q(525**j,factorial(j)) for j in range(6))
    assert sum(Q(1,factorial(j)) for j in range(6))>Q(27,10)
    assert err<9*Q(1,10**170) and tail<Q(1,10**200) and err+tail<Q(1,10**169)
    return dict(jacobi_minors=138,disk_radius=str(u),error_1e175_ceil=((err+tail)*10**175).__ceil__(),
                tail_1e220_ceil=(tail*10**220).__ceil__())

def main():
    data=dict(gapped=accuracy(),cone=grids(),cost=cost(),physical_units_1e15=threshold())
    p=here/'report.json'
    if '--write' in sys.argv:p.write_text(json.dumps(data,indent=2)+'\n')
    assert data==json.loads(p.read_text())
    if '--full' in sys.argv:
        subprocess.run([sys.executable,'-B',str(here/'witness.py')],cwd=root,check=True)
        for row in (here/'inputs.sha256').read_text().splitlines():
            h,name=row.split()
            assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
        for path in ['radial-contrast/check.py','corner-team/seed28-proof.py','corner-team/seed28-explore.py','corner-team/seed28-sources.py']:
            subprocess.run([sys.executable,'-B',str(here.parent/path)]+(['--full'] if path.startswith('radial') else []),cwd=root,check=True)
    if '--lean' in sys.argv:
        s=(here/'Cone.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==15
        s+='\n'+''.join('#print axioms Unfold.'+x+'\n' for x in names)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('Unfold.'+x in p.stdout for x in names)
        print(len(names),'Lean scalar declarations checked without sorryAx.')
    print(data['cone'],data['physical_units_1e15'])
if __name__=='__main__':main()
