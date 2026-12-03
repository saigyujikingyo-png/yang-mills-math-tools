"""Finite rational checks for radial-contrast. No network. --write generates report."""
from fractions import Fraction as Q
from math import factorial as fac
from itertools import product
import sys,hashlib,json,subprocess,re
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise ValueError("enable assertions")

def series(a):
    assert 1<=a<=2
    z=(a-1)/(a+1)
    n=15
    s=2*sum(z**(2*i+1)/(2*i+1) for i in range(n))
    return s,s+2*z**(2*n+1)/((2*n+1)*(1-z*z))
def lograt(x):
    assert x>=1
    j=0
    while x>2:x/=2;j+=1
    return tuple(a+j*b for a,b in zip(series(x),series(Q(2))))
n0=256
H=sum(Q(1,i) for i in range(1,n0+1))
glo,ghi=H-lograt(Q(n0+1))[1],H-lograt(Q(n0))[0]
assert Q(57,100)<glo<ghi<Q(58,100)

def bessel(x):
    assert 0<x<=1
    lu,lv=lograt(2/x)
    a,b=lu-ghi,lv-glo
    assert a>0
    h=Q(0); term=Q(1); u=v=Q(0); N=10
    for j in range(N+1):
        if j:
            h+=Q(1,j)
            term*=x*x/(4*j*j)
        u+=term*(a+h);v+=term*(b+h)
    # next term, then ratio <= 1/2 since h>=1
    return u,v+2*term*x*x/(4*(N+1)**2)*(b+h+Q(1,N+1))
def ell(t):
    assert t<=Q(1,2)
    a,b=bessel(t);u,v=bessel(2*t)
    return 1-v/a,1-u/b
def floorq(x,factor=10**10):
    return (x*factor).__floor__()
def mass_grid():
    # a rigorous lower envelope of the loss for all k<=3000
    sizes=(1,2,3,10,100,1000,3000)
    scale=10**24; M=128
    seen={k:Q(0) for k in sizes}; scores={k:Q(0) for k in sizes}
    samples=[]
    for j in range(1,M+1):
        t=Q(j,2*M)
        l=Q(floorq(ell(t)[0]),10**10)
        # xi=x/pi, 1/pi<50/157
        u=t*Q(50,157)
        num,den=u.numerator,u.denominator
        prev,cur=0,scale
        val=0
        for n in range(2*max(sizes)-1):
            if not n%2:
                val+=cur**2
                k=n//2+1
                if k in seen:
                    inside=min(Q(1),2*u*val/scale**2)
                    assert seen[k]<=l
                    scores[k]+=(l-seen[k])*(1-inside)
                    seen[k]=l
                    if k==3000 and j in (1,8,16,32,64,96,128):
                        samples.append([str(t),floorq(l),-floorq(-inside)])
            prev,cur=cur,(2*num*cur+den*n*prev+den*(n+1)-1)//(den*(n+1))
    return dict(loss_lower_units_1e10={str(k):floorq(x) for k,x in scores.items()},sample_t_loss_lo_cdf_hi_units_1e10=samples)
def pd(M):
    while M:
        a=M[0][0]
        if a<=0:return False
        M=[[M[i][j]-M[i][0]*M[0][j]/a for j in range(1,len(M))] for i in range(1,len(M))]
    return True
def benchmark():
    out=[]
    for a,k in product([0,1,3],[1,2,3,6,12,24]):
        A=[[Q(fac(i+j+a)**2) for i in range(k)] for j in range(k)]
        B=[[A[i][j]/4**(a+1+i+j) for i in range(k)] for j in range(k)]
        def test(x):
            return pd([[(1-x)*u-v for u,v in zip(aa,bb)] for aa,bb in zip(A,B)])
        lo=Q(0);hi=Q(1);assert test(lo) and not test(hi)
        for _ in range(36):
            t=(lo+hi)/2
            if test(t):lo=t
            else:hi=t
        out.append([a,k,floorq(lo),-floorq(-hi)])
    return out
def cone():
    count=0
    for i,j in product(range(81),repeat=2):
        r=Q(i,80); c=Q(j,80)
        if 1+r*r+2*r*c<4*r:continue
        assert 4*r*r*(1-c*c)<=(1-r*r)**2
        a=1-r*r*(2*c*c-1)
        b2=4*r**4*c*c*(1-c*c)
        assert a*a>=b2
        count+=1
    return count
def scale_audit():
    # N=diag(0,3/16), A=K=I, H=diag(1/2,1/8)
    t=Q(1,4)
    samples=0
    for i in range(121):
        a=Q(i,120)
        h=a/2+(1-a)/8
        n=3*(1-a)/16
        assert n+2*t*h-t*t==Q(3,16)
        assert n+h*h-Q(3,16)==(h-t)**2
        assert (n+h*h==Q(3,16))==(a==Q(1,3))
        samples+=1
    for i,j in product(range(-8,9),repeat=2):
        if not i and not j:continue
        assert (i*i-j*j)**2+(2*i*j)**2==(i*i+j*j)**2
        samples+=1
    return samples

def main():
    data=dict(scalar_tests=scale_audit(),rings=mass_grid(),power_shells_1e10=benchmark(),sector=cone(),
              translation_thresholds_1e10=[[str(t),floorq(ell(t)[0]),-floorq(-ell(t)[1])] for t in [Q(1,1000),Q(1,100),Q(1,10),Q(1,4),Q(1,2)]])
    if '--write' in sys.argv:(here/'report.json').write_text(json.dumps(data,indent=2)+'\n')
    assert data==json.loads((here/'report.json').read_text())
    if '--full' in sys.argv:
        for row in (here/'inputs.sha256').read_text().splitlines():
            h,name=row.split()
            assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
        for path in ['diagonal-table/check.py','corner-team/seed27-proof.py','corner-team/seed27-explore.py','corner-team/seed27-sources.py']:
            subprocess.run([sys.executable,'-B',str(here.parent/path)]+(['--full'] if path.startswith('diagonal') else []),cwd=root,check=True)
    if '--lean' in sys.argv:
        s=(here/'Contrast.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==12
        s+='\n'+''.join('#print axioms Contrast.'+x+'\n' for x in names)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('Contrast.'+x in p.stdout for x in names)
        print(len(names),'Lean scalar declarations checked without sorryAx.')
    print(data['rings']['loss_lower_units_1e10'],data['sector'])
if __name__=='__main__':main()
