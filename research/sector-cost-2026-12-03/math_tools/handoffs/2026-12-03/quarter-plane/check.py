"""Offline audit of the quarter-plane paper and the finite angular stencil."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial,cosh,sinh,tanh,cos,exp,pi
import sys,hashlib,json,subprocess,re
from angles import fixed_pair,model
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise ValueError("enable assertions")

def atanh(z,n=45):
    assert 0<z<1
    lo=sum(z**(2*j+1)/(2*j+1) for j in range(n))
    return lo,lo+z**(2*n+1)/((2*n+1)*(1-z*z))
def ex(z,n=24):
    assert 0<z<2+n
    low=sum(z**j/factorial(j) for j in range(n+1))
    return low,low+z**(n+1)/factorial(n+1)/(1-z/(n+2))
def down(x):
    return str(F((x*10**10)//1,10**10))
def constants():
    bounds={}
    for name,R,goal in [('plain',F(1),F(33,500)),('joint',F(63,50),F(451,10000))]:
        e=ex(2/R)[1]
        # z < 2/5. Round the exponential upward before using a power series.
        z=(e-1)/(2*(e+1))
        z=F(-((-z*10**14)//1),10**14)
        eta=F(1,3)-2*R*atanh(z,22)[1]/3
        assert eta>goal
        bounds[name]=down(eta)
    R=F(63,50)
    assert (R-1)*(R/5-F(9,64))-(R/3-F(1,4))**2>0
    assert 1-2*F(1,4)+F(9,64)>1-2*F(1,3)+F(1,5)
    b=F(16,25)
    v=(1-b)/b*(atanh(b)[0]/b-1)
    assert v>F(519,5000)
    bounds['radial']=down(v)
    assert ex(F(39,20))[0]>7
    pl=16*(F(1,5)-F(1,3*5**3)+F(1,5*5**5)-F(1,7*5**7))-F(4,239)
    assert pl>F(157,50)
    k8=F(3,7)-2*F(39,20)/(7*F(157,50))
    assert k8>F(251,1000)
    bounds['transverse8']=down(k8)
    p,q=F(9,10),F(749,1000)
    w=F(49,50)**2-p*q-(1-p)*(1-q)
    assert w>0 and w**2>4*p*q*(1-p)*(1-q)
    bounds['conditional_p90_gap_times_s2']='>1/50'
    for n in range(1,45):
        def integral(j):return sum(F((-1)**i*factorial(j),factorial(i)*factorial(j-i)*(2*i+1)) for i in range(j+1))
        assert 2*n*(integral(n-1)-integral(n))==integral(n)
    l=F(157,50)**4/64
    assert l/(3*(16+3*l))>F(1,42)
    bounds['dense_coefficient']='1/42'
    return bounds

def numeric():
    # Unnormalized odd radial extension h(v) = v exp(-v^2/2).
    # Independent checks of the boost law and the convolution normalization.
    from math import sin,sqrt
    step=1/256
    def integral(fun,n=4096):return step*(sum(fun(i*step) for i in range(1,n))+(fun(0)+fun(n*step))/2)
    for t in [.0625,.5,1,1.75,3,5]:
        char=integral(lambda w:pi/2*cos(w*t)/cosh(pi*w/2)**2)
        assert abs(char-t/sinh(t))<2e-11
        original=integral(lambda v:v*exp(-v*v/2)*(exp(-(v-t)**2/2)-exp(-(v+t)**2/2)))/(2*sinh(t)*sqrt(pi)/4)
        ft=integral(lambda w:0 if w==0 else w**2*exp(-w*w)*sin(w*t)/(w*t))
        assert abs(original-char*4*ft/sqrt(pi))<2e-11
    for b in [.5,.64,.75,.875]:
        for k in [1,2,8,32,128]:
            U=pi*sqrt(2*k)/2
            from math import atanh as ath
            v=(b-2*ath(b*tanh(U/2))/U)/(1+b)
            g=lambda t:tanh(t*U/2)**2
            calc=integral(lambda t:b*(1-b)*g(t)/(1-b*b*g(t)),256)
            assert abs(v-calc)<1e-6
    return dict(radial=6,angular=20)

def main():
    data=dict(constants=constants(),numeric=numeric(),pair=fixed_pair(),small=model(0,5,F(16,25)))
    assert min(map(F,data['pair']['lower']))>F(1229,10000)
    assert F(data['small']['lo'])>F(1,20)
    if '--write' in sys.argv:(here/'report.json').write_text(json.dumps(data,indent=2)+'\n')
    assert data==json.loads((here/'report.json').read_text())
    if '--full' in sys.argv:
        for row in (here/'inputs.sha256').read_text().splitlines():
            h,name=row.split()
            assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
        for path in ['moving-cut/check.py','corner-team/seed24-proof.py','corner-team/seed24-explore.py','corner-team/seed24-sources.py']:
            subprocess.run([sys.executable,'-B',str(here.parent/path)]+(['--full'] if path.startswith('moving') else []),cwd=root,check=True)
    if '--lean' in sys.argv:
        s=(here/'Quarter.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==16
        s+='\n'+''.join('#print axioms Quarter.'+x+'\n' for x in names)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('Quarter.'+x in p.stdout for x in names)
        print(len(names),'Lean scalar declarations checked without sorryAx.')
    print(data['constants'],data['numeric'],'validated both rational stencils')
if __name__=='__main__':main()
