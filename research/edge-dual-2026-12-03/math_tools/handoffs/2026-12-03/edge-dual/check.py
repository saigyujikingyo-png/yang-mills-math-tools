"""Exact Chebyshev enclosure and oblique two-line checks."""
from fractions import Fraction as F
from pathlib import Path
import hashlib,subprocess,sys,json

here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise RuntimeError('run without -O')

def ratio(n):
    a,b=8425,8423
    x,y=1,a
    for i in range(1,n):
        x,y=y,2*a*y-b*b*x
    return F(y,b**n)

def errors(n):
    t=ratio(n)
    return 1/(t*t-1)

def projection():
    # U=(1,0), Z=(1,t) in suitably scaled real coordinates.
    count=0
    for t in [F(0),F(1,3),F(-1),F(17),F(-91),F(91)]:
        k=1+t*t
        for a in range(-4,5):
            for b in range(-4,5):
                for u,v in [(1,0),(0,1),(1,5),(-2,1),(4,-3)]:
                    old=a*(u+t*v)
                    new=(b-t*a)*v
                    assert old+new==a*u+b*v
                    assert k*a*a<=k*(a*a+b*b) and (b-t*a)**2<=k*(a*a+b*b)
                    assert (a*u+b*v)**2<=2*k*(a*a+b*b)*((u+t*v)**2/k+v*v)
                    count+=1
    return count

def main():
    assert ratio(271)**2<33697<33699<ratio(272)**2
    assert 1/F(16848)-errors(272)>1/F(33696)
    assert 1/F(16848)-errors(271)<1/F(33696)
    for n in [1,2,8,16,64,128,256,271,272]:
        raw=ratio(n)
        assert raw>1
        for x in (1,2,100,3000,4212,8423,8424):
            t=F(8425-2*x,8423)
            a,b=1,t
            for _ in range(1,n):
                a,b=b,2*t*b-a
            lo=(1-(b/raw)**2)/x
            hi=lo/(1-1/raw**2)
            assert lo<=F(1,x)<=hi and x*(hi-lo)<=errors(n)
    r={'two_lines':projection(),'enclosures':63,'scaled_condition':8424,'bound_denominator':16848,
       'residual_degree':272,'inverse_degree':543,
       'upper_times_1e12':{str(n):1+int(10**12*errors(n)) for n in (271,272,320,512)}}
    p=here/'report.json'
    if '--write' in sys.argv:p.write_text(json.dumps(r,indent=2)+'\n')
    assert r==json.loads(p.read_text())
    print(r)
    if '--full' in sys.argv:
        for row in (here/'inputs.sha256').read_text().splitlines():
            h,f=row.split()
            assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
        subprocess.run([sys.executable,'-B',str(here.parent/'edge-residual/check.py'),'--full']+(['--lean'] if '--lean' in sys.argv else []),cwd=root,check=True)
if __name__=='__main__':main()
