"""Independent integer and rational checks. --write updates report.json only."""
from fractions import Fraction as Q
from pathlib import Path
from math import sqrt, atan, cos, sin, pi, prod, factorial, comb, log, ceil, log10
from statistics import mean, stdev
import sys, json, subprocess, hashlib, re
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise ValueError('Assertions are required')
def det(a):
    a=[r[:] for r in a]
    out=Q(1)
    for i in range(len(a)):
        v=a[i][i]
        if not v:return Q(0)
        out*=v
        for j in range(i+1,len(a)):
            t=a[j][i]/v
            for k in range(i+1,len(a)):a[j][k]-=t*a[i][k]
    return out
def pd(a):
    for j in range(1,len(a)+1):assert det([r[:j] for r in a[:j]])>0
def checkpoint():
    src=root/'scalar'
    l,r=[json.loads((src/('mixed_paired_spatial_resumed_'+x+'.json')).read_text()) for x in ('discrimination','remainder')]
    assert l['raw_hash_by_old_extra_coupled_folder']==r['original_input_sha256']
    assert l['budget']==r['budget']
    def fields(data,key):
        assert [p['root'] for p in data['roots']]==list(range(24))
        return [mean(p['fine']['full']['coupled_weight_2'][key]) for p in data['roots']]
    a,b=fields(l,'M2_upper'),fields(r,'residual_upper')
    x=[u/2+v for u,v in zip(a,b)]
    def integ(y):
        z=y
        for k in range(2,23,2):z=(sin(y)*cos(y)**(k-1)+(k-1)*z)/k
        return z
    lo,hi=0,3
    for _ in range(60):
        x0=(lo+hi)/2
        if integ(atan(x0/sqrt(23)))<.9*integ(pi/2):lo=x0
        else:hi=x0
    u=mean(x)+hi*stdev(x)/sqrt(24)
    assert abs(u-r['summary']['coupled_weight_2']['H_upper']['upper95'])<2e-15
    return dict(roots=len(x),one_sided95=format(u,'.15g'),budget=format(r['budget'],'.14g'),multiple=format(u/r['budget'],'.10g'))
def tail():
    cnt=0
    for n in range(1,29):
        for m in (1,2,3,5,16,37):
            j=ceil((1+1/sqrt(2))*n/m)*m
            d=j-n
            k=Q(d+1,2)+Q(j*j,2*d)
            assert k==n+Q(1,2)+d+Q(n*n,2*d)
            assert k<(1+sqrt(2))*n+m+0.500001
            for power in (1,2,4):
                def v(i):return Q(2,i**(2*power))-Q(2,(i*i+m*m)**power)
                # Finite subsum on a continuum radial test at integer separations.
                assert sum(v(t) for t in range(n,n+60))<k*v(n)
                for b in (1,3,8,16):
                    assert (k+b-1)*(v(n)-v(n+b))>=b*v(n)
                cnt+=1
    return cnt
def cone():
    r=Q(43,20); s=Q(27,25);p=Q(157,50)
    assert 4/(1+Q(433,500))<r and Q(433,500)**2<Q(3,4)
    assert s*s*Q(433,500)>1
    assert r*r*s/(6*p*p)<Q(1,11) and r*s/(p*p)<Q(1,4)
    for n in range(301):
        a=Q(n,200)
        assert (a-a*a/8)*(4+a-a*a/8)-4*a==a*a*(32-16*a+a*a)/64>=0
    # dmu=4(1-s)^3 ds, no gap, and a saturating power at zero loss.
    rows=0
    for n in (1,2,3,9,19,49,100):
        for r in (2,4):
            for z in (Q(1,2),Q(1,10),Q(1,100)):
                A=Q(1,comb(2*n+r,r))
                H=A*r/(2*n+r+1)
                assert A<=H/z+z**r/(r+1)
                rows+=1
    return rows
def interpolation():
    cnt=0
    for k in range(1,13):
        for t in (4,5,9):
            x=[Q(1,t**i) for i in range(k)]
            for u in (Q(0),x[-1]/3,x[-1]):
                a=[prod((u-y)/(z-y) for y in x if y!=z) for z in x]
                assert all(abs(v)<=Q(3,2)*Q(1,3)**(k-i-1) for i,v in enumerate(a))
                assert sum(c*c for c in a)<=Q(81,32)
                for l in range(k):assert sum(c*z**l for c,z in zip(a,x))==u**l
                cnt+=1
    return cnt
def tables():
    def moment(n):return Q(1,comb(n+4,4))
    def inv(n):return Q(4,3*comb(n+3,3))
    checks=0
    for k in range(1,7):
        for times in [list(range(k)),[3*j+2 for j in range(k)],[j*j+17 for j in range(k)]]:
            d=k-1; t0=2*(max(times)-d)
            G=[[moment(t0+i+j) for j in range(k)] for i in range(k)]
            h=det(G)/det([v[:-1] for v in G[:-1]])
            assert 0<h<=moment(t0)
            # log x <= ceil(log_2 x) for x >= 1
            ratio=4*moment(t0)/h
            l=ratio.numerator.bit_length()-ratio.denominator.bit_length()+1
            assert 2**l>=ratio
            B=(t0+3)*(1+48*(2+Q(l,d)))**d if d else 1+3*t0+3
            R=Q(435,16)*B if d else B
            pd([[R*moment(i+j)-inv(i+j) for i in times] for j in times])
            for b in (1,2,7):
                pd([[(R+b-1)*(moment(i+j)-moment(i+j+b))-b*moment(i+j) for i in times] for j in times])
                checks+=1
    return checks
def spikes():
    result=[]
    for k in (1,2,3,4,6):
        T=256*k
        r=Q(16*k,T)
        a=[1-r**j/2 for j in range(1,k+1)]
        def p(s):return s**(T-k+1)*prod(s-x for x in a[:-1])
        wt=[Q(1,2**(j*T//(2*k))) for j in range(1,k+1)]
        assert all(p(s)==0 for s in a[:-1])
        last=wt[-1]*p(a[-1])**2
        assert Q(1,4**(T-k+1))<(1-a[-1])*last
        assert 2*k*r**(-k)*Q(1,2**(T//(8*k)))<=1
        result.append([k,T,str(2*(1-a[-1]))])
    return result
def physical():
    checks=0
    for k in range(1,8):
        for alpha in (3,4,5,9):
            m=[Q(factorial(j)*factorial(alpha),factorial(j+alpha+1)) for j in range(2*k+1)]
            a=[[m[i+j+1] for i in range(k)] for j in range(k)]
            b=[[m[i+j] for i in range(k)] for j in range(k)]
            tot=sum(det(a[:j]+[b[j]]+a[j+1:]) for j in range(k))
            assert tot==k*(k+alpha+1)*det(a)
            if k>1:pd([[k*(k+alpha+1)*a[i][j]-b[i][j] for i in range(k)] for j in range(k)])
            checks+=1
        for shift in (0,1,3):
            r=[Q(1+j+shift,3) for j in range(k)]
            l=2*sum(r)
            gram=[[1/(x+y) for y in r] for x in r]
            assert sum(det(gram[:j]+[[Q(1)]*k]+gram[j+1:]) for j in range(k))==l*det(gram)
            for b in (Q(1,3),Q(2),Q(5)):
                if k>1:
                    pd([[(l/(l+b))**2/(x+y)**2-1/(x+y+b)**2 for x in r] for y in r])
                checks+=1
    # Spectral sign screen in a fixed annulus, checked on a rational mesh.
    for j in range(101):
        t=Q(j,100)
        assert 4*t/(1+t)+3*t*(1-t)<=3
        assert Q(1,6)-12*t/120>=Q(1,15)
        assert 9*(12+12*t+4)<=(12+12*t)**2
    return checks
def predictions():
    # Natural logarithms rounded up via 2 < e. Printed log10 values only illustrate scale.
    A=Q(5,2); g=Q(1,36); rho=Q(1,2870); c=g*g/(4*A**4)
    out=[]
    for T in (10,100,1000):
        for k in (1,2,3,6):
            t0=2*(T-k+1); d=k-1
            j=2*ceil((1+1/sqrt(2))*t0/2)
            if d==0:
                R=Q(j-t0+1,2)+Q(j*j,2*(j-t0))
            else:
                l=Q(4)/c**2
                log_up=l.numerator.bit_length()-l.denominator.bit_length()+1+4*T*12
                R=Q(435,16)*(t0+3)*(1+48*(2+Q(log_up,d)))**d
            D0=g**4*rho**(4*T)/(2*A**6)
            zn=Q(5,4)*D0/(Q(319,4)/11)
            old=4*log10(float(g))-log10(4*float(A)**8)+4*T*log10(float(rho))
            out.append(dict(T=T,k=k,inverse_cap=str(R),floor='%.7g'%float(1/R),old_log10=round(old,3),
                            dense_log10=round(log10(.8)+(log10(zn.numerator)-log10(zn.denominator))/5,3)))
    return out
def main():
    report=dict(stage265=checkpoint(),tail=tail(),cone=cone(),lagrange=interpolation(),gram=tables(),spikes=spikes(),physical=physical(),prediction=predictions())
    p=here/'report.json'
    if '--write' in sys.argv:p.write_text(json.dumps(report,indent=2)+'\n')
    assert report==json.loads(p.read_text())
    print({k:v for k,v in report.items() if k not in ['prediction','spikes']})
    if '--lean' in sys.argv:
        s=(here/'Tail.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        s+='\n'+''.join('#print axioms SparseTime.'+x+'\n' for x in names)
        proc=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if proc.returncode:raise RuntimeError(proc.stdout+proc.stderr)
        assert len(names)>=12 and 'sorryAx' not in proc.stdout and all('SparseTime.'+x in proc.stdout for x in names)
        print(len(names),'Lean scalar statements checked')
    if '--full' in sys.argv:
        for row in (here/'inputs.sha256').read_text().splitlines():
            h,name=row.split()
            assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
        for path in ['sparse-time/order.py','corner-team/seed29-proof.py','corner-team/seed29-explore.py','corner-team/seed29-sources.py','unfolded-cone/ritz.py','unfolded-cone/check.py']:
            subprocess.run([sys.executable,'-B',str(here.parent/path)]+(['--full'] if path.endswith('/check.py') else []),cwd=root,check=True)
if __name__=='__main__':main()
