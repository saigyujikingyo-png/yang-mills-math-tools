"""Offline arithmetic and independent analytic tests for boost-prefix."""
from fractions import Fraction as Q
from math import factorial as fac, comb, exp, pi, sqrt, cos, sin, cosh, sinh, atanh
from pathlib import Path
import cmath, sys, re, subprocess, json, hashlib
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__: raise ValueError("enable assertions")

def fraction_floor(x):
    k=0
    while x<1:
        x*=10
        k+=1
    assert 1<=x<10
    return k
def wilson(m):
    e=Q(1,588) if m==14 else Q(1,44)
    ell=Q(2 if m==14 else 3,(4+6*3)**2)
    Cw=4+sum(comb(4,k)*Q(4**k,2**(k+1)) for k in range(1,5))
    assert Cw==44
    if m==14:
        a=(2*ell/3)**2/Cw
        r=ell/(4*Cw)
        assert e*m*m==Q(1,3) and r==Q(1,42592)
        cut=2000
    else:
        a=(ell/3)**2/Cw
        r=(ell-4*e**2)/Cw
        assert m==12 and 4*e**2/ell==Q(1,3) and r==Q(1,10648)
        cut=250
    def I(k): return Q(3,2)**k/fac(k)/(1-Q(9,4*k+4))
    def b(k): return I(k)+I(k+2)
    margin=e/2*(1-b(2*m))-(b(m-1)+b(m+1))/2-(1+e)*b(m)-(2+2*e)*b(m)/r
    assert margin>Q(1,cut)
    lfour=sum(Q((fac(m)//fac(m-k))**2*2**k,fac(k)) for k in range(m+1))
    C=(7+2*e*lfour**2)**2
    assert (2+2*e)**2<5
    j=Q(1,3**42)*(r/cut)**2
    bb=j*j/C
    lam=a*bb/10
    J=0
    while 10>2**J*lam:J+=1
    share=lam**2/800
    return dict(margin=str(margin),margin_floor=int(margin*10**12),a=str(a),Cstar=str(C),
                j=str(j),b=str(bb),lambda_lower=str(lam),sweeps_of_exact_projection=J,
                relative_power=fraction_floor(share),relative_floor='10^(-%d)'%fraction_floor(share))
def time_loss():
    ell=Q(3,484)
    e=Q(1,44)
    r=(ell-4*e**2)/44
    assert r==Q(1,10648) and 4*e**2/ell<Q(4,9)
    margins=[]
    for L,U in [(Q(2),Q(5,2)),(Q(5,2),Q(3))]:
        I=lambda j:(U/2)**j/fac(j)/(1-U**2/(4*j+4))
        b=lambda j:I(j)+I(j+2)
        z=1+L**2/8+L**4/192
        gap=e/2*(z-b(24))-(b(11)+b(13))/2-(1+e)*b(12)-3*(2+2*e)*b(12)/r
        assert gap>Q(1,1250)
        margins.append(str(gap))
    jstar=Q(1,2*3**42)*(r/1250)**2
    bstar=r*ell/9*jstar**2/Q(wilson(12)['Cstar'])
    assert bstar<Q(1,10**10)
    assert ell*jstar/9 < Q(3,512*8)
    assert 25*(4*bstar/25) < Q(3,512*8**2) and 4*bstar/25<Q(1,8)
    # Independent vacuum determinants on all test pairs. Exact beta moments for the gapless control.
    def mom(n):
        return (Q(1,4)**n+Q(1,2)**n)/4+Q(3*fac(n)*fac(5),fac(n+6))
    def s(n):return mom(n)-mom(n+1)
    assert mom(0)==1
    for j in range(20):
        for k in range(1,16):
            true=s(2*j)*s(2*j+2*k)-s(2*j+k)**2
            assert true>=Q(3,128)*Q(1,8)**(2*j)*(Q(1,2)**k-Q(1,4)**k)**2
    return dict(gapless_pairs=300,margins=margins,jstar=str(jstar),bstar=str(bstar),
                power_01=fraction_floor(ell*jstar/900),
                power_12=fraction_floor(25*(bstar/25)**2/100))
def pairs():
    count=0
    for atoms in [[(Q(0),1),(Q(1,3),5),(Q(3),2)],[(Q(1,7),3),(Q(1,4),5),(Q(7,3),1),(Q(6),4)]]:
        def c(n):return sum(w*x**n for x,w in atoms)
        den=c(0)*c(2)-c(1)**2
        anchor=c(1)*c(3)-c(2)**2
        for j in range(1,11):
            for k in range(1,12):
                det=c(j)*c(j+k+1)-c(j+1)*c(j+k)
                raw=sum(wx*wy*(x*y)**j*(x-y)*(x**k-y**k)/2 for x,wx in atoms for y,wy in atoms)
                assert det==raw>0 and (det/(k*den))**2 >= (anchor/den)**(2*j+k-1)
                count+=1
    return count

def polynomials():
    count=0
    for j in range(-17,18):
        x=Q(j,17)
        T=[Q(1),x]; U=[Q(1),2*x]
        for k in range(2,32):
            T.append(2*x*T[-1]-T[-2])
            U.append(2*x*U[-1]-U[-2])
        for k in range(1,16):
            assert 2*U[k]*T[k]==U[2*k]+1
            assert 2*x*U[k]==U[k+1]+U[k-1]
            assert abs(U[k])<=k+1
            count+=1
    # Derivative Gram for x^m and x^n by two independent Leibniz expansions.
    for m in range(15):
        for n in range(15):
            beta,y,z=Q(5,2),Q(-2,3),Q(3,7)
            left=sum(comb(n,k)*(fac(m)//fac(m-k))*z**(m-k)*y**(n-k)/beta**k for k in range(min(m,n)+1))
            right=sum(Q(fac(n)*fac(m),fac(n-k)*fac(m-k)*fac(k))*z**(m-k)*y**(n-k)/beta**k for k in range(min(m,n)+1))
            assert left==right
    return count,225
def boost():
    count=0
    for r in [Q(1,k) for k in range(1,17)]:
        for eps in [-1,1]:
            for a,b in [(1,2),(3,-4),(-2,1)]:
                z=(eps*r*a+b)/(1+r*r)
                x,y=eps*r*z,z
                assert r*(a-x)+eps*(b-y)==0
                assert (a-x)**2+(b-y)**2+x*x+y*y==a*a+b*b
                assert r*(a-x)**2+(b-y)**2/r <= (a-x)**2+(b-y)**2
                count+=1
    # Phi(-sqrt(2)) <= phi(sqrt(2))/sqrt(2) = 1/(2 e sqrt(pi)).
    assert 4**2<Q(8,3)**2*3
    assert 1-Q(355,113)/4>Q(2146,10000)
    def atm(x):return sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(16))
    assert 16*(atm(Q(1,5))+Q(1,5)**33/33)-4*atm(Q(1,239))<Q(355,113)
    return count
def numeric():
    def phase(x,n):return cmath.exp(1j*n*atanh(x)) if abs(x)<1 else 0
    # Both sides of the characteristic function via total rapidity quadrature.
    worst=0.
    for T in [2,7,25]:
        for t in [-1.2,.5,1.25]:
            v=t/(2*sqrt(T)); L=.6*sqrt(T)
            def f(u):return cmath.exp(-T*cosh(u)/2+1j*(sqrt(T)*u-L*sinh(u)))
            us=[j/128 for j in range(-800,801)]
            den=sum(abs(f(u))**2 for u in us)
            raw=sum(f(u+v)*f(u-v).conjugate() for u in us)/den
            calc=sum(cmath.exp(1j*t-(T*cosh(v)+2j*L*sinh(v))*cosh(u)) for u in us)/den
            worst=max(worst,abs(raw-calc))
    assert worst<1e-12
    for N in (3,8,16):
        for n in (.25,1.25):
            a=[0j]*(N+1)
            for j in range(1,N):
                for p in range(j+1):
                    for q in range(N-j+1):
                        a[p+q]+=phase(2*j/N-1,n)*comb(N,j)*comb(j,p)*comb(N-j,q)*(-1)**q/2**N
            assert all(abs((v/1j**k).imag)<1e-11 for k,v in enumerate(a))
            for x in (-.8,-.3,0,.55):
                raw=sum(phase(2*j/N-1,n)*comb(N,j)*((1+x)/2)**j*((1-x)/2)**(N-j) for j in range(1,N))
                assert abs(raw-sum(c*x**k for k,c in enumerate(a)))<1e-10
    for k in range(1,9):
        for E in [.3,1,4]:
            b,tau,J=.1,.05,640
            for x in [-.95,-.55,.25,.75]:
                p=E*x
                v=(sin(b*p)/b)**k*sum(((j*tau)**k-((j-1)*tau)**k)*exp(-j*tau*E)/fac(k) for j in range(1,J+1))
                assert abs(v-x**k)<=k*b*b*E*E/6+tau*E+2**k*exp(-J*tau*E/2)+1e-13
    return dict(characteristic=9,real_stencil=24,monomial=96)

def main():
    data=dict(time_loss=time_loss(),wilson=wilson(12),fourteen=wilson(14),pairs=pairs(),character_tests=list(polynomials()),boost=boost(),quadrature=numeric())
    if '--write' in sys.argv:(here/'report.json').write_text(json.dumps(data,indent=2)+'\n')
    assert data==json.loads((here/'report.json').read_text())
    if '--full' in sys.argv:
        for row in (here/'inputs.sha256').read_text().splitlines():
            h,name=row.split()
            assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
        for path in ['quarter-plane/check.py','corner-team/seed25-proof.py','corner-team/seed25-explore.py','corner-team/seed25-sources.py']:
            subprocess.run([sys.executable,'-B',str(here.parent/path)]+(['--full'] if path.startswith('quarter') else []),cwd=root,check=True)
    if '--lean' in sys.argv:
        s=(here/'Boost.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==14
        s+='\n'+''.join('#print axioms Boost.'+x+'\n' for x in names)
        p=subprocess.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode: raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('Boost.'+x in p.stdout for x in names)
        print(len(names),'Lean scalar declarations checked without sorryAx.')
    print(data['wilson']['relative_floor'],data['wilson']['sweeps_of_exact_projection'],data['quadrature'])
if __name__=='__main__':main()
