"""Rational algebra and separate floating controls for the pressure tail."""
from fractions import Fraction as R
import json
import math
from pressure import THETA,STAR,TARGET,coefficients,cos_bound,crossing,orbit,net,linear

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mm(a,b):return [[dot(x,y) for y in zip(*b)] for x in a]
def tr(a):return sum(a[i][i] for i in range(len(a)))
def multerm(c,y):return dot(c,cheb(y,len(c)))
def cheb(y,n):
    out=[R(1),y]
    while len(out)<n:out.append(2*y*out[-1]-out[-2])
    return out[:n]

def thresholds():
    # Even truncation is an upper bound on cos, odd a lower bound.
    assert cos_bound(R(3116,20000),8)**4>THETA
    assert cos_bound(R(216,20000),7)**4<STAR
    assert R(3116-216,10000)**2*TARGET==5
    assert sum(R(91,10)**k/math.factorial(k) for k in range(36))>8700
    assert TARGET<60
    assert net('0.08915','0')['sufficient'] and not net('0.08916','0')['sufficient']
    assert 1-cos_bound(R(8916,200000),8)**4>R(3968,10**6)
    assert coefficients(['-1/4'])==[R(51,32),-R(20,32),R(1,32)]
    assert linear(['-1/4'],[0]*3,[1]*3)['error']=='9/4'
    assert crossing([0])['conditional_gap']=='7/80'
    assert crossing([1]*60)['prefix_last']==59
    assert crossing([1]*59)['prefix_last'] is None
    assert crossing([R(841,50000)])['prefix_last']==0
    assert crossing(['inf',0])['prefix_last']==1
    # Power envelopes for the two positive-transfer controls.
    assert 1+2==3 and 18*(1+2)+4*R(2,2**3)==55
    return dict(theta=str(THETA),upper_band=str(STAR),reciprocal_cut=str(TARGET),
                example=crossing([1]*60),box_upper=net('0.08915','0')['upper_display'])

def strong():
    from pathlib import Path
    up=json.loads((Path(__file__).resolve().parent.parent/'adaptive-seed'/'verify.json').read_text())
    assert R(up['strong']['purity_lower'])>R(9444,10000)
    seed=up['growth'][0]
    assert seed['L']==4 and seed['N']==256 and seed['verified_axes']==756
    assert R(seed['lattice_rate_lower'])>R(3017,100000)
    for scale,den,exponent in [(R(3,2),40,34),(R(3,4),80,272)]:
        assert scale*R(3017,100000)/R(18,10)>R(1,den)
        assert (2/scale*R(17,7))**3<exponent
    for d,goal in [(40,350000),(80,544)]:
        assert sum(R(512,d)**j/math.factorial(j) for j in range(40))>goal
    assert 1-R(68,350000)>STAR and 272*2*8==4352
    for n in range(512,4097,4):
        for L,t in ((3*n//2,n),(3*n//4,n//2-1)):
            k=(25*L+22)//44
            assert k<=t and R(17,10)<R(L,k)<R(18,10) and L>=256
    return dict(exponents=[34,272],time_comparisons=1794,coefficient=4352)

def clocks():
    N=0
    for j0 in range(11):
        for last in range(j0,24):
            for K in range(last+2):
                F=sum(k<K for k in range(j0,last+1))
                assert F==max(0,K-j0)
                for l in (R(j0),R(j0)-R(999,1000)):
                    lo=max(0,K-R(1,2)-l)
                    hi=max(0,K+R(11,2)-l)
                    assert F-R(1,2)<=lo<=hi<=F+R(13,2)
                    N+=1
    return N

def transfer():
    # Full positive matrices in the state basis. Their insertion is a real
    # symmetric derivative. The last case at each value of a is degenerate.
    U=[[1,1,1],[1,-1,0],[1,1,-2]]
    norms=[3,2,6]
    count=degenerate=0
    for a in range(1,7):
        for b in range(1,7):
            lam=[R(1),R(a,16),R(b,16)]
            A=[[sum(lam[k]*U[k][i]*U[k][j]/norms[k] for k in range(3)) for j in range(3)] for i in range(3)]
            assert min(min(row) for row in A)>0
            B=[[R(((i+j+2)*a+(i*j+1)*b)%13-6,10) for j in range(3)] for i in range(3)]
            powers=[[[R(i==j) for i in range(3)] for j in range(3)]]
            for _ in range(32):powers.append(mm(powers[-1],A))
            for n in (10,12,16):
                Z=tr(powers[n])
                w=[x**n/Z for x in lam]
                p=dot(w,w)
                mu=tr(mm(powers[n-1],B))/Z
                der=2*n*(tr(mm(powers[2*n-1],B))/Z**2-p*mu)
                C=[]
                for j in range(n//2-1):
                    t=n//2+j
                    C.append(tr(mm(mm(mm(powers[n-t-1],B),powers[t-1]),B))/Z-mu**2)
                nu={}
                for k in range(3):
                    for l in range(3):
                        Bkl=dot(U[k],[dot(row,U[l]) for row in B])
                        if k==l:Bkl-=mu*lam[k]*norms[k]
                        y=(lam[k]/lam[l]+lam[l]/lam[k])/2
                        wt=(lam[k]*lam[l])**(n//2-1)/Z*Bkl**2/(norms[k]*norms[l])
                        nu[y]=nu.get(y,0)+wt
                V=nu[1]
                assert der**2<=4*n**2*(sum(w0**3 for w0 in w)-p**2)*V
                assert C==[sum(wt*cheb(y,len(C))[j] for y,wt in nu.items()) for j in range(len(C))]
                c=C[1]-C[0]
                M=(C[2]+3*C[0]-4*C[1])/2
                assert M>=0 and (M or not c)
                best=C[0]-(c*c/M if M else 0)
                assert V<=best<=C[0]
                if a==b:
                    degenerate+=1
                    assert best==V
                for d in range(1,(len(C)+1)//2):
                    poly=coefficients([R((-1)**i*(a+1),b+3+i) for i in range(d)])
                    assert V<=dot(poly,C)==sum(w*multerm(poly,y) for y,w in nu.items())
                count+=1
    return dict(matrix_geometries=count,degenerate_blocks=degenerate)

def finite_moments():
    def moments(atoms):
        return [sum(w*cheb(y,3)[j] for y,w in atoms) for j in range(3)]
    c=moments([(R(2),R(1,2)),(R(4),R(1,2))])
    assert c==moments([(R(1),R(1,5)),(R(7,2),R(4,5))])==[1,3,19]
    assert dot(c,coefficients(['-2/5']))==R(1,5)
    for j in range(1,25):
        t=1+R(1,2**j)
        y=(t+1/t)/2
        h=-1/(y-1)
        assert multerm(coefficients([h]),y)==0
        assert multerm(coefficients(['-1/4']),y)>1-R(1,4**j)
    return dict(same_moments=list(map(int,c)),mass=['0','1/5'],near_zero_tests=24)

def square_orbits():
    from itertools import product
    chars=set(product(range(3),repeat=2))-{(0,0)}
    seen=set()
    for a,b in chars:
        o=frozenset(((x*i)%3,(y*j)%3) for x,y in ((a,b),(b,a)) for i,j in product((1,-1),repeat=2))
        assert len(o)==4
        seen.add(o)
    assert len(seen)==2
    n=0
    for den in range(1,41):
        for a in range(den+1):
            for b in range(den-a+1):
                q=R(a+b,den)
                if max(a,b)>4*(den-a-b):continue
                purity=(1-q)**2+R(a*a+b*b,4*den*den)
                assert orbit(q/2)<=orbit(q)<=1-purity
                n+=1
    return dict(orbits=len(seen),heat_lists=n)

def controls():
    # Real values only illustrate (8); all analytic bounds are proved in the text.
    rows=[]
    for beta in (16,256,4096):
        for critical in (True,False):
            t=math.log1p(beta) if critical else float(beta)
            missed=sum(i*math.log(16)-t-math.log1p(-math.exp(-t))<math.log(math.log(40)) for i in range(12))
            rows.append(dict(beta=beta,weight='linear' if critical else 'square',missed_in_first_12=missed))
    return rows

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    print(json.dumps(dict(thresholds=thresholds(),strong=strong(),clocks=clocks(),transfer=transfer(),
                          common_moments=finite_moments(),orbit=square_orbits(),
                          floating_only=controls()),sort_keys=True,indent=2))
