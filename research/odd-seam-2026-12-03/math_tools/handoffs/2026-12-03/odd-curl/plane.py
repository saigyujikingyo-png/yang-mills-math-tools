"""2+1 derivative scalar control, arbitrary precision spatial sums and scaled Bessel cross-check."""
from audit import row,coeff,calc
import json,math
import mpmath as mp
from scipy.special import k0e
mp.mp.dps=145
def scalar(t,x,m):
    r=mp.sqrt(t*t+x*x)
    return mp.exp(-m*r)*((1+m*r)/r**3-(m*m*r*r+3*m*r+3)*x*x/r**5)
def scaled_alias(n,m):
    k=math.pi/2
    e=math.hypot(m,k)
    return sum(p*p*k0e(n*math.hypot(p,m))*math.exp(-n*(math.hypot(p,m)-e))
               for p in (k*(2*j+1) for j in range(24)))*2
def run():
    cases=[]
    for n in (4,8,16,32,64,128,192):
        def weights(r):
            return [mp.mpf(x.numerator)/x.denominator for x in row(r)]
        w=weights(n);w2=weights(2*n)
        head=[]
        for m in (0,1):
            z=[scalar(n,2*i,m) for i in range(2*n+1)]
            H=z[0];K=-scalar(0,2,m)
            A=calc(w,z);G=calc(w2,z)
            bound=2*K/sum(coeff(n))
            assert abs(G-A)<=bound+2*K/sum(coeff(2*n))
            B=mp.exp(-n*mp.sqrt(m*m+mp.pi**2/4))*scaled_alias(n,m)
            assert abs(B-G)<=2*K/sum(coeff(2*n))+B*mp.mpf('1e-11')+mp.mpf('1e-142')
            head.append((H,A,B,bound,scalar(1,0,m)))
        for name,epsilon in [('massless',1),('massive',0),('mixed',mp.mpf('0.01'))]:
            H,A,G,bound,H1=[epsilon*y+(1-epsilon)*z for y,z in zip(*head)]
            cases.append(dict(n=n,name=name,scaledA=mp.nstr(5**n*A/H1,10),scaledRatio=mp.nstr(4**n*A/H,10),
                              absolute_test=bool(5**n*A<=H1),ratio_test=bool(4**n*A>=H),
                              cap=mp.nstr(bound,10),alias=mp.nstr(G,9)))
    mixed=[s for s in cases if s['name']=='mixed']
    for t in ['absolute_test','ratio_test']:
        assert any(s[t] for s in mixed)
        assert not mixed[-1][t]
    return dict(absolute_gap_h=mp.nstr(mp.sqrt(mp.log(5)**2-(mp.pi/2)**2)/2,12),
                ratio_gap_h=mp.nstr(((mp.pi/2)**2-mp.log(4)**2)/(4*mp.log(4)),12),cases=cases)
if __name__=='__main__':print(json.dumps(run(),indent=2))
