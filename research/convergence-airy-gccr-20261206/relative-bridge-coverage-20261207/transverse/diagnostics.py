"""Floating quadrature diagnostics, separate from rational certificates."""
import mpmath as mp,json
mp.mp.dps=80

def z4(r):return 2*mp.besseli(1,r)/r if r else mp.mpf(1)
def pair_scaled(beta,mark):
 b=mp.mpf(beta);mx=(11 if mark==1 else 9)*b
 f=lambda x:2/mp.pi*mp.sqrt(max(mp.mpf(0),1-x*x))*mp.exp(5*b*x-mx)*z4(b*mp.sqrt(26+mark*10*x))
 return mp.quad(f,[-1,0,mp.mpf('0.8'),mp.mpf('0.95'),mp.mpf('0.99'),1])
rows=[]
for b in [1,4,16,64]:
 zp=pair_scaled(b,1);zm=pair_scaled(b,-1)
 r=mp.exp(-2*b)*zm/zp
 rows.append({'beta':b,'pair_bias':mp.nstr((1-r)/(1+r),50),'ratio_times_exp_2beta':mp.nstr(zm/zp,50)})
print(json.dumps({'evidence':'NUMERICAL-DIAGNOSTIC; independent one-dimensional positive Haar quadrature','mp_dps':mp.mp.dps,'asymptotic_prefactor':mp.nstr(mp.power(mp.mpf(7)/3,mp.mpf(3)/2),50),'rows':rows},indent=2))
