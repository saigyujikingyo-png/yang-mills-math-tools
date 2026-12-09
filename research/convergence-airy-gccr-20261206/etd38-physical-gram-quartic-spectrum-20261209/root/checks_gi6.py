#!/usr/bin/env python3
"""GI6 exact finite source algebra + 70-digit Bessel energy diagnostics.

No Monte Carlo, no interval claim, no interacting four-dimensional sample.
"""
from fractions import Fraction as F
import json, math, pathlib
import mpmath as mp

mp.mp.dps=70
ROOT=pathlib.Path(__file__).resolve().parent
def haar_even(m):
    return F(math.comb(2*m,m),4**m*(m+1))
def character_power(k):
    # x chi_n=(chi_(n+1)+chi_(n-1))/2, chi_(-1)=0.
    a={0:F(1)}
    for _ in range(k):
        b={}
        for n,c in a.items():
            b[n+1]=b.get(n+1,F(0))+c/2
            if n: b[n-1]=b.get(n-1,F(0))+c/2
        a=b
    return a
def mpf(f): return mp.mpf(f.numerator)/f.denominator

ell=4
s=mp.mpf(3)/4
Cs=4+2/(mp.e*(2*s-1))
rows=[]
exact=0
for N in [1,2,3,4,8,16,32,64,128]:
    coeff=character_power(2*N)
    I4=haar_even(2*N)
    I2=haar_even(N)
    assert all(n%2==0 for n in coeff)
    assert sum(c*c for c in coeff.values())==I4
    assert coeff[0]==I2
    lap=sum(c*c*n*(n+2) for n,c in coeff.items())/I4
    assert lap==F(12*N*N,4*N-1)
    assert lap<=4*N
    radial=1-haar_even(2*N+1)/I4
    assert radial==F(3,4*N+4)
    m=I2**4/I4**2
    assert 0<m<F(1,2)
    exact+=7
    en=mp.mpf(0)
    for n,c in coeff.items():
        h=-mp.log(mp.besseli(n+1,1)/mp.besseli(1,1))
        upper=Cs*mp.mpf(n*(n+2))**s
        assert h<=upper+mp.mpf('1e-60')
        en+=mpf(c*c/I4)*h
    en*=4*ell
    B=4*ell*Cs*(4*N)**s
    assert en<=B
    delta=(1-mpf(m*m))/(2*B)
    assert delta<mp.mpf(1)/4
    const=mp.sqrt(1-delta)-mp.sqrt(delta/(1-mpf(m*m)))*mpf(m)
    assert const>0
    energy=delta*en/(1-mpf(m*m))
    assert energy<=mp.mpf(1)/2
    lower=mp.mpf((N+1)**2)/(288*B)
    rows.append({'N':N,'actual_source_energy':float(energy),
                 'four_loop_unmixed_energy':float(en),'proved_energy_upper_B':float(B),
                 'lambda_inverse_square_lower':float(lower),
                 'vacuum_overlap_m':float(m)})

growth=[]
for N in [10**2,10**4,10**6,10**8,10**10]:
    B=4*ell*Cs*(4*N)**s
    growth.append({'N':N,'proved_inverse_square_lower':float(mp.mpf((N+1)**2)/(288*B))})
assert all(a['proved_inverse_square_lower']<b['proved_inverse_square_lower'] for a,b in zip(growth,growth[1:]))
spectator=ell*(-mp.log(mp.besseli(3,1)/mp.besseli(1,1)))
assert sum(character_power(2).values())==F(1,2) # x^2=(chi2+chi0)/4
assert character_power(2)=={2:F(1,4),0:F(1,4)}
exact+=2
out={'status':'PASS','scope':'Exact finite character/Haar algebra and 70-digit actual electric Wilson energies; not interval or target4D Gibbs',
     'exact_fraction_checks':exact,'spectral_source_cases':rows,'proved_large_N_growth':growth,
     'centered_neutral_spectator_energy':float(spectator),'precision_decimal_digits':70}
(ROOT/'checks_gi6.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
