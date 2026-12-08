#!/usr/bin/env python3
"""PT6: exact finite PD restriction and floating continuous SU2 pin controls.

No original growing-lattice spectrum or interval Bessel certificate is computed.
"""
from fractions import Fraction as F
from itertools import product
import json
import mpmath as mp
mp.mp.dps=70

def inertia(A):
    A=[row[:] for row in A];p=n=z=0
    while A:
        k=len(A);j=next((i for i in range(k) if A[i][i]),None)
        if j is None:
            e=next(((i,j) for i in range(k) for j in range(i+1,k) if A[i][j]),None)
            if e is None:z+=k;break
            i,j=e;ix=[i,j]+[a for a in range(k) if a not in (i,j)]
            A=[[A[i][j] for j in ix] for i in ix];b=A[0][1]
            p+=1;n+=1
            A=[[A[i][j]-(A[i][0]*A[1][j]+A[i][1]*A[0][j])/b for j in range(2,k)] for i in range(2,k)]
        else:
            if j:
                A[0],A[j]=A[j],A[0]
                for row in A:row[0],row[j]=row[j],row[0]
            a=A[0][0];p+=int(a>0);n+=int(a<0)
            A=[[A[i][j]-A[i][0]*A[0][j]/a for j in range(1,k)] for i in range(1,k)]
    return [p,n,z]

# Exact physical Z2 cube: all cycles, not arbitrary unconstrained modes.
vertices=list(product(range(2),repeat=3));index={v:i for i,v in enumerate(vertices)}
edges=[]
for v in vertices:
    for d in range(3):
        if not v[d]:
            w=list(v);w[d]=1;edges.append((index[v],index[tuple(w)]))
def bd(c):
    b=0
    for j,(u,v) in enumerate(edges):
        if c>>j&1:b^=(1<<u)^(1<<v)
    return b
cycles=[c for c in range(1<<12) if bd(c)==0]
high=[c for c in cycles if c.bit_count()>4]
assert min(c.bit_count() for c in high)==6
q=F(1,4);t=q**6;troot=F(1,2)**6
assert troot*troot==t
exact=[]
for m in [7,8,9,10]:
    free=12-m; states=[s<<m for s in range(1<<free)]
    chars=[[(-1)**((c&s).bit_count()%2) for c in high] for s in states]
    tail=[[sum((q**c.bit_count()*chars[i][a]*chars[j][a] for a,c in enumerate(high)),F(0))
           for j in range(len(states))] for i in range(len(states))]
    smooth=[]
    for u in states:
        row=[]
        for v in states:
            val=F(3,2)**m
            for e in range(m,12):val*=1+F(1,2)*((-1)**(((u^v)>>e)&1))
            row.append(val)
        smooth.append(row)
    diff=[[troot*smooth[i][j]-tail[i][j] for j in range(len(states))] for i in range(len(states))]
    ins=inertia(diff)
    assert ins[1]==0 and inertia(tail)[1]==0
    # Haar row sum gives the exact unprojected smoothing norm H_theta^m.
    assert all(sum(row,F(0))/len(states)==F(3,2)**m for row in smooth)
    exact.append({'pins':m,'pinned_state_count':len(states),'positive_difference_inertia':ins,
                  'operator_tail_bound':str(troot*F(3,2)**m)})

cache={}
def c(beta,n):
    key=(beta,n)
    if key not in cache:cache[key]=mp.besseli(n+1,beta)/mp.besseli(1,beta)
    return cache[key]
def hsum(beta,theta,power=1,start=0):
    """mpmath evaluation plus geometric analytic remainder formula; not intervals."""
    total=mp.mpf(0)
    for n in range(start,5000):
        term=(n+1)**2*c(beta,n)**(theta*power)
        total+=term
        ratio=((mp.mpf(n+2)/(n+1))**2)*(mp.mpf(beta)/(2*(n+2)))**(theta*power)
        if ratio<mp.mpf('.5') and term<mp.mpf('1e-55')*max(total,mp.mpf('1e-1000')):
            rem=term*ratio/(1-ratio)
            return total,rem,n
    raise RuntimeError('positive series did not converge within declared budget')
def tgauss(beta,J):
    n=J+1;a,b=divmod(n,5)
    return min(c(beta,1)**4,c(beta,n)*(c(beta,a)**(5-b)*c(beta,a+1)**b)**2)
def s(x):return mp.nstr(x,13)

# Exact integer source alias, plus actual Wilson loop values of the positive tail.
chi=[1,2]
for n in range(1,40):chi.append(2*chi[-1]-chi[-2])
assert all(x==n+1 for n,x in enumerate(chi))
loops=[];fractional_cases=0
for beta in [1,4,16]:
    for J in [0,2,8,20]:
        value,rem,_=hsum(beta,mp.mpf(1),power=4,start=J+1)
        tp=c(beta,J+1)**4
        assert value/tp>=(J+2)**2
        for theta in [mp.mpf(1)/4,mp.mpf(1)/2,mp.mpf(3)/4]:
            hh,hrem,_=hsum(beta,theta)
            bound=tp**(1-theta)*hh**4
            assert value+rem<bound
            fractional_cases+=1
        loops.append({'beta':beta,'J':J,'unpinned_kinetic_tail':s(tp),
                      'pinned_kinetic_tail_numeric':s(value),'pin_amplification_numeric':s(value/tp),
                      'geometric_series_tail_formula_numeric':s(rem),
                      'actual_magnetic_factor_at_complete_pin':'exp(beta)'})

# Compare sufficient bounds on the original 4^3 spatial torus, E=192.
# B_max,pin is left as the same visible prefactor in both bounds.
prices=[];opt_cases=0;geometric_cases=0
for beta in [1,4,16]:
    h1,_,_=hsum(beta,mp.mpf(1))
    qv=c(beta,1)
    for theta in [mp.mpf(1)/4,mp.mpf(1)/2,mp.mpf(3)/4]:
        hh,rem,_=hsum(beta,theta)
        exact_geom=(1+qv**theta)/(1-qv**theta)**3
        coarse=2/(theta**3*(1-qv)**3)
        assert hh+rem<=exact_geom and exact_geom<=coarse
        geometric_cases+=1
    for J in [5,10,20]:
        tp=tgauss(beta,J);T=-mp.log(tp)
        hj=sum((n+1)**2*c(beta,n) for n in range(J+1))
        raw=h1**192-hj**192
        for m in [1,4,12]:
            candidates=[]
            for theta in [mp.mpf(1)/4,mp.mpf(1)/2,mp.mpf(3)/4]:
                hh,rem,_=hsum(beta,theta)
                candidates.append(tp**(1-theta)*(hh+rem)**m)
            row={'beta':beta,'J':J,'pins':m,'physical_kinetic_tail_numeric':s(tp),
                 'log10_fractional_bound_without_Bmax':s(mp.log10(min(candidates))),
                 'log10_raw_R6_trace_bound_without_Bmax':s(mp.log10(raw))}
            if T>3*m:
                theta=3*m/T
                opt=tp*(2/(1-qv)**3)**m*(mp.e*T/(3*m))**(3*m)
                direct=tp**(1-theta)*(2/(theta**3*(1-qv)**3))**m
                assert abs(opt/direct-1)<mp.mpf('1e-60')
                row['optimized_theta_numeric']=s(theta)
                row['log10_optimized_coarse_bound_without_Bmax']=s(mp.log10(opt))
                opt_cases+=1
            prices.append(row)

report={'status':'PASS','precision':'mpmath 70 digits for continuous controls, not outward-rounded intervals',
        'exact_Z2_physical_PD_restriction_cases':exact,'exact_character_alias_cases':len(chi),
        'continuous_SU2_pinned_loop_cases':loops,'fractional_loop_inequalities':fractional_cases,
        'geometric_heat_price_checks':geometric_cases,'optimized_formula_checks':opt_cases,
        'original_geometry_bound_price_evaluations':prices,
        'scope':'Exact rational finite PD checks and continuous SU2 tail diagnostics; no actual original-lattice spectrum or mass-gap claim'}
print(json.dumps(report,indent=2))
