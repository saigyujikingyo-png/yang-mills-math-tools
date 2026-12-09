#!/usr/bin/env python3
"""PC1/PC2 reproducible checks. All group integrations stay continuous.

Exact rational identities/outward Bessel scalar intervals are distinguished
from floating full-angular magnetic block diagnostics. No 4D Gibbs, Lean,
or interval spectral eigensolver claim is made.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.special import eval_gegenbauer, gammaln, ive, roots_jacobi
import sympy as sp


def bessel_bounds(n: int, beta: int, terms: int):
    """Positive I_n series; exact first-omitted geometric tail."""
    h = F(beta, 2)
    term = h**n / math.factorial(n)
    total = F(0)
    for k in range(terms + 1):
        total += term
        term *= h*h / ((k+1)*(k+n+1))
    ratio = h*h / ((terms+2)*(terms+n+2))
    assert ratio < 1
    return total, total + term/(1-ratio)


def decimal_out(q: F, digits: int, up: bool):
    scale = 10**digits
    numerator = q.numerator*scale
    n = (numerator + q.denominator-1)//q.denominator if up else numerator//q.denominator
    return f"{n//scale}.{n%scale:0{digits}d}"


def exact_checks():
    x = sp.Symbol('x')
    count_fusion = count_weight = count_deficit = count_casimir = 0
    for n in range(11):
        for m in range(11):
            assert sp.expand(sp.chebyshevu(n,x)*sp.chebyshevu(m,x)
                   -sum(sp.chebyshevu(l,x) for l in range(abs(n-m),n+m+1,2))) == 0
            count_fusion += 1
    for m in range(31):
        weights = range(-m,m+1,2)
        assert F(sum(k*k for k in weights),m+1) == F(m*(m+2),3)
        count_weight += 1
        # Exact integer frequency expansion, including the removable +/-1 endpoints.
        assert sp.expand(sum(sp.chebyshevt(abs(k),x) for k in weights)-sp.chebyshevu(m,x)) == 0
        count_deficit += 1
    for n in range(8):
        for m in range(8):
            d = min(n,m)+1
            lap = sp.zeros(d)
            for j in range(d):
                lap[j,j] = n*(n+2)+m*(m+2)-2*j*(j+1)
                if j+1 < d:
                    t = -2*(j+1)*sp.sqrt(sp.Rational(((n+1)**2-(j+1)**2)*((m+1)**2-(j+1)**2),(2*j+1)*(2*j+3)))
                    lap[j,j+1] = lap[j+1,j] = t
            expected = sp.prod(x-l*(l+2) for l in range(abs(n-m),n+m+1,2))
            assert sp.expand(lap.charpoly(x).as_expr()-expected) == 0
            count_casimir += 1
    intervals=[]
    for beta in [1,2,4,8,16,32,64,128]:
        terms=2*beta+100
        i1lo,i1hi=bessel_bounds(1,beta,terms)
        i2lo,i2hi=bessel_bounds(2,beta,terms)
        clo,chi=i2lo/i1hi,i2hi/i1lo
        assert 0<clo<chi<1
        intervals.append({
            'beta':beta,'series_last_k':terms,
            'c1_lower':decimal_out(clo,18,False),'c1_upper':decimal_out(chi,18,True),
            'q_odd_lower':decimal_out(clo**4,18,False),
            'q_odd_upper':decimal_out(chi**3,18,True),
            'status':'EXACT-SCALAR-INTERVAL, conditional on analytic PC1 proof',
        })
    return {'fusion_identities':count_fusion,'weight_second_moments':count_weight,
            'character_frequency_identities':count_deficit,
            'exact_shared_casimir_blocks':count_casimir,'bessel_intervals':intervals}


def log_radial_norm(n,j):
    return (-2*j*math.log(2)+gammaln(n+j+2)-gammaln(n-j+1)
            -math.log(n+1)-2*gammaln(j+1))


def magnetic_radial(beta,R,j,quad):
    x,w=roots_jacobi(quad,j+0.5,j+0.5)
    ns=np.arange(j,R+1)
    f=np.stack([eval_gegenbauer(int(n-j),j+1,x)*math.exp(-0.5*log_radial_norm(int(n),j)) for n in ns])
    weights=(2/math.pi)*w*np.exp(beta*(x-1))
    return (f*weights)@f.T


def physical_block(beta,R,m,quad):
    """Exact-theory block m, all j<=min(n,m); only n cutoff is diagnostic."""
    basis=[(n,j) for n in range(R+1) for j in range(min(n,m)+1)]
    index={v:i for i,v in enumerate(basis)}
    d=len(basis)
    cs=ive(np.arange(R+m+3)+1,beta)/ive(1,beta)
    root=np.zeros((d,d));mag=np.zeros((d,d))
    for n in range(R+1):
        js=np.arange(min(n,m)+1)
        lap=np.diag(n*(n+2)+m*(m+2)-2*js*(js+1)).astype(float)
        for j in range(len(js)-1):
            off=-2*(j+1)*math.sqrt((((n+1)**2-(j+1)**2)*((m+1)**2-(j+1)**2))/((2*j+1)*(2*j+3)))
            lap[j,j+1]=lap[j+1,j]=off
        vals,u=eigh(lap)
        ls=np.arange(abs(n-m),n+m+1,2)
        assert np.max(abs(vals-ls*(ls+2)))<1e-8
        block=(u*np.sqrt(cs[n]**3*cs[m]**3*cs[ls]))@u.T
        idx=[index[(n,int(j))] for j in js]
        root[np.ix_(idx,idx)]=block
    for j in range(min(R,m)+1):
        b=magnetic_radial(beta,R,j,quad)
        idx=[index[(n,j)] for n in range(j,R+1)]
        mag[np.ix_(idx,idx)]=b
    gram=root@mag@root
    vals=eigh(gram,eigvals_only=True)
    return vals[-1],vals[-2],float(cs[R+1]**3*cs[m]**3),d


def numerical_checks():
    spectrum=[]
    for beta,R in [(2,22),(4,24),(8,30),(16,38),(32,48),(64,64)]:
        quad=max(2*R+24,120)
        blocks=[physical_block(beta,R,m,quad) for m in range(5)]
        lam=blocks[0][0]
        cs=ive(np.arange(8)+1,beta)/ive(1,beta)
        eps=1-cs[1]
        ratios=[b[0]/lam for b in blocks]
        assert cs[1]**4 < ratios[1]+1e-10 < cs[1]**3+1e-9
        for m in range(1,5):
            lower=max(0,1-m*(m+2)*eps/3)**4
            assert lower-1e-9 <= ratios[m] <= cs[m]**3+1e-9
        spectrum.append({'beta':beta,'R':R,'quadrature_nodes':quad,
            'lambda0_diagnostic':lam,'square_nonvacuum_ratio':blocks[0][1]/lam,
            'winding_block_top_ratios':ratios,
            'retained_block_dimensions':[b[3] for b in blocks],
            'analytic_omitted_n_absolute_bounds_evaluated_float':[b[2] for b in blocks],
            'all_m_ge5_relative_bound_evaluated_float':float(cs[5]**3),
            'beta_times_odd_gap':float(beta*(1-ratios[1])),
            'status':'NUMERICAL-DIAGNOSTIC, continuous Haar; no interval spectrum claim'})
    # Independent radial quadrature check of the score identity and global character cost.
    x,w=roots_jacobi(400,0.5,0.5)
    score_error=0.0;deficit_slack=1.0;score_cases=0;deficit_cases=0
    for beta in [0.25,1,4,16,64]:
        weights=w*np.exp(beta*(x-1));weights/=weights.sum()
        c1=ive(2,beta)/ive(1,beta)
        for n in range(21):
            cn=ive(n+1,beta)/ive(1,beta)
            derivative=(ive(n,beta)+ive(n+2,beta))/(2*ive(1,beta))-cn*(c1+1/beta)
            direct=np.dot(weights,x*eval_gegenbauer(n,1,x)/(n+1))
            score_error=max(score_error,abs(direct-(derivative+c1*cn)))
            assert derivative>=-1e-12
            score_cases+=1
    for m in range(1,51):
        xx=np.linspace(-1,1,10001)
        gap=1-eval_gegenbauer(m,1,xx)/(m+1)
        slack=m*(m+2)/3*(1-xx)-gap
        deficit_slack=min(deficit_slack,float(np.min(slack)))
        assert np.min(slack)>-1e-9
        deficit_cases+=len(xx)
    ranks=[]
    for beta in [64,256,1024,4096,16384]:
        eps=1-ive(2,beta)/ive(1,beta)
        for N in [1,4,16]:
            rho=0.5;R=math.floor(math.sqrt(1+3*(1-rho)/(4*N*eps))-1)
            assert all((1-m*(m+2)*eps/3)**(4*N)>=rho-1e-12 for m in range(R+1))
            ranks.append({'beta':beta,'N':N,'rho':rho,'R':R,'physical_rank_lower':R+1,
                          'odd_rank_lower':(R+1)//2,'neutral_nonvacuum_rank_lower':R//2,
                          'status':'NUMERICAL-EVALUATION of analytic bound, not outward certified'})
    return {'spectrum':spectrum,'score_identity_cases':score_cases,
            'score_identity_max_abs_error':score_error,'global_character_samples':deficit_cases,
            'global_character_min_slack':deficit_slack,'rank_examples':ranks}


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',default='results.json');args=ap.parse_args()
    data={'status':'PASS','model':'original 7-link, one filled face + one hole SU2 theta cell',
          'exact':exact_checks(),'numerical':numerical_checks(),
          'limitations':['analytic claims PROVED-DRAFT','no 4D Gibbs','no Lean','no outside independent review',
                         'floating magnetic spectrum is not an interval certificate']}
    Path(args.out).write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'status':'PASS','output':Path(args.out).name,
      'sha256':hashlib.sha256(Path(args.out).read_bytes()).hexdigest(),
      'exact_fusion':data['exact']['fusion_identities'],
      'exact_casimir':data['exact']['exact_shared_casimir_blocks'],
      'continuous_spectral_cases':len(data['numerical']['spectrum'])}))


if __name__=='__main__':main()
