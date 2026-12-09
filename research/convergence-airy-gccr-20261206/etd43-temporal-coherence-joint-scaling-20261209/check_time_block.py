#!/usr/bin/env python3
"""Floating diagnostics for T1 on the actual continuous SU(2) filled square.

The class-character basis is the complete physical basis on this specific graph.
The matrices below are finite compressions, not interval/full-tail certificates.
Haar matrix entries are exact Bessel formulas, independently checked by quadrature.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import argparse
import json
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.integrate import quad
from scipy.special import ive


def opnorm(h):
    return float(np.max(np.abs(np.linalg.eigvalsh((h+h.T.conj())/2))))


def band_coefficients(w):
    z=Fraction(2*w**3+w,3)
    return {k:sum(Fraction(max(0,w-abs(l))*max(0,w-abs(k-l)),1)
                  for l in range(-w+1,w))/z
            for k in range(-2*w+2,2*w-1)}


def square(beta, cutoff):
    n=np.arange(cutoff+1)
    c=ive(n+1,beta)/ive(1,beta)
    magnetic=ive(np.abs(n[:,None]-n[None,:]),beta)-ive(n[:,None]+n[None,:]+2,beta)
    gram=(c*c)[:,None]*magnetic*(c*c)[None,:]
    return gram,magnetic


def main(output):
    output.mkdir(parents=True,exist_ok=True)
    haar=[]
    for beta in (4.,16.):
        _,magnetic=square(beta,4)
        for n in range(5):
            for m in range(5):
                q=quad(lambda t:2/np.pi*np.sin((n+1)*t)*np.sin((m+1)*t)
                       *np.exp(beta*(np.cos(t)-1)),0,np.pi,
                       epsabs=2e-13,epsrel=2e-13)[0]
                error=abs(q-magnetic[n,m])
                assert error<2e-12
                haar.append(error)
    rows=[]
    moments=[]
    for beta in (4.,16.,64.,256.):
        cutoff=int(np.ceil(8*np.sqrt(beta)+16))
        g,_=square(beta,cutoff)
        ev,vec=np.linalg.eigh(g)
        assert ev[0]>-2e-13
        top=ev[-1]
        ev=np.maximum(ev,0)/top
        t=(vec*ev)@vec.T
        labels=np.arange(cutoff+1)
        base_moments=[opnorm(labels[:,None]**k*t*labels[None,:]**k) for k in (1,2)]
        for steps in (1,2,8,64):
            hs=(vec*(ev**steps))@vec.T
            current=[opnorm(labels[:,None]**k*hs*labels[None,:]**k) for k in (1,2)]
            assert all(a<=b*(1+2e-11) for a,b in zip(current,base_moments))
            moments.append({'beta':beta,'cutoff':cutoff,'steps':steps,
                            'second_form_norm':current[0], 'fourth_form_norm':current[1],
                            'ratios_to_one_step':[a/b for a,b in zip(current,base_moments)]})
            for width in (1,int(np.sqrt(beta)),int(4*np.sqrt(beta))):
                coeff=band_coefficients(width)
                assert coeff[0]==1 and all(c>=0 for c in coeff.values())
                multip=np.array([[float(coeff.get(int(i-j),0)) for j in labels] for i in labels])
                direct=hs*multip
                dd=np.linalg.eigvalsh(direct)
                assert dd[0]>-2e-12
                error=opnorm(hs-direct)
                normalized=direct/dd[-1]
                normalized_error=opnorm(hs-normalized)
                assert normalized_error<=2*error+2e-12
                qs=float(ev[-2]**steps)
                qband=float(dd[-2]/dd[-1])
                assert qs<=qband+error+2e-12
                if error<1-1e-10:
                    assert qband<=(qs+error)/(1-error)+2e-12
                single=t*multip
                sv,svec=np.linalg.eigh(single)
                sv=np.maximum(sv,0)/sv[-1]
                microscopic=(svec*(sv**steps))@svec.T
                rows.append({'beta':beta,'cutoff':cutoff,'steps':steps,'jackson_width':width,
                             'direct_block_error':error,'normalized_block_error':normalized_error,
                             'microscopic_replacement_error':opnorm(hs-microscopic),
                             'true_truncated_block_q':qs,'band_truncated_block_q':qband,
                             'band_perron_ratio':float(dd[-1])})
    report={'status':'PASS','scope':'Finite-cutoff floating diagnostics of actual continuous SU2 filled-square matrices; not a full-tail or four-dimensional certificate.',
            'haar_quadratures':len(haar),'max_haar_error':max(haar),
            'time_moment_cases':len(moments),'block_band_cases':len(rows),
            'moments':moments,'rows':rows}
    (output/'time_block_checks.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('moments','rows')},sort_keys=True))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--output',type=Path,default=Path(__file__).resolve().parent/'checks')
    main(ap.parse_args().output)
