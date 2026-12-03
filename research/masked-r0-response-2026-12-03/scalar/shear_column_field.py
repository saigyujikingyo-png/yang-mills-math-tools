"""Certified two-step Wilson column coefficients and the bare shear surplus."""
import argparse
import hashlib
import heapq
import json
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
UNIT = 10**18
THRESHOLDS = tuple(F(i, 2) for i in range(9))
ARCHIVE_SHA = "9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"


def ceildiv(a, b):
    return -(-a // b)


@lru_cache(maxsize=16384)
def haar(s):
    """Enclose Z(sqrt(s)) in multiples of 1/UNIT."""
    assert 0 <= s <= 300
    low = high = low_sum = high_sum = UNIT
    for j in range(1, 49):
        den = s.denominator * 4*j*(j+1)
        low = low * s.numerator // den
        high = ceildiv(high * s.numerator, den)
        low_sum += low
        high_sum += high
    # After j=48 all successive ratios are below 1/2.
    return low_sum, high_sum + high


def coefficient(beta, strength, tolerance=10**12):
    """Enclose max_p H to 1e-6 using monotone rectangles, including both ends."""
    b = beta * strength
    bound = min(F(1), strength/2)
    @lru_cache(maxsize=None)
    def endpoint(p):
        return (haar(b*b+4*beta*beta-4*beta*b*p), haar((b-2*beta*p)**2))
    def rectangle(left, right):
        (nl, nu), (dl, du) = endpoint(left)
        (nr, _), (dr, dur) = endpoint(right)
        return (max(nl*UNIT//du, nr*UNIT//dur), ceildiv(nu*UNIT, dr))
    low, high = rectangle(F(0), bound)
    boxes = [(-high, F(0), bound)]
    while -boxes[0][0]-low > tolerance:
        _, left, right = heapq.heappop(boxes)
        mid = (left+right)/2
        for a, c in ((left, mid), (mid, right)):
            lo, hi = rectangle(a,c)
            low = max(low,lo)
            heapq.heappush(boxes,(-hi,a,c))
    high = -boxes[0][0]
    return F(UNIT, UNIT+high), F(UNIT, UNIT+low)


def ratio_bounds(r):
    """Enclose A=Z'/Z for the single-link plaquette and six-staple heat bath."""
    zlo,zhi = haar(r*r)
    term = F(1)
    first = F(0)
    for j in range(1,49):
        term *= r*r/(4*j*(j+1))
        first += 2*j*term/r
    hi = first + 2*48*term/r
    return first*UNIT/zhi, hi*UNIT/zlo


def floor_decimal(x, digits=10):
    return int(x*10**digits) / 10**digits


def ceil_decimal(x, digits=10):
    return ceildiv(x.numerator*10**digits,x.denominator) / 10**digits


def model(beta, leaf):
    endpoints = [coefficient(beta,v) for v in THRESHOLDS]
    mean_field = 4*ratio_bounds(beta)[0]/ratio_bounds(6*beta)[1]
    probs = [max(F(0),(mean_field-v)/(4-v)) for v in THRESHOLDS[:-1]]
    # Birkhoff coefficient q=1-2/(1+H). Piecewise increases in 1-q.
    weighted_gain = sum(2*(endpoints[i][0]-endpoints[i-1][1])*probs[i]
                        for i in range(1,len(probs)))
    assert all(endpoints[i][0]>endpoints[i-1][1] for i in range(1,9))
    return {"per_4d_coefficients":{str(v):[floor_decimal(lo),ceil_decimal(hi)]
            for v,(lo,hi) in zip(THRESHOLDS,endpoints)},
            "mean_strength_over_beta_lower":floor_decimal(mean_field),
            "probability_at_least_2beta_lower":floor_decimal(probs[4]),
            "mean_refresh_gain_lower":floor_decimal(weighted_gain),
            "bare_shear_extra_dirichlet_lower":floor_decimal(leaf*weighted_gain,12)}


def two_column_check():
    from itertools import product
    weights = [F(2,3),F(3,7)]
    probabilities = [F(1,4),F(4,7)]
    states=list(product((0,1),repeat=2))
    def mass(x):
        return (probabilities[0] if x[0] else 1-probabilities[0])*(probabilities[1] if x[1] else 1-probabilities[1])
    def transition(x,y):
        value=F(1)
        for i in (0,1):
            py=probabilities[i] if y[i] else 1-probabilities[i]
            value*=weights[i]*(x[i]==y[i])+(1-weights[i])*py
        return value
    for a,b,c in product((-1,0,2),repeat=3):
        def f(x):
            z=x[0]-probabilities[0]
            w=x[1]-probabilities[1]
            return a*z+b*w+c*z*w
        v,w=(p*(1-p) for p in probabilities)
        anova=(1-weights[0])*a*a*v+(1-weights[1])*b*b*w+(1-weights[0]*weights[1])*c*c*v*w
        exact=sum(mass(x)*transition(x,y)*(f(x)-f(y))**2/2 for x in states for y in states)
        assert anova==exact
        p0,p1=(1-wt for wt in weights)
        one=p0*(a*a*v+c*c*v*w)+p1*(b*b*w+c*c*v*w)
        pair=p0*p1*c*c*v*w
        assert all(anova>=2*(j*one-pair)/(j*(j+1)) for j in range(1,5))
    return 27


def short_block_check():
    split = F(3, 22)
    exponent = F(199535, 100000)
    # Strong fields give sqrt(4-split^2). Weak fields give 4-2*sqrt(2)+6*split.
    assert 4-split**2 < exponent**2
    assert 0 < 4+6*split-exponent and (4+6*split-exponent)**2 < 8
    return {"split_over_beta":str(split), "four_step_log_limsup_upper":str(exponent)}


def certified():
    # Published exact lower bounds for the unnormalized z-color bare shear.
    leaves = {F('2.299188'): F('0.000713592195'), F('2.510363'): F('0.000555314562')}
    return {"two_column_refresh_controls":two_column_check(), "uniform_four_step":short_block_check(),
            "couplings":{str(float(b)):model(b,leaf) for b,leaf in leaves.items()}}


def archive(cert):
    import numpy as np
    from scipy.special import ive
    from .radial_shell_pilot import AXIS, SHAPE, multiply

    folder=ROOT/'scalar/mixed_paired_cover_probe_data'
    qt=np.array([1.,-1.,-1.,-1.])
    beta=2.299188
    coefficients=cert["couplings"][str(beta)]["per_4d_coefficients"]
    floors=np.array([coefficients[str(t)][0] for t in THRESHOLDS])
    raw_hash=hashlib.sha256()
    allchains=[]
    for chain in range(8):
        draws=[]
        for draw in (16,48):
            raw=(folder/f'chain{chain}_draw{draw}.f32').read_bytes()
            raw_hash.update(raw)
            u=np.frombuffer(raw,dtype='<f4').reshape(SHAPE).astype(float)
            norms=np.linalg.norm(u,axis=-1,keepdims=True)
            assert np.max(abs(norms-1))<2.e-6
            u/=norms
            chord=u[...,3,:]
            pairs=[]
            direct=[]
            for mu in (0,1,2):
                transverse=u[...,mu,:]
                across=np.roll(transverse,-1,axis=AXIS[3])
                forward=multiply(multiply(transverse,np.roll(chord,-1,axis=AXIS[mu])),across*qt)
                backward=multiply(multiply(transverse*qt,chord),across)
                pairs.append(forward+np.roll(backward,1,axis=AXIS[mu]))
                left=multiply(transverse,np.roll(chord,-1,axis=AXIS[mu]))
                right=multiply(chord,across)
                direct.append(float(np.sum(left*right,axis=-1).mean()))
            assert all(abs(np.sum(chord*p,axis=-1).mean()-2*v)<2e-13 for p,v in zip(pairs,direct))
            # Average the two translated z colors, with their actual N/2 edges each.
            strength=np.roll(np.linalg.norm(pairs[1]+pairs[2],axis=-1),-1,axis=0)
            ix=np.searchsorted([float(t) for t in THRESHOLDS],strength,side='right')-1
            weight=2*floors[ix]
            h=beta*(pairs[0]+pairs[1]+pairs[2])
            k=np.linalg.norm(h,axis=-1)
            assert k.min()>1.e-6
            g=pairs[1]-pairs[2]
            along=np.sum(h*g,axis=-1)/k
            A=ive(2,k)/ive(1,k)
            variance=(A/k)*np.sum(g*g,axis=-1)+(1-4*A/k-A*A)*along**2
            assert variance.min()>=0
            bare=variance.mean()/2
            score=(weight*variance).mean()/2
            draws.append([strength.mean(),(strength>=2).mean(),(strength>=3).mean(),bare,
                          2*floors[0]*bare,score,score-2*floors[0]*bare])
        allchains.append(np.mean(draws,axis=0))
    assert raw_hash.hexdigest()==ARCHIVE_SHA
    values=np.array(allchains)
    columns=['mean_strength_over_beta','fraction_ge_2beta','fraction_ge_3beta','equal_time_variance',
             'uniform_weighted','field_weighted','extra']
    return {"sha256":ARCHIVE_SHA,"scope":"12^3 x 6; 8 chains, two snapshots per chain; bare magnetic shear",
            "columns":columns,"chain_rows":values.tolist(),
            "mean":dict(zip(columns,values.mean(axis=0).tolist())),
            "whole_chain_se":dict(zip(columns,(values.std(axis=0,ddof=1)/np.sqrt(8)).tolist()))}


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--archive',action='store_true')
    args=cli.parse_args()
    result=certified()
    if args.archive: result['frozen_fields']=archive(result)
    print(json.dumps(result,indent=2))
