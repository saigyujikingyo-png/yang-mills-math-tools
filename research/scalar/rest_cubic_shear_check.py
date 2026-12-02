"""Pure-electric splitting and cubic E diagnostics on the frozen ordinary-Wilson archives."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import factorial
import numpy as np

from scalar.shear_wilson_archive import ARCHIVE, BASELINE, LENGTHS, check_symmetry
from scalar.ward_overlap_attack.attack import all_rulers, centered_row, planned_rows


def bessel_bounds(order,beta):
    h = beta/2
    term = h**order/factorial(order)
    total = term
    for k in range(1,25):
        term *= h*h/(k*(k+order))
        total += term
    ratio = h*h/(25*(25+order))
    assert ratio<1
    return total,total+term*ratio/(1-ratio)


def splitting(beta):
    one,two,three = [bessel_bounds(i,beta) for i in range(1,4)]
    rlo,rhi = two[0]/one[1],two[1]/one[0]
    qlo,qhi = three[0]/one[1],three[1]/one[0]
    assert rhi**4 < F(1,12)
    assert min(1-rhi**4, rlo**4-max(rhi**5,qhi**4)) > F(1,40)
    g = lambda t: (1+t)/(2*(1-t))
    def estimate(r,q,subtract):
        return 12*(g(r*r)+3*g(r*r*q)-4*g(subtract**4))/16
    low,high = estimate(rlo,qlo,rhi),estimate(rhi,qhi,rlo)
    assert 0<low<=high<1
    n = 10**9
    return F(low*n//1,n),F(-(-high*n//1),n)


def cone_score(chains,rays):
    """Largest one-sided studentized score over the cone of the three signed time coordinates."""
    scores = []
    for size in range(1,len(rays)+1):
        for face in combinations(rays,size):
            samples = np.column_stack([sign*chains[:,k] for sign,k in face])
            mean = samples.mean(axis=0)
            covariance = np.atleast_2d(np.cov(samples,rowvar=False))
            if len({k for _,k in face})<size:
                continue
            direction = np.linalg.solve(covariance,mean)
            if min(direction)>=0:
                scores.append(float(np.sqrt(len(chains)*(mean@direction))))
    return max([0.0]+scores)


def read_shear(length):
    step = 2 if length==24 else 1
    n = length//step
    chain_rows = []
    for chain in range(12):
        name = f'L{length}_chain{chain:02d}.npz'
        with np.load(ARCHIVE/name) as source,np.load(BASELINE/name) as earlier:
            assert sha256(earlier['faces'].tobytes()).hexdigest()==str(source['reference_sha256'])
            assert float(source['reference_error'])<5e-13
            electric,magnetic = source['parts'][:,:,0],source['parts'][:,:,1]
            shear = electric+(magnetic+np.roll(magnetic,-step,axis=-1))/2
        diff = shear-np.roll(shear,-step,axis=-1)
        c = [-n**3*np.mean(diff*np.roll(diff,-(t+2)*step,axis=-1)) for t in range(n-3)]
        np.testing.assert_allclose(c,c[::-1],atol=2e-14)
        chain_rows.append(c)
    plans = [(info,r) for info,r,_ in planned_rows() if info['length']==length and info['two_strictly_free_arcs']]
    times = sorted({t for _,r in plans for t in centered_row(r,n)})
    chains = np.array(chain_rows)
    result = all_rulers(chains,times)
    cutoff = result['joint_Hotelling_working_cutoff']
    scored = []
    for info,row in plans:
        values = sum(float(a)*chains[:,k] for k,a in centered_row(row,n).items())
        error = values.std(ddof=1)/np.sqrt(len(values))
        scored.append((-values.mean()/error,info['id']))
    cones = {}
    for info,_ in plans:
        s = info['s_ell']
        key = (info['kind'],s)
        if key in cones:
            continue
        if key[0]=='overlap':
            times_signs = [(-1,1),(1,1+s),(-1,1+2*s)]
        else:
            times_signs = [(-1,1+s),(1,1+2*s),(-1,1+4*s)]
        rays = [(sign,min(k,n-4-k)) for sign,k in times_signs]
        cones[key] = cone_score(chains,rays)
    return {'times':times,'score':result['largest_absolute_studentized_linear_combination'],
            'cutoff':cutoff,'tested':len(plans),'passing':sum(s>cutoff for s,_ in scored),
            'best_signed_score':max(scored),'all_positive_coefficients_best':max(cones.values()),
            'cone_scores':cones}


if __name__=='__main__':
    check_symmetry()
    for beta in map(F,['2.299188','2.510363']):
        lo,hi = splitting(beta)
        print('beta_t',float(beta),'12J interval',f'[{float(lo):.9f}, {float(hi):.9f}]')
    for length in LENGTHS:
        print('cubic E, L',length,read_shear(length))
