"""Separated reflected four-translation Laplacians of a Wilson time difference."""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import combinations, product
from math import comb, log

import numpy as np
from scipy.integrate import quad
from scipy.special import ive

from scalar.casimir_word_budget import short_entry
from scalar.local_word_slab import SOURCE, name, read_sources
from scalar.radial_shell_pilot import AXIS, SHAPE, multiply
from scalar.radial_shell_wilson_profile_run import DATA
from scalar.word_loop_gram_archive import features, incident_staples


LAGS = (5,6)
RECT_LAGS = (4,5,6)


def centered_laplacian(field):
    result = -8*field
    for axis in range(4):
        result = result + np.roll(field,1,axis=axis) + np.roll(field,-1,axis=axis)
    return result


def laplacian_stencil():
    pts = [((0,0,0,0),-8)]
    for mu,s in product(range(4),(-1,1)):
        pts.append((tuple(s*int(mu==k) for k in range(4)),1))
    return pts


def conditional_geometry():
    coeff = defaultdict(int)
    for x,c in laplacian_stencil():
        coeff[x] += c
        coeff[(x[0]+1,*x[1:])] -= c
    assert all(c != 0 for c in coeff.values())
    for lag in RECT_LAGS:
        close_pairs = []
        for (x,c),(y,d) in product(coeff.items(),repeat=2):
            dt = (lag+y[0]-x[0])%12
            if min(dt,12-dt) <= 1:
                close_pairs.append((dt,x[1:]==y[1:],-c*d))
        assert close_pairs == ([(1,True,1)] if lag==4 else [])


def position_moments(field, axes, lags):
    """lag counts center-to-center distance, including the odd reflection sign."""
    lap = centered_laplacian(field)
    values = []
    for axis in axes:
        y = field-np.roll(field,-1,axis=axis)
        lap_y = lap-np.roll(lap,-1,axis=axis)
        values.append([[-np.mean(y*np.roll(y,-lag,axis=axis)),
                        -np.mean(lap_y*np.roll(lap_y,-lag,axis=axis))] for lag in lags])
    return np.mean(values,axis=0)


def orbit_kernels(orbit,n,lags):
    angles = (2*np.pi/n)*orbit
    squared_differences = 4*np.sin(angles/2)**2
    lap_sq = np.sum(squared_differences,axis=1)**2
    kernels = []
    for lag in lags:
        base = -np.mean(squared_differences*np.cos(lag*angles),axis=1)
        kernels.append([base,base*lap_sq])
    return np.asarray(kernels)


def exact_transfer():
    n = 12
    # Spatial translation along one axis swaps the two states, with three other
    # Euclidean directions consisting of time and two trivial spatial shifts.
    weights = ((9,7),(7,9))
    total = 0
    norms = np.zeros((len(LAGS),2),dtype=object)
    for row in product((0,1),repeat=n):
        w = 1
        for t in range(n):
            w *= weights[row[t-1]][row[t]]
        f = [1-2*s for s in row]
        y = [f[t]-f[(t+1)%n] for t in range(n)]
        lap = [y[t-1]+y[(t+1)%n]-6*y[t] for t in range(n)]
        for i,lag in enumerate(LAGS):
            norms[i] += [-w*y[0]*y[lag],-w*lap[0]*lap[lag]]
        total += w
    z = Fraction(1,8)
    multiplier = z+1/z-6
    for a,b in norms:
        assert b > 0 and Fraction(b,a) == multiplier**2
    return [[str(Fraction(a,total)),str(Fraction(b,total))] for a,b in norms]


def free_scalar():
    n = 12
    indices = np.stack(np.meshgrid(*(4*[np.arange(n)]),indexing='ij'),axis=-1).reshape(-1,4)
    spread = np.sum(4*np.sin(np.pi*indices/n)**2,axis=1)
    kernels = orbit_kernels(indices,n,LAGS)
    results = []
    for mass_sq in (0.,.5,1.):
        covariance = np.divide(1.,mass_sq+spread,out=np.zeros_like(spread),where=mass_sq+spread>0)
        values = np.einsum('lkq,q->lk',kernels,covariance)/n**4
        assert np.all(values[:,0]>0)
        np.testing.assert_allclose(values[:,1],mass_sq**2*values[:,0],rtol=0,atol=1e-13)
        results.append(values.tolist())
    return results


def short_distance_difference():
    """Continuum trace UV with h1=h, and separately the finite-step point kernel."""
    norm = Fraction(1)-Fraction(2,2**8)+Fraction(1,3**8)
    j0 = short_entry(1)-2*short_entry(2)+short_entry(3)
    def residue(b):
        if b==1:
            return 1/14
        high = b*b
        polynomial = defaultdict(int)
        for i,j in product(range(5),range(4)):
            polynomial[i+j] += comb(4,i)*high**(4-i)*(-1)**i*comb(3,j)*(-1)**(3-j)
        rational = Fraction(0)
        for k,a in polynomial.items():
            if k!=5:
                rational += Fraction(a,k-5)*(Fraction(high)**(k-5)-1)
        val = 20*(rational+polynomial[5]*log(high))/(high-1)**8
        direct = quad(lambda u: 20*u**4*(1-u)**3/(u+high*(1-u))**6,0,1,epsabs=1e-14)[0]
        assert abs(val-direct)<1e-13
        return val
    total = 1-(residue(1)-2*residue(2)+residue(3))/float(norm)
    pts = laplacian_stencil()
    def y_cov(x):
        return sum(Fraction(c,(sum(t*t for t in x[1:])+(x[0]+dt)**2)**4)
                   for dt,c in ((-1,1),(0,-2),(1,1)))
    point_ratios = []
    for lag in RECT_LAGS:
        shifted = (lag,0,0,0)
        response = sum(c*d*y_cov(tuple(a+b+s for a,b,s in zip(v,w,shifted)))
                       for v,c in pts for w,d in pts)
        point_ratios.append(float(response/y_cov(shifted)))
    return str(j0/norm),float(j0/norm),total,point_ratios


def read_cube(job):
    length, chain = job
    n = 12 if length==24 else length
    path = DATA/f'L{length}_chain{chain:02d}.npz'
    with np.load(path) as saved:
        p = saved['orbit_power'][:,2,:]
        kernels = orbit_kernels(saved['orbits'],n,LAGS)
        values = np.einsum('dk,lnk->dln',p,kernels,optimize=False)
    # Reconstruct the same reflected quantities in position space on every
    # archived full mark. The first index labels subgrid offsets, not chains.
    agreement = 0.
    with np.load(path.with_name(path.stem+'_fields.npz')) as images:
        for key in images.files:
            field = images[key][:,2].astype(float)
            direct = np.mean([position_moments(f,range(4),LAGS) for f in field],axis=0)
            draw = int(key.removeprefix('draw'))
            agreement = max(agreement,float(np.max(abs(direct-values[draw]))))
    assert agreement < 1e-13
    return values,agreement


def read_rotated(job):
    chain, draw = job
    u = np.fromfile(SOURCE/(name(chain,draw)+'.f32'),dtype='<f4').astype(float).reshape(SHAPE)
    u /= np.linalg.norm(u,axis=-1,keepdims=True)
    raw_values, integrated_values = [], []
    staples = {i: incident_staples(u,i) for i in (1,2,3)}
    single = {}
    for i,s in staples.items():
        length = np.linalg.norm(s,axis=-1)
        h = 2.299188*length
        single[i] = s*np.divide(ive(2,h),length*ive(1,h),out=np.zeros_like(h),where=h>0)[...,None]
    # In each of the three equivalent long directions, use the (genuinely
    # single-slice) face spanned by the other two long directions.
    for i,j in combinations((1,2,3),2):
        time_direction, = set((1,2,3))-{i,j}
        a,d = u[...,i,:],u[...,j,:]
        b = np.roll(d,-1,axis=AXIS[i])
        c = np.roll(a,-1,axis=AXIS[j])
        raw, conditional = features(u,staples,i,j,False)
        face, mean4 = raw[...,0], conditional[...,0]  # Both have the same fixed 1/2 subtracted.
        time = AXIS[time_direction]
        raw_values.append(position_moments(face,(time,),RECT_LAGS))
        measured = position_moments(mean4,(time,),RECT_LAGS)
        # At center lag 4 a single pair of extremal temporal terms has lag 1
        # and coefficient +1 after reflection. Restore this pair by integrating
        # orthogonal-direction original edges, which share no Wilson action face.
        ab, dc = multiply(a,b), multiply(d,c)
        ah,dh = single[i],single[j]
        bh = np.roll(single[j],-1,axis=AXIS[i])
        ch = np.roll(single[i],-1,axis=AXIS[j])
        mi = .5*np.sum(multiply(ah,b)*dc+ab*multiply(d,ch),axis=-1)-.5
        mj = .5*np.sum(multiply(a,bh)*dc+ab*multiply(dh,c),axis=-1)-.5
        true_lag1 = .5*np.mean(mi*np.roll(mj,-1,axis=time)+mj*np.roll(mi,-1,axis=time))
        # Express the correction with the same centering used by the two paths.
        # The missing linear parts from the subtracted constant cancel in the
        # population because raw and conditional faces have identical means.
        measured[0,1] += true_lag1-np.mean(mean4*np.roll(mean4,-1,axis=time))
        integrated_values.append(measured)
    return np.stack([np.mean(v,axis=0) for v in (raw_values,integrated_values)])


def summarize(rows):
    mean = np.mean(rows,axis=0)
    se = np.std(rows,axis=0,ddof=1)/np.sqrt(len(rows))
    return np.stack([mean,se],axis=-1)


def main():
    conditional_geometry()
    print('shrinking time difference: fraction J=0, all orders, and separate point stencil ratios',
          short_distance_difference())
    print('exact Gaussian checks',free_scalar())
    print('exact two-state norm pairs',exact_transfer())
    print('16-field archive hash',read_sources())
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = list(product(range(8),(16,48)))
        rect = np.array(list(pool.map(read_rotated,jobs))).reshape(8,2,2,len(RECT_LAGS),2)
        print('rotated original, raw and conditionally integrated, chain means and standard errors',
              summarize(rect.mean(axis=1)).tolist())
        for length in (12,24,16):
            by_chain = list(pool.map(read_cube,[(length,c) for c in range(12)]))
            rows = np.stack([values for values,_ in by_chain])
            print(f'{length}^4 marks {rows.shape[0]*rows.shape[1]}, max direct discrepancy',
                  max(err for _,err in by_chain))
            print('chain means and standard errors',summarize(rows.mean(axis=1)).tolist())
            print('first and second half of each chain',
                  np.mean(rows[:,:rows.shape[1]//2],axis=(0,1)).tolist(),
                  np.mean(rows[:,rows.shape[1]//2:],axis=(0,1)).tolist())


if __name__=='__main__':
    main()
