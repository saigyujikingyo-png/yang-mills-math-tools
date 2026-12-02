"""Finite-volume checks for the noncentral signed-arc bounds."""

import argparse
import json
from math import exp, gcd, log, pi
from pathlib import Path

import mpmath as mp
import numpy as np


HERE = Path(__file__).resolve().parent


def raw_wilson():
    stats = json.loads((HERE / "mixed_character_overlap_data/summary.json").read_text())
    intervals = dict(zip(stats["columns"], stats["periods"]["8"]["combined"]["primary_working_intervals"]))
    l_max = intervals["L"][1]
    edge_min = intervals["A"][0] + (intervals["Q"][0] - l_max) / 8
    root = l_max**.25
    first = (1-root)/2
    first_survival = ((1+root)/2)**2
    second = edge_min / (8*first_survival)
    last = (1-16*intervals["S"][1])/2
    return dict(L_upper=l_max, one_edge_loss_lower=edge_min,
                quarter_arc_fourth_root_upper=root, first_survival_upper=first_survival,
                mismatch_lower=[first, second, last], average_lower=(first+second+last)/3)


def dense_test(order, seed):
    # All positive kernels commute with the two translation permutations. The
    # random convolution also mixes two internal coordinates in each group cell.
    rng = np.random.default_rng(seed)
    hidden = 2
    pts = [(i,j,k) for i in range(order) for j in range(order) for k in range(hidden)]
    loc = {x: n for n,x in enumerate(pts)}
    dim = len(pts)
    shifts = []
    for dx,dy in [(1,0),(0,1)]:
        u = np.zeros((dim, dim))
        for n,(i,j,k) in enumerate(pts):
            u[n,loc[(i+dx)%order,(j+dy)%order,k]] = 1
        shifts.append(u)
    coeff = rng.uniform(.01, .3, (order,order,hidden,hidden))
    kernel = 8*np.eye(dim)
    for row,(i,j,k) in enumerate(pts):
        for col,(x,y,h) in enumerate(pts):
            kernel[row,col] += coeff[(x-i)%order,(y-j)%order,k,h]
    transfer = kernel @ kernel.T
    transfer /= np.linalg.eigvalsh(transfer)[-1]
    assert np.min(transfer)>0 and np.linalg.eigvalsh(transfer)[0]>0
    identity = np.eye(dim)
    ux, uy = shifts
    plus = (identity+ux)@(identity+ux)@(identity+uy)/8
    minus = (identity-ux)@(identity-ux)@(identity-uy)/8
    assert np.linalg.norm(transfer@minus-minus@transfer)<1e-13

    n, b0, multiple = 12, 2, 3
    bmax = n//2
    tp = [np.linalg.matrix_power(transfer, k) for k in range(multiple*n+1)]
    def w(k):
        return np.trace(tp[k]@plus@plus.T)
    prob = np.trace(tp[n]@minus@minus.T)/w(n)
    c = float((plus@plus.T)[0,0])
    theta = 2*b0/n
    chord = ((multiple-1)*log(w(2*b0))+(1-theta)*log(w(multiple*n)))/(multiple-theta)-log(w(n))
    rows = []
    trial = tp[b0]@plus
    prior = 1.
    for b in range(b0+1, bmax+1):
        signed = tp[b]@minus
        absolute = abs(signed)
        h, alpha = 2*b/n, (b-b0)/(bmax-b0)
        eta = 1-2*(1-h)/multiple
        hs = np.linalg.norm(tp[bmax-b]@absolute)**2/w(n)
        bound = c**(-(1-h)/multiple)*exp((1-eta*alpha)*chord)*prob**(eta*alpha)
        assert hs <= bound+2e-13
        mass = transfer@trial
        loss = (1-(signed/mass)**2)/2
        opposed = tp[n-2*b]@mass
        before = np.sum(mass*opposed)/w(n)
        mean_loss = np.sum(loss*mass*opposed)/(before*w(n))
        np.testing.assert_allclose(before, prior, rtol=3e-14)
        trial = (mass+signed**2/mass)/2
        after = np.linalg.norm(tp[bmax-b]@trial)**2/w(n)
        prior = after
        assert (1-mean_loss)**2-1e-13 <= after/before <= 1-1.5*mean_loss+1e-13
        # A same-circle replica plaquette when b divides the half-time.
        cycle = None
        if bmax % b == 0 and (ell := bmax//b) >= 2:
            absolute_trace = np.trace(np.linalg.matrix_power(absolute.T@absolute,ell))/w(n)
            signed_trace = np.trace(np.linalg.matrix_power(signed.T@signed,ell))/w(n)
            prefactor = 1. if order==2 else np.trace(tp[n])/w(n)
            assert hs <= prefactor**(1-1/ell)*absolute_trace**(1/ell)+1e-13
            assert absolute_trace >= signed_trace-1e-13
            cycle = dict(ell=ell, positive=absolute_trace, signed=signed_trace,
                         ratio=absolute_trace/signed_trace)
        rows.append(dict(b=b, absolute_arc=hs, curvature_upper=bound,
                         positive_survival=after, mismatch=mean_loss, cycle=cycle))
    assert min(row["mismatch"] for row in rows) >= 0
    return dict(order=order, n=n, theta=theta, log_curvature=chord, terminal=prob, rows=rows)


def hidden_chain(period, soft=False):
    # The hidden q-colour matrix has just two real entries (equal/unequal).
    # mp handles q=2**(period**2) without materializing even a single row.
    q = mp.mpf(2)**(period**2)
    share = 1/q
    energy = mp.mpf("2.5")
    mv = mp.mpf(".9")
    me = mp.mpf(1)/period if soft else mp.mpf(".44")
    theta = mp.mpf(".5")
    b0, end, width = period//4, period//2, 1
    def signed(t):
        z = mp.exp(-(energy+me)*t)
        off = share*(mp.exp(-mv*t)-z)
        return [off+z,off]
    def spatial(t):
        z = mp.exp(-energy*t)
        off = share*(1-z)
        return [off+z,off]
    def extend(f,t):
        z = mp.exp(-energy*t)
        mean = share*f[0]+(1-share)*f[1]
        return [z*x+(1-z)*mean for x in f]
    def square(f):
        return q*(f[0]**2+(q-1)*f[1]**2)
    def w(t):
        return 1+(q-1)*mp.exp(-energy*t)
    def log_chord(t0,t1,t2):
        # Subtract the common affine part analytically to resolve tiny curvature.
        def rest(t):
            return mp.log1p(mp.exp(energy*t)/(q-1))
        return ((t2-t1)*rest(t0)+(t1-t0)*rest(t2))/(t2-t0)-rest(t1)
    u = (mp.exp(-mv*period)+(q-1)*mp.exp(-(energy+me)*period))/w(period)
    f = spatial(b0)
    losses, survival = [], []
    for b in range(b0+width,end+1,width):
        predicted = extend(f,width)
        signed_b = signed(b)
        d = [(1-(s/c)**2)/2 for s,c in zip(signed_b,predicted)]
        other = extend(predicted,period-2*b)
        weights = [predicted[0]*other[0], (q-1)*predicted[1]*other[1]]
        losses.append(sum(a*x for a,x in zip(weights,d))/sum(weights))
        f = [(c+s*s/c)/2 for c,s in zip(predicted,signed_b)]
        survival.append(square(extend(f,end-b))/w(period))
    first_half = len(losses)//2
    assert mp.mpf(0) < min(losses) and max(losses) <= mp.mpf(".5")
    assert u <= survival[-1]+mp.mpf("1e-50")
    curvature = log_chord(theta*period,period,2*period)
    return dict(period=period, soft=soft,
                log10_heat_curvature=float(mp.log10(curvature)),
                old_log_K_squared_per_period=float(mp.log(w(2*b0)/w(period))/period),
                terminal_exponent=float(-mp.log(u)/period),
                positive_exponent=float(-mp.log(survival[-1])/period),
                first_half_mean_loss=float(sum(losses[:first_half])/first_half))


def scalar_control():
    # Free field with torus mass 1/P: scaled frequencies and the heat traces
    # at each fixed aspect are independent of P.
    h = np.arange(-9,10)
    hx, hy, hz = np.meshgrid(h,h,h,indexing="ij")
    omega = np.sqrt(1+(2*pi)**2*(hx**2+hy**2+hz**2))
    def log_z(aspect):
        return -np.log1p(-np.exp(-aspect*omega)).sum()
    theta, mult = .5, 2
    curvature = ((mult-1)*log_z(theta)+(1-theta)*log_z(mult))/(mult-theta)-log_z(1.)
    # Compute the signed finite filter from positive convolution/jump terms
    # for large P by treating the five Fourier transforms in extended precision.
    momega = [mp.sqrt(1+(2*mp.pi)**2*j) for j in range(3*10**2)]
    by_radius = {}
    for i in h:
        for j in h:
            vals,counts = np.unique(i*i+j*j+h*h,return_counts=True)
            by_radius[(int(i),int(j))]=[(int(v),int(c)) for v,c in zip(vals,counts)]
    strengths = [mp.exp(-o) for o in momega]
    def read(p):
        phase = [mp.exp(2j*mp.pi*i/p) for i in range(-27, 28)]
        def trace(x,y):
            out = mp.mpf(0)
            for (i,j), vals in by_radius.items():
                unit = phase[x*i+y*j+27]
                out -= sum(c*mp.log(abs(1-strengths[v]*unit)) for v,c in vals)
            return mp.exp(out)
        vals = [trace(x,y) for x,y in [(0,0),(1,0),(2,0),(1,1),(2,1)]]
        coeff = [3,7,1,4,1]
        signed = [1,-1,1,1,-1]
        u = sum(c*s*x for c,s,x in zip(coeff,signed,vals))/sum(c*x for c,x in zip(coeff,vals))
        return dict(period=p, scaled_sixth_weight=float(u*(p/mp.pi)**6),
                    physical_exponent=float(-mp.log(u)/p))
    return dict(theta=theta, multiple=mult, curvature=float(curvature),
                heat_log=[float(log_z(t)) for t in (theta,1,mult)],
                frequency_cube_radius=9, signed_checks=[read(p) for p in (32,128,512)])


def orbit_checks():
    from itertools import product
    d, width, period, mass = 4, .7, 3.5, .31
    spins = np.array(list(product((-1,1), repeat=d)))
    locate = {tuple(s):i for i,s in enumerate(spins)}
    def kernel(t):
        r = exp(-mass*t)
        return ((1+r*spins[:,None,:]*spins[None,:,:])/2).prod(axis=2)
    past, future = kernel(width), kernel(period-width)
    largest = 0.
    for eta in range(d):
        perm = np.zeros_like(past)
        for i,s in enumerate(spins):
            perm[i,locate[tuple(np.roll(s,eta))]] = 1.
        bridge = past*(future@perm).T
        orbit = [0]
        while (new := (orbit[-1]+eta)%d) != 0:
            orbit.append(new)
        for g in range(d):
            corr = np.sum(bridge*spins[:,0,None]*spins[None,:,g])/bridge.sum()
            theory = 0.
            if g in orbit:
                dt, length = orbit.index(g)*period+width, len(orbit)*period
                theory = (exp(-mass*dt)+exp(-mass*(length-dt)))/(1+exp(-mass*length))
            largest = max(largest,abs(corr-theory))
    assert largest < 3e-15
    return largest


def ultralocal(period):
    # Trace of a spatial permutation: each length-l orbit contributes (1+r**l).
    volume = period**3
    gamma, m0 = mp.mpf(".6"), mp.mpf("1.2")
    count = mp.ceil(mp.exp(period**2-gamma*period))
    low, fast = mp.exp(-m0*period), mp.exp(-period**2)
    def logtrace(x,y):
        length = period//gcd(period,gcd(x,y))
        return (volume//length)*(mp.log1p(low**length)+count*mp.log1p(fast**length))
    net = [(0,0),(1,0),(2,0),(1,1),(2,1)]
    coeff, sign = [3,7,1,4,1], [1,-1,1,1,-1]
    increments = [mp.expm1(logtrace(x,y)) for x,y in net]
    numerator = sum(v*c*s for v,c,s in zip(increments,coeff,sign))/16
    w = 1+sum(v*c for v,c in zip(increments,coeff))/16
    u = numerator/w
    one = volume*(low+count*fast)
    lower = mp.mpf(3)/16*one/(1+increments[0])
    upper = mp.mpf(3)/16*one+one**2*mp.exp(one)/2
    assert lower <= u*(1+mp.mpf("1e-55")) and u <= upper*(1+mp.mpf("1e-55"))
    b = period/2-1
    negative_log_error = count*mp.exp(-2*period*b)/128-2*mp.log(period)
    assert negative_log_error > 0
    return dict(period=period, terminal_u=float(u), terminal_exponent=float(-mp.log(u)/period),
                ratio_to_one_particle=float(u/(mp.mpf(3)/16*one)),
                log10_of_negative_log_registration_error_lower=float(mp.log10(negative_log_error)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    mp.mp.dps = 60
    result = dict(wilson=raw_wilson(), dense=[dense_test(o,17+o) for o in (2,3)],
                  hidden=[hidden_chain(p,s) for s in (False,True) for p in (16,64,256)],
                  free=scalar_control(), ultralocal=[ultralocal(p) for p in (16,64,256)],
                  finite_twisted_orbit_error=orbit_checks())
    raw = json.dumps(result, indent=2, allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(raw)
    else:
        print(raw, end="")


if __name__=="__main__":
    main()
