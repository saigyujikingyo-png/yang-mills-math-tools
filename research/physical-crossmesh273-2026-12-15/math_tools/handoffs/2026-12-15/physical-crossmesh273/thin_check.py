"""Finite XTH checks. No Wilson configurations are sampled here."""

from itertools import product
from math import pi

import numpy as np


def inclusions():
    """The finite union bound used before all limits in XTH7."""
    count = 0
    for size in range(1, 6):
        for row in product((0, 1), repeat=2*size+1):
            columns = row[:size]
            filters = row[size:-1]
            target = row[-1]
            upper = sum(a*(1-w) for a, w in zip(columns, filters))
            joint = min(filters)
            upper += target*(1-joint) + (1-target)*joint
            assert min(columns)*(1-target) <= upper
            count += 1
    print("XTH7 Boolean tables", count)


def heat(matrix, length):
    eig, vec = np.linalg.eigh(matrix)
    return (vec * np.exp(-length*eig)) @ vec.T


def zero_gap():
    """Noncommuting nested tests on cycles with a positive potential."""
    count = 0
    restrictions = 0
    gen = np.random.default_rng(273)
    for dim in (4, 7, 11):
        eye = np.eye(dim)
        shift = np.roll(eye, 1, axis=0)
        h = 2*eye - shift - shift.T + np.diag(gen.uniform(0, .25, dim))
        norm_h = np.linalg.norm(h, 2)
        k = np.trace(heat(h, 4))
        complement = heat(h, 2.5)
        last_mass = 0.
        for rank in range(1, dim+1):
            # Heat on the retained subspace, extended by zero.
            restricted = np.zeros_like(h)
            restricted[:rank, :rank] = heat(h[:rank, :rank], 1.5)
            mass = np.trace(restricted @ complement)
            assert last_mass-1e-12 <= mass <= k+1e-12
            last_mass = mass
            restrictions += 1
            if rank == dim:
                assert abs(mass - k) < 1e-12
                continue
            large = np.diag((np.arange(dim) < rank).astype(float))
            small = np.diag((np.arange(dim) < (rank+1)//2).astype(float))
            assert np.allclose(small @ large, small)
            assert np.linalg.norm(h @ large - large @ h) > 0.5
            for d in (1., .125, 1/128, 1/4096, 0.):
                step = heat(h, d)
                rest = heat(h, 4-d)
                # Subtract I only between the nested complementary projections.
                loss = np.trace(small @ step @ (eye-large) @ rest)
                diff = np.trace(small @ (step-eye) @ (eye-large) @ rest)
                assert abs(loss-diff) < 2e-13
                assert -2e-13 <= loss <= d*norm_h*np.trace(rest)+2e-13
                count += 1
    print("XTH6 finite restrictions", restrictions, "XTH7 heat gaps", count)


def averaged_mark():
    """A moving random measure on a cyclic table with a diagonal heat spectrum."""
    gen = np.random.default_rng(1273)
    cases = 0
    residual = 0.
    for dim in (9, 17, 33, 65):
        pos = np.arange(dim)
        p = pos - dim//2
        phase = 2j*pi/dim
        # X_r f(l)=f(l-r), so column p has character exp(+2 pi i p r/dim).
        u = np.exp(-phase*np.outer(pos, p))/np.sqrt(dim)
        energy = abs(p)/2
        k = np.exp(-4*energy).sum()
        dp = p[:, None]-p[None, :]
        left, right = energy[:, None], energy[None, :]
        gap = abs(left-right)
        coeff = np.divide(-np.expm1(-4*gap), gap, out=np.full_like(gap, 4.),
                          where=gap > 0)
        integral = np.exp(-4*np.minimum(left, right))*coeff
        dist = np.minimum(pos, dim-pos)
        eta = np.maximum(0., 1-(5*dist/dim)**2)**3
        eta /= eta.sum()
        ehat = np.fft.fft(eta)
        d2 = np.abs(np.roll(eta, 1)+np.roll(eta, -1)-2*eta).sum()
        # One measure for each state. Each row has mass at most one.
        measures = gen.random((dim, dim))**6
        measures /= measures.sum(axis=1)[:, None]
        measures[::7] = 0.
        moved = sum(w*np.roll(measures, (r, r), axis=(0, 1))
                    for r, w in enumerate(eta) if w)
        for n in range(-(dim//3), dim//3+1):
            freq = np.exp(-phase*n*pos)
            f = measures @ freq
            m = moved @ freq
            obs = (u.conj().T * m) @ u
            source = (u.conj().T * f) @ u
            predicted = source * ehat[(n-dp) % dim]
            err = np.max(abs(obs-predicted))
            residual = max(residual, err)
            assert err < 1e-12
            v = np.mean(abs(f)**2)
            weight = abs(obs)**2/k
            assert abs((weight*np.exp(-4*left)).sum()-np.mean(abs(m)**2)) < 1e-12
            assert np.mean(abs(m)**2) <= v+1e-12
            # Compare the heat-basis formula and direct multiplication.
            for t in (0., .5, 2., 3.75, 4.):
                b = (u*np.exp(-t*energy)) @ u.conj().T
                c = (u*np.exp(-(4-t)*energy)) @ u.conj().T
                direct = np.sum(m[:, None]*b*m.conj()[None, :]*c.T)/k
                spectral = np.sum(weight*np.exp(-(4-t)*left-t*right))
                assert abs(direct-spectral) < 2e-12
            if n:
                high = abs(dp) >= abs(n)/2
                # Midpoint and two endpoint bounds in the high part.
                a0 = np.sum(high*weight*np.exp(-4*left))
                a2 = np.sum(high*weight*np.exp(-2*(left+right)))
                a4 = np.sum(high*weight*np.exp(-4*right))
                assert max(a0, a4) <= v + 1e-12
                assert a2 <= dim*np.exp(-abs(n)/2)+1e-12
                bound = (4*v if v <= dim*np.exp(-abs(n)/4) else 16*v/abs(n))
                assert np.sum(high*weight*integral) <= bound+1e-12
                # No modular alias on the low part because |n|<=dim/3.
                eta_bound = min(1., d2*dim**2/(4*n*n))
                assert np.max(abs(ehat[(n-dp[~high]) % dim])) <= eta_bound+1e-12
                assert np.sum((~high)*weight*integral) <= 4*v*eta_bound**2+1e-12
            cases += 1
    print("XTH10-12 translated marks", cases, "max phase error", f"{residual:.2g}")


def common_support():
    """Finite row unions, positive convolution, Cauchy and Parseval."""
    count = 0
    dim = 8
    distance = np.minimum(np.arange(dim), dim-np.arange(dim))
    for mask in range(1 << dim):
        hit = (mask & (1 << np.arange(dim))) != 0
        # Three time slices, each allowed to carry no mark.
        rows = [hit & (np.arange(dim) % 3 == r) for r in range(3)]
        marks = sum(row/max(1, row.sum()) for row in rows)/len(rows)
        for radius in (0, 1, 2):
            kernel = np.maximum(0, radius+1-distance)
            kernel = kernel/kernel.sum()
            halo = np.logical_or.reduce([np.roll(hit, j)
                                         for j in range(-radius, radius+1)])
            failed = np.logical_or.reduce([np.roll(row, j) for row in rows
                                           for j in range(-radius-1, radius+2)])
            assert np.all(~halo | failed)
            smooth = sum(w*np.roll(marks, j) for j, w in enumerate(kernel))
            assert not smooth[~halo].any()
            l2 = smooth @ smooth
            fourier = np.fft.fft(kernel)*np.fft.fft(marks)
            assert abs(l2-(abs(fourier)**2).sum()/dim) < 1e-13
            assert marks.sum()**2 <= halo.sum()*l2+1e-13
            count += 1
    print("XTH8,14 finite neighborhoods", count)


def harmonic_energy():
    """Harmonic diagonal, geometric bound off it, and the Abel identity."""
    count = 0
    dim = 8
    modes = np.arange(1, 513)
    for mask in range(1, 1 << dim):
        pos = np.flatnonzero(mask & (1 << np.arange(dim)))
        k = len(pos)
        theta = 2*pi*pos/dim
        z = np.exp(1j*(theta[:, None]-theta[None, :]))
        power = abs(np.exp(-1j*np.outer(modes, theta)).mean(axis=1))**2
        bound = np.sum(2/abs(1-z[~np.eye(k, dtype=bool)]))/k**2
        for n in (1, 17, 128, 511):
            excess = np.sum((power[:n]-1/k)/modes[:n])
            assert abs(excess) <= bound+1e-12
        for q in (.25, .7, .9, .96):
            exact = np.mean(1-np.log(abs(1-q*z)))
            series = 1+np.sum(power*q**modes/modes)
            tail = q**513/(513*(1-q))
            assert -1e-12 <= exact-series <= tail+1e-12
            count += 1
    print("XTH15 finite point sets", (1 << dim)-1, "XTH16 Abel sums", count)


def dyadic_tree():
    """Enumerate all covers of eight leaf cells and realize the resulting flow."""
    count = 0
    leaves = 8
    for alpha in (.25, .5, .875):
        capacity = np.zeros(2*leaves)
        covers = [[] for _ in range(2*leaves)]
        for node in range(2*leaves-1, 0, -1):
            depth = node.bit_length()-1
            width = leaves >> depth
            start = (node-(1 << depth))*width
            capacity[node] = (width/leaves)**alpha
            covers[node] = [(((1 << width)-1) << start, capacity[node])]
            if node >= leaves:
                covers[node].append((0, 0.))
            else:
                covers[node].extend((a | b, x+y) for a, x in covers[2*node]
                                    for b, y in covers[2*node+1])
        for mask in range(1 << leaves):
            need = np.zeros_like(capacity)
            need[leaves:] = capacity[leaves:]*((mask >> np.arange(leaves)) & 1)
            for node in range(leaves-1, 0, -1):
                need[node] = min(capacity[node], need[2*node]+need[2*node+1])
            optimum = min(cost for cells, cost in covers[1] if mask & ~cells == 0)
            assert abs(need[1]-optimum) < 1e-13
            flow = np.zeros_like(need)
            flow[1] = need[1]
            for node in range(1, leaves):
                flow[2*node] = min(flow[node], need[2*node])
                flow[2*node+1] = flow[node]-flow[2*node]
            assert np.all(flow >= 0) and np.all(flow <= need+1e-13)
            assert abs(flow[leaves:].sum()-optimum) < 1e-13
            count += 1
    print("XTH17 dyadic capacities", count, "covers per tree", len(covers[1]))


if __name__ == "__main__":
    inclusions()
    zero_gap()
    averaged_mark()
    common_support()
    harmonic_energy()
    dyadic_tree()
