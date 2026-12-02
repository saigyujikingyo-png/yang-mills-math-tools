"""Open SU(2) Wilson rectangles, shared-edge covariance and two-face transfer."""

from functools import cache
from math import asinh, ceil, cos, exp, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.special import ive

from scalar.two_faces import transitions


def curl_matrix(width, height):
    horizontal = {(i, j): i + width*j for j in range(height + 1)
                  for i in range(width)}
    vertical = {(i, j): len(horizontal) + i + (width + 1)*j
                for j in range(height) for i in range(width + 1)}
    curl = np.zeros((width*height, len(horizontal) + len(vertical)), dtype=int)
    chords = []
    for j in range(height):
        for i in range(width):
            row = i + width*j
            curl[row, horizontal[i,j]] = 1
            curl[row, vertical[i+1,j]] = 1
            curl[row, horizontal[i,j+1]] = -1
            curl[row, vertical[i,j]] = -1
            chords.append(horizontal[i,j+1])
    return curl, chords


def modes(width, height):
    x = np.arange(1, width + 1) * np.pi / (width + 1)
    y = np.arange(1, height + 1) * np.pi / (height + 1)
    c = (4 * np.sin(x / 2)[:, None]**2 + 4 * np.sin(y / 2)[None, :]**2).ravel()
    energy = 4 * np.arcsinh(np.sqrt(c) / 2)
    weight = 1.5 * c / (4 + c)
    return c, energy, weight


def square_constant(size, step):
    _, energy, weight = modes(size, size)
    filtered = weight * (-np.expm1(-step*energy))
    return filtered.sum() / filtered[0]


def thermodynamic_filtered_weight(step):
    def inner(kx, ky):
        c = 4*(sin(kx/2)**2 + sin(ky/2)**2)
        return 1.5*c/(4+c) * (-np.expm1(-4*step*asinh(sqrt(c)/2)))
    return quad(lambda x: quad(lambda y: inner(x,y), 0, pi)[0], 0, pi)[0]/pi**2


def check_crossover():
    b, t = 1, 0.25
    labels = np.arange(1., 100)
    radius = np.hypot(labels[:,None],labels[None,:])
    target = (3*b*pi**3/4) * np.sum(radius**3 * np.exp(-2*pi*b*t*radius))
    for size in (79,159,319):
        length = size + 1
        _, energy, weight = modes(size,size)
        difference = np.mean(weight*(-np.expm1(-b*energy)) * np.exp(-int(t*length)*b*energy))
        print(f"crossover R={size:3d}, L^5 D={length**5*difference:.7f}, limit={target:.7f}")
    assert abs(length**5*difference/target-1) < .04


def plane_scaled_difference(n, b=1, time_offset=0):
    # Polar angle symmetry in [0,pi]^2. The substitution x=2bn|k|
    # isolates the low-momentum region. The cutoff x=180 gives a negligible
    # quadrature tail for the n used here.
    scale = 2 * b * n

    def angular(theta):
        def radial(x):
            r = x / scale
            c = 4 * (sin(r*cos(theta)/2)**2 + sin(r*sin(theta)/2)**2)
            energy = 4 * asinh(sqrt(c)/2)
            weight = 1.5*c/(4+c)
            return ((n / (2*b))**2 * (n * weight) * x
                    * (-np.expm1(-b*energy)) * exp(-(b*n + time_offset)*energy))
        return quad(radial, 0, min(180, scale*pi/cos(theta)), epsabs=1e-12)[0]

    return 2 / pi**2 * quad(angular, 0, pi/4, epsabs=1e-11)[0]


@cache
def magnetic_matrix(cutoff):
    states = [(a,b,c) for a in range(cutoff) for b in range(a,cutoff)
              for c in range(b-a, min(a+b+1, cutoff), 2)]
    index = {state: i for i, state in enumerate(states)}
    gram = np.array([1/((a+1)*(b+1)*(c+1)) for a,b,c in states])
    orbit = np.array([1 if a == b else 2 for a,b,c in states])
    rows, cols, data = [], [], []
    for j, state in enumerate(states):
        for arm in range(2):
            for (a,b,c), weight in transitions(state, arm):
                if max(a,b,c) >= cutoff:
                    continue
                i = index[(min(a,b),max(a,b),c)]
                rows.append(i)
                cols.append(j)
                data.append(float(weight)*sqrt(gram[i]/gram[j] * orbit[j]/orbit[i]))
    magnetic = coo_matrix((data, (rows, cols)), shape=(len(states),len(states))).tocsr()
    asymmetry = magnetic - magnetic.T
    assert np.max(np.abs(asymmetry.data), initial=0) < 2e-14
    return np.asarray(states), magnetic


def bessel_tail(order, argument):
    """Upper bound on sum_{j>=order} exp(-argument) I_j(argument).

    I_(j+1)/I_j <= argument/(2(j+1)) gives a geometric residual
    once the finite prefix is summed. Values use ordinary double precision.
    """
    stop = max(order + 12, ceil(argument) + 15)
    terms = ive(np.arange(order, stop), argument)
    ratio = argument / (2 * (stop + 1))
    return terms.sum() + ive(stop, argument) / (1 - ratio)


def discrete_two_faces(beta, inner, outer):
    states, magnetic = magnetic_matrix(outer)
    keep = np.flatnonzero(states.max(axis=1) < inner)
    v = ive(np.arange(outer + 2) + 1, beta) / ive(1, beta)
    a,b,c = states[keep].T
    root_d = np.sqrt(v[a]**3 * v[b]**3 * v[c])
    lower_half, upper_half = inner//2, (inner+1)//2
    # a+b>=c; centered adjacent indices maximize v_a*v_b at fixed sum.
    d_tail = max(v[inner]**3*v[upper_half],
                 v[inner]*(v[lower_half]*v[upper_half])**3)

    degree = 1
    while 2*bessel_tail(degree+1, 2*beta) > 1e-15:
        degree += 1
    coefficients = 2*ive(np.arange(degree+1), 2*beta)
    coefficients[0] /= 2

    def exp_magnetic(vector):
        previous = vector
        current = magnetic @ vector / 2
        result = coefficients[0]*previous + coefficients[1]*current
        for coefficient in coefficients[2:]:
            previous, current = current, magnetic @ current - previous
            result += coefficient * current
        return result

    def matvec(vector, insertion=0):
        source = np.zeros(len(states))
        source[keep] = root_d * vector
        result = exp_magnetic(source)
        for _ in range(insertion):
            result = magnetic @ result
        return root_d * result[keep]

    operator = LinearOperator((len(keep),len(keep)), matvec=matvec, dtype=float)
    levels, vectors = eigsh(operator, k=3, which="LA", tol=2e-13,
                            v0=np.ones(len(keep)), ncv=14)
    levels, vectors = levels[::-1], vectors[:,::-1]
    vacuum = vectors[:,0]
    mag1, mag2 = matvec(vacuum, 1), matvec(vacuum, 2)
    mean = (vacuum @ mag1)/levels[0]
    variance = (vacuum @ mag2)/levels[0] - mean**2
    weights = (vectors[:,1:].T @ mag1)**2 / (levels[1:]*levels[0])
    residual = max(np.linalg.norm(matvec(vectors[:,i])-levels[i]*vectors[:,i])
                   for i in range(3))
    norms = []
    for j in range(3):
        first_unmatched = 2*(outer-inner+1)-j
        norms.append(2**j * (4*bessel_tail(first_unmatched, 2*beta)
                              + 2*bessel_tail(degree+1, 2*beta)))
    return levels, variance, weights, d_tail, norms, residual


def main():
    for width,height in ((1,1),(2,1),(2,3),(3,4)):
        curl, chords = curl_matrix(width,height)
        c, _, _ = modes(width,height)
        assert abs(round(np.linalg.det(curl[:,chords]))) == 1
        assert np.allclose(np.linalg.eigvalsh(curl @ curl.T), np.sort(c))
    _, energies, weights = modes(2,1)
    print("two-face limits", np.exp(-energies), weights, weights[0]/weights.sum())
    for beta,inner,outer in ((4,12,22),(8,16,29),(16,21,40),(32,29,56),(64,40,78)):
        ev, var, spectral, tail, errors, residual = discrete_two_faces(beta,inner,outer)
        print(f"beta={beta:2d} cut={inner}/{outer} z={ev[1:]/ev[0]}, "
              f"beta^2 w={beta**2*spectral}, beta^2 var={beta**2*var:.8f}, "
              f"first share={spectral[0]/var:.8f}, "
              f"Dtail={tail:.1e}, B0/1/2 errors={np.array(errors)}, "
              f"eig residual={residual:.1e}")
        assert sum(spectral) / var > .94
    predicted = thermodynamic_filtered_weight(1) / (.75*(2*pi**2)**1.5)
    for size in (8,32,128,512):
        bound = square_constant(size,1)
        print(f"R={size:3d} scaled sup J={bound/(size+1)**5:.8g}, limit={predicted:.8g}")
    assert abs(bound/(size+1)**5/predicted-1) < .01
    asymptotic = 9/(32*pi)
    for n in (4,16,64):
        value = plane_scaled_difference(n)
        print(f"plane n={n:2d} n^5 D_n={value:.8f}, limit={asymptotic:.8f}")
        if n == 64:
            assert abs(value-asymptotic) < .004
    check_crossover()


if __name__ == "__main__":
    main()
