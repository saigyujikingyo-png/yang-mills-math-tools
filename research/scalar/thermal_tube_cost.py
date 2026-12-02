"""Four-dimensional strong-coupling bounds and Haar factors of the minimal tubes."""

from collections import Counter
from fractions import Fraction
from itertools import product

import numpy as np
from mpmath import iv

from .physical_spin_cutoff import magnetic_loop


def fundamental_integral(faces):
    # Integrating a shared fundamental link pairs opposite indices with factor 1/2.
    directed = Counter()
    vertices = set()
    for face in faces:
        vertices.update(face)
        directed.update(zip(face, face[1:]+face[:1]))
    assert all(n == 1 and directed[v, u] == 1 for (u, v), n in directed.items())
    edges = len(directed)//2
    return Fraction(2)**(len(vertices)-edges-len(faces))


def temporal_surface(steps, caps=False):
    period = steps+1 if caps else steps
    faces = []
    for t in range(steps):
        s = (t+1) % period
        for j in range(4):
            k = (j+1) % 4
            faces.append([(t, j), (t, k), (s, k), (s, j)])
    if caps:
        faces.extend([[(0, j) for j in reversed(range(4))],
                      [(steps, j) for j in range(4)]])
    return faces


def four_cycles(side):
    graph = {}
    for v in product(range(side), repeat=3):
        neighbors = []
        for axis, direction in product(range(3), (-1, 1)):
            p = list(v)
            p[axis] = (p[axis]+direction) % side
            neighbors.append(tuple(p))
        graph[v] = neighbors
    # Mark the least vertex and fix an orientation.
    return sum(1 for a in graph for b in graph[a] if b > a
               for c in graph[b] if c > a
               for d in graph[c] if d > b and a in graph[d])


def analytic_example():
    iv.dps = 70
    beta = iv.mpf(".001")
    q = 128*iv.exp(1)*(iv.exp(beta)-1)
    sites, period, width, rollback = 8**3, 16, 1, 2
    m = period-2*width
    s = m-rollback
    theta = s*sites*q**(4*s)/2
    # h_2(x) <= x(1-log x).
    total = iv.exp(theta)*theta*(iv.mpf(m)/rollback+3-iv.log(theta))/2
    assert q < iv.mpf(".349") and -4*iv.log(q) > iv.mpf("4.21")
    assert theta < iv.mpf("3.2e-19") and total < iv.mpf("8.4e-18")
    print("4D SU2 8^3 x 16, beta=.001: inverse-step gap > 4.21, "
          "short S2 < 3.2e-19, cumulative wall H2 < 8.4e-18")


def one_ring_covariance(beta):
    t = magnetic_loop(beta, 14)
    _, vec = np.linalg.eigh(t)
    omega = vec[:, -1]
    phi = (np.eye(len(omega), k=-1)+np.eye(len(omega), k=1))/2
    value = phi @ omega
    centered = value - omega*np.dot(omega, value)
    variance = np.dot(centered, centered)
    covariance = centered @ t @ centered
    print(f"One magnetic plaquette, beta={beta:g}: C(1)/(beta^4/1024)="
          f"{covariance/(beta**4/1024):.8f}, variance={variance:.8f}")
    return covariance/(beta**4/1024)


if __name__ == "__main__":
    assert four_cycles(5) == 3*5**3
    assert four_cycles(4) == 3*(4**3+4**2)
    assert fundamental_integral(temporal_surface(1, caps=True)) == Fraction(1, 1024)
    for length in (3, 4, 8):
        assert fundamental_integral(temporal_surface(length)) == Fraction(1, 4)**(4*length)
    analytic_example()
    ratios = [one_ring_covariance(beta) for beta in (.2, .1, .05, .025)]
    assert abs(ratios[-1]-1) < .001
    assert abs(ratios[-1]-1) < abs(ratios[0]-1)
