"""Two directions of the periodic/Dirichlet comparison, and finite Zeno tests."""
from math import pi, exp, expm1, sqrt
import numpy as np


def two_sides():
    n_max = 2**18
    n = np.arange(1,n_max,2,dtype=float)
    k = np.arange(1,n_max+1,dtype=float)
    weights = 8/(pi*n)**2
    cosine = 16/(pi*(4*k*k-1))**2
    assert 0 < 1-sum(weights) < 1/n_max
    assert 0 < 1-float(np.sum(4*k*k*cosine)) < 1/n_max
    costs = []
    for i in range(3,12):
        h = 4.0**(-i)
        # Positive omitted tail < 8/(pi^2*(n_max-1)).
        penalty = float(np.sum(weights*(-np.expm1(-n*n*h))))
        assert .70*sqrt(h) < penalty < penalty+1/(n_max-1) < .74*sqrt(h)
        # The cosine sum is subtracted. Its omitted tail is < 1/k_max^3.
        hole = -expm1(-h)+float(np.sum(cosine*np.expm1(-4*k*k*h)))
        assert 0 < hole-1/n_max**3 <= hole < 2*h**1.5
        costs.append((penalty/h,hole/h))
    assert all(b[0]>1.98*a[0] and b[1]<.54*a[1] for a,b in zip(costs,costs[1:]))
    print("LNC11–13",len(costs),"windows, n_max",n_max,"last slopes",*(round(x,8) for x in costs[-1]))


def heat(H,h):
    a,s = np.linalg.eigh(H)
    return (s*np.exp(-a*h))@s.T


def finite():
    count = 0
    for n in range(5,13):
        eye = np.eye(n)
        U = np.roll(eye,1,axis=0)
        H = (2*eye-U-U.T)*n/7
        for deficit in [1,2]:
            P = eye[:,deficit:]
            E = P@P.T
            for h in [.06,.3,1.,2.]:
                R = P@heat(P.T@H@P,h)@P.T
                C = heat(H,4-h)
                prev = float("inf")
                for m in [1,2,4,8,16,32,64,128]:
                    z = np.linalg.matrix_power(E@heat(H,h/m)@E,m)
                    assert np.min(z-R)>-1e-10
                    t = np.sum(z*C.T)
                    assert np.sum(R*C.T)-1e-10 < t < prev+1e-10
                    prev = t
                    count += 1
                a = H[deficit:,deficit:]
                R1 = P@heat(a,.55)@P.T
                R2 = P@heat(a,1.2)@P.T
                D = R1@(heat(H,h)-R)@R2
                assert np.min(D)>-1e-10
    print("LNR7 nested meshes",count)


if __name__ == "__main__":
    two_sides()
    finite()
