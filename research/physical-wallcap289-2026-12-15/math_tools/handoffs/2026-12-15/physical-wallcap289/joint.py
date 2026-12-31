"""Independent finite tests for AJ1–4, IP4–9 and the SKT cautions. No field sampling."""
from fractions import Fraction
from itertools import product
import math
import numpy as np

rng = np.random.default_rng(289073)

def budgets():
    # In these rescaled units E = t^3/ell and m = n^2 E.
    count = 0
    worst = 0.
    for b in (96, 120, 155, 180, 195, 200):
        for ratio in (.97, .71, .45, .2):
            L = 2.**(b/ratio)
            beta = 2.**b
            ell = 1+math.log(beta)
            rho = beta/L
            # Use the stable equivalent sqrt(L)*(ell/beta)^(.25).
            nmax = math.sqrt(L)*(ell/beta)**.25
            R = 2.**math.floor(math.log2(math.sqrt(beta/ell)))
            for M in (1, 2, 5, 17, 73, 177):
                t = np.exp(rng.uniform(-20, 0, M))
                t *= .024/t.sum()
                n = nmax*np.exp(rng.uniform(-9, 0, M))
                E = t**3/ell
                D = np.exp2(np.floor(np.log2(np.minimum(np.minimum(
                    R, math.sqrt(L)/n), n*np.sqrt(t)))))
                assert np.all((n*D/math.sqrt(L))**2 <= 1+1.e-13)
                assert np.all(D/n <= np.sqrt(t)*(1.+1.e-13))
                relative = (rho*n)*n*E/(D*D*t*t)
                worst = max(worst, float(relative.max()))
                assert worst < 4.00001
                assert t.sum()**3 <= M*M*ell*E.sum()+1.e-15
                small = D < 65536
                assert np.all(((rho*n)*n*E)[small] <= (65536*t[small])**2)
                # Actual Hölder exponents in the error of AJ4.
                W = np.exp(rng.uniform(-12, 8, M))
                for x in (.75, .5):
                    assert np.sum(t**x*W**(1-x)) <= (1+1.e-13)*t.sum()**x*W.sum()**(1-x)
                assert (t**1.5).sum() <= t.sum()**1.5*(1.+1.e-13)
                count += M
    return count, worst


def quat(a, b):
    w, x, y, z = a
    t, p, q, r = b
    return np.array([w*t-x*p-y*q-z*r, w*p+x*t+y*r-z*q,
                     w*q-x*r+y*t+z*p, w*r+x*q-y*p+z*t])


def joint_slot():
    grid = np.arange(80)*2*math.pi/80
    x, y = np.meshgrid(grid, grid)
    mx = bad_inverse = bad_order = missing_jac = 0.
    total = 0
    def weight(a, x, y):
        return np.exp((.48+a[0]) * np.cos(x) + (.3+a[1])*np.sin(y)
                      + .39*np.cos(x-y+a[2]) + .42*a[3])
    def good(x, y):
        # A number in [0,1] is a randomized universal event.
        return .5+.19*np.sin(x)+.15*np.cos(y)+.08*np.sin(x-y)
    for alpha, beta in ((.043,.051), (.11,.12), (.19,.2)):
        # B_-^{-1} is different from B_+; the second coordinate is a shear.
        def B(z, x, y):
            return x+z*alpha, y+z*alpha*np.sin(x)
        def Binv(z, x, y):
            r = x-z*alpha
            return r, y-z*alpha*np.sin(r)
        def H(z, x, y):
            return x+z*beta*np.sin(y), y+z*beta*np.cos(x)
        def jac(z, x, y):
            return 1+(z*beta)**2*np.cos(y)*np.sin(x)
        def Hinv(z, x, y):
            a, b = x.copy(), y.copy()
            for _ in range(32):
                a, b = x-z*beta*np.sin(b), y-z*beta*np.cos(a)
            return a, b
        b = lambda z: np.array([math.cos(z*alpha), math.sin(z*alpha),0.,0.])
        h = lambda z: np.array([math.cos(z*beta), 0.,math.sin(z*beta),0.])
        for _ in range(11):
            am = rng.normal(size=4)
            am /= np.linalg.norm(am)
            a1 = quat(h(1), am)
            a = quat(b(1), a1)
            x1, y1 = Hinv(-1, x, y)
            r, s = Binv(-1, x1, y1)
            xr, yr = H(-1, *B(-1, r, s))
            assert max(np.abs(xr-x).max(), np.abs(yr-y).max()) < 1.e-13
            wm = weight(am,x,y)
            j = jac(-1,x1,y1)
            F = good(r,s)*weight(a,r,s)/(wm*j)
            ref = (weight(a,x,y)*good(x,y)).mean()
            mx = max(mx, abs((wm*F).mean()-ref))
            missing_jac = max(missing_jac, abs((wm*F*j).mean()-ref))
            xr, yr = B(1,x1,y1)
            wrong_word = weight(a,xr,yr)*good(xr,yr)/(wm*j)
            # Both shear maps preserve Haar. The first moment cannot tell them apart.
            assert abs((wm*wrong_word).mean()-ref)<1.e-12
            bad_inverse = max(bad_inverse,abs((wm*(wrong_word**2-F**2)).mean()))
            wrong = quat(h(1), quat(b(1), am))
            bad_order = max(bad_order, abs((weight(wrong,x,y)*good(x,y)).mean()-ref))
            # IP7 is an exact identity if the common event is kept twice.
            ri, si = Binv(-1,x,y)
            w, w1 = weight(a,ri,si), weight(a1,x,y)
            wh = weight(am,*H(-1,x,y))
            jj = jac(-1,x,y)
            ip7 = (good(ri,si)**2*w**2/(wh*jj)).mean()
            mx = max(mx, abs((wm*F**2).mean()-ip7))
            f4, f2 = (w**4/w1**3).mean(), (w1**3/(wh*jj)**2).mean()
            assert ip7**2 <= f4*f2+1.e-13
            ap, hp = quat(b(4),a1), quat(h(3),am)
            assert np.max(abs(ap-quat(b(3),a)))<1.e-13
            assert np.max(abs(hp-quat(h(2),a1)))<1.e-13
            mx = max(mx, abs(weight(ap,*B(3,x,y)).mean()-weight(ap,x,y).mean()),
                     abs((weight(hp,*H(2,x,y))*jac(2,x,y)).mean()-weight(hp,x,y).mean()))
            total += 1
    assert mx<1.e-11 and min(bad_inverse,bad_order,missing_jac)>1.e-5
    return total, mx, bad_inverse, bad_order, missing_jac


def probes():
    H = np.array([[1, 1, 1, 1], [1,-1, 1,-1],
                  [1, 1,-1,-1], [1,-1,-1, 1]])/2
    z = np.eye(4)[[1,0,3,2]]
    assert (H != 0).all() and np.array_equal(H @ H.T, np.eye(4))
    assert np.all(((np.eye(4)+z)[:2,2:]) == 0)
    vals = []
    for k in (256,4096,65536):
        p = k**(-1.5)
        v = math.log1p(-2*p)
        off = -p*math.expm1((k-1)*v)/(1+math.exp(k*v))
        closed = off*((1-p)/p)**2+(1-off)*(p/(1-p))**2
        opened = (1-p)**2/p+p**2/(1-p)
        assert .8<closed/k<1.1 and opened/closed > .8*math.sqrt(k)
        vals.append((k, round(closed/k,5),round(opened/k,5)))
    def weight(a,w,r):
        return (1+Fraction(w*r,2))*(1+Fraction(a*w,4))*(1-Fraction(a*r,2))
    f = {(a,w): sum(weight(a,w,r) for r in (-1,1))
         for a,w in product((-1,1),repeat=2)}
    assert len(set(f.values())) == 1
    cond = [weight(a,1,1)/(weight(a,1,1)+weight(a,-1,1)) for a in (-1,1)]
    assert cond[0]!=cond[1]
    return vals, [str(v) for v in cond]

if __name__ == "__main__":
    print("seed 289073")
    print("AJ2–4 count and max cost ratio", budgets())
    print("IP4–9 checks, max residual, wrong B inverse, wrong order, omitted j",joint_slot())
    print("SKT probes, closed/k and opened/k, hidden law",probes())
