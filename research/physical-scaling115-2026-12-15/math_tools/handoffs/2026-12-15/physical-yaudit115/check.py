"""Independent finite checks for YA1–YA9. Uses only the standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import asinh, comb, cos, exp, factorial, fsum, hypot, pi, sin, sinh, sqrt, tan
from pathlib import Path
import re


counts = Counter()
worst = 0.0


def require(group, result):
    if not result:
        raise AssertionError(group)
    counts[group] += 1


def close(group, lhs, rhs, tol=2e-12):
    global worst
    error = abs(lhs - rhs) / max(1.0, abs(lhs), abs(rhs))
    worst = max(worst, error)
    if not error <= tol:
        raise AssertionError((group, lhs, rhs, error))
    counts[group] += 1


def beta_window():
    m = 8
    for k in [32, 43, 71]:
        n = m + k - 1
        mass = Q(factorial(m - 1) * factorial(k - 1), factorial(n))
        primitive = sum(Q((-1)**d * comb(m - 1, d), k + d) for d in range(m))
        require("window", mass == primitive)
        # F = mass * P(w)/(1+w)^n. Check the complete numerator of F'.
        coeff = [0] * m + [comb(n, j) for j in range(m, n+1)] + [0]
        for j in range(n + 1):
            v = (j+1)*coeff[j+1] + (j-n)*coeff[j]
            require("window", mass * v == (j == m-1))
        # At the infinity end the deficit has exactly order k.
        defect = [comb(n, j) - coeff[j] for j in range(n+1)]
        require("window", max(j for j, v in enumerate(defect) if v) == n-k)
        for r in [Q(1, 64), Q(1, 4), Q(1), Q(9), Q(124)]:
            alt = mass * sum(b*r**j for j,b in enumerate(coeff)) / (1+r)**n
            val = sum(Q((-1)**d * comb(m-1,d), k+d) *
                      (1 - (1+r)**(-k-d)) for d in range(m))
            require("window", alt == val and 0 < val < mass)
        for scale in [Q(1, 4), Q(1, 17)]:
            # Taylor coefficients of -(F_infty - F((1-lambda)/scale)).
            series = [-sum(Q((-1)**d * comb(m-1,d), k+d) * scale**(k+d)
                           * comb(k+d+j-1, j)/(1+scale)**(k+d+j)
                           for d in range(m)) for j in range(m+1)]
            q = [sum(series[j-i]*comb(m+i-1,i) for i in range(j+1))
                 for j in range(m)]
            for j in range(m+1):
                residual = series[j] - sum(q[j-i]*(-1)**i*comb(m,i)
                                           for i in range(j+1) if j-i < m)
                require("window", (residual == 0) == (j < m))
        theta = pi/(16*(m+k))
        for b, d in product([0.002, 0.1, 0.6, 2, 50], range(1, 17)):
            angle = -d*theta/8
            w = b*complex(cos(angle), sin(angle))
            # Evaluate with the binomial tail nearer the appropriate endpoint.
            if b <= 1:
                f = sum(coeff[j]*w**j for j in range(m,n+1))/(1+w)**n
            else:
                f = -sum(defect[j]*w**j for j in range(m))/(1+w)**n
            require("angle", f.imag < 0 and (w**(m-1)/(1+w)**(m+k)).real > 0)
    require("angle", sinh(pi*(1-tan(pi/100)))/sinh(pi) > 0.5)


def determinant():
    roots = [Q(1), Q(1), Q(3,4), Q(3,4), Q(1,4), Q(16,15), Q(1,64)]
    transformed = [v*v*(1-v)**2 for v in roots]
    common = 10**55 + Q(1, 7)
    p = [0]
    for k in range(1, 10):
        s = sum((-1)**j * comb(2*k,j) *
                (sum(v**(2*k+j) for v in roots) - common)
                for j in range(2*k+1))
        require("determinant", s == sum(v**k for v in transformed))
        p.append(s)
    newton = [Q(1)]
    for m in range(1, len(p)):
        newton.append(-sum(newton[m-j]*p[j] for j in range(1,m+1))/m)
        require("determinant", abs(newton[m]) <= p[1]**m/factorial(m))
    for z in [Q(-9),Q(-1),Q(1,2),Q(3),Q(16),Q(256,9)]:
        y = Q(1)
        for v in transformed:
            y *= 1 - z*v
        require("determinant", y == sum(v*z**j for j,v in enumerate(newton)))


def poisson():
    # Harmonic test u(z) = Im z^k on the unit disk.
    nodes = [(j+0.5)*pi/256 for j in range(256)]
    for h in [-0.5, -0.3, 0, 0.25, 0.5]:
        kernels = [(1-h*h)/(1-2*h*cos(z)+h*h)**2 for z in nodes]
        require("poisson", min(kernels) >= 4/27 and max(kernels) <= 16)
        for k in range(1, 15):
            integral = 2/len(nodes)*fsum(a*sin(z)*sin(k*z) for z,a in zip(nodes,kernels))
            close("poisson", integral, k*h**(k-1))


def counting():
    # Normalize the threshold to one. Test limits including both closed boundaries.
    for j in range(4):
        lo = Q(1, 2**(j+1))
        hi = Q(2)**(2-j)
        require("crossing", lo > 0 and hi <= 4 and lo <= hi)
    for i in range(1, 33):
        e = Q(1,i)
        C = 1/(16*e)
        for j in range(1, 65):
            E = 4*e*j/64
            require("crossing", 2*E*(1-C*E) >= Q(3,2)*E)
    require("crossing", Q(3,2)**3 / 2 > Q(1,2))
    # Negative control: E'_i = E_i/2 meets R2 at each step, violates Y29.
    E = Q(2)
    for _ in range(3):
        F = E/2
        require("reverse", E/2 <= F <= 2*E and F < Q(3,2)*E)
        E = F
    require("reverse", 2*E < 1)
    for k in range(1, 40):
        e0 = Q(1, 4)
        e = e0 / (2*16**k)
        change = Q(1)
        for j in range(k):
            change *= 1 - 2*e*16**j
        require("dyadic", change >= 1-e0/15 and e*16**k*change >= e0/64)
    require("heat", 2+2+4+8 == 16)
    for c in [Q(1, 8), Q(3,5), Q(31,32), Q(511,512)]:
        for j in range(129):
            p = Q(j,128)
            require("heat", p*p <= c*p + (1-c)*(p>c))
    for y in [1/64, 0.1, 1, 9, 52]:
        for t in [1, 2, 4]:
            require("heat", t*(exp(-t*y)-exp(-2*t*y)) >= t*t*y*exp(-2*t*y))


def shape_direction():
    grid = [Q(-3), Q(-1,2), Q(0), Q(2,3), Q(5)]
    for p,w in product([Q(0), Q(1,6), Q(2,5), Q(49,100)], grid):
        eta = (1-p)/2
        chi = (1-2*p)/(2*(1-p))
        C = 1+w*w
        a = (p*p+4*eta*eta*w*w)/(4*eta*C)
        require("direction", a == eta-chi/C and a >= 0)
        h = 2*a*C
        c = 1-eta
        require("direction", (c+h)**2 - w*w/C*(1+h)**2 - c*c ==
                p*p/(4*eta*eta*C))
        if a > 0:
            U, V = -2*(a-eta)*w/a, -p/a
            require("direction", U*U-4*(V-1)>0)
            require("direction", 2*eta+2*(a-eta)*w*(w+U)+a*(U*U+V*V)/2+p*V == 0)
        for s,t,L in product(grid, grid, [Q(6),Q(27,2),Q(250)]):
            x = (L-C/L)/2
            R = (L+C/L)/2
            def unit(z):
                return ((L**2-z*z)/(L**2+z*z), 2*L*z/(L**2+z*z))
            v1,v2 = unit(s)
            n1,n2 = unit(t)
            vp, np = v1*x+v2*w, n1*x+n2*w
            D = (1+v1*n1+(p+2*a)*v2*n2-(vp+np)/R +
                 2*a*(R-vp)*(R-np))
            U,V = s+t-2*w, 1+(s-w)*(t-w)
            inf = 2*eta+2*(a-eta)*w*(w+U)+a*(U*U+V*V)/2+p*V
            cross = V*(w*U+V-2)
            require("direction", (L*L+s*s)*(L*L+t*t)/(4*L*L)*D == inf+cross/(L*L+C))
            require("direction", D >= 0 and inf >= 0 and inf+cross/(2*C) >= 0)
            require("direction", (R-vp)*(R-np) >= (1-v1*n1-v2*n2)/2 >= -v2*n2)


def finite_comparison():
    # y=1, delta=1. Vary the second momentum as a real parameter.
    for p,q,w,alpha,beta,eps in product([0, 0.2, 0.49], [0.001,1,8], [-2,0,3],
                                     [0.0,0.8,2.0,5], [-1,0,1.3,3], [0.003,0.05,0.2]):
        eta=(1-p)/2
        chi=(1-2*p)/(2*(1-p))
        E=sqrt(q*q+w*w+1)
        vp=q*cos(alpha)+w*sin(alpha)
        np=q*cos(beta)+w*sin(beta)
        det=1-eps*cos(alpha-beta)
        d=2*asinh(eps/(2*sqrt(det)))
        f=hypot(eps*cos(alpha)*sin(beta),1-eps*sin(alpha)*sin(beta))
        g=det/f
        shift=eps*vp/det
        qs,ws=q+shift*cos(beta),w+shift*sin(beta)
        Es=np+shift+exp(-d)*(E-np)
        delta=Es**2-qs**2-ws**2
        if delta <= 1e-6 or Es <= 0:
            continue
        u=f*f*delta
        require("finite", u <= 1+1e-11)
        ratio=g*Es/E*f**p*u**eta*((1+w*w)/(u+w*w))**chi
        require("finite", ratio <= 1+1e-11)


def overshoot():
    # Section 4.4 with b=1 and L=4. Include both ends of the jump and plateau.
    for p in [0, 1/5, 2/5, 0.499]:
        eta = (1-p)/2
        chi = (1-2*p)/(2*(1-p))
        last_w = last_ratio = 0
        for i in range(1, 257):
            u = i/32
            factor = 0 if u < 1 else max(1, (4/u)**chi)
            w = u**eta * factor
            ratio = u**chi * factor
            require("overshoot", w >= last_w-1e-13 and ratio >= last_ratio-1e-13)
            require("overshoot", (w > u**eta) == (1 <= u < 4))
            last_w, last_ratio = w, ratio


def links():
    path = Path(__file__).with_name("README.md")
    doc = path.read_text(encoding="utf-8")
    for link in re.findall(r"\]\(([^)]+\.md)\)",doc):
        require("links", (path.parent/link).is_file())
    for j in range(1,10):
        require("links", doc.count("\\tag{YA"+str(j)+"}")==1)
    src = (path.parent.parent/"physical-shape115"/"README.md").read_text(encoding="utf-8")
    for j in range(1,33):
        require("links", "\\tag{Y"+str(j)+"}" in src)


if __name__ == "__main__":
    for check in [beta_window, determinant, poisson, counting,
                  shape_direction, finite_comparison, overshoot, links]:
        check()
    print("passed", sum(counts.values()), "max normalized residual", format(worst, ".4g"))
    print(dict(sorted(counts.items())))
