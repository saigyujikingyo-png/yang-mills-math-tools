"""Verify the one-step vacuum loss for the three Wilson magnetic time columns."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
Q = F
BETA = Q(2299188, 1000000)
SHIFT = Q(17, 16)
STAR = (Q(1, 256), Q(-11, 64), Q(1))
UNIT = 10 ** 40
FILES = {
    "rest-pair/final.npz": ("old", 96),
    "rest-pair/joint.npz": ("old", 32),
    "paired-prefix/source.npz": ("old", 32),
    "physical39-measure/frames.npz": ("new", 24),
    "physical39-measure/rank.npz": ("new", 48),
}
NAMES = ("m0", "m1", "m2", "b0", "b1", "b2", "b3", "W1", "W2", "WBB")


def dot(a, b):
    return sum((x*y for x, y in zip(a, b)), Q(0))


def root(x, upper=False):
    assert x >= 0
    return Q(isqrt(x.numerator * UNIT**2 // x.denominator) + bool(upper), UNIT)


def cross(a, b):
    return [a[(j+1)%3]*b[(j+2)%3] - a[(j+2)%3]*b[(j+1)%3] for j in range(3)]


def matrix(x):
    return [x[:3], x[3:6], x[4:7]]


def bilinear(left, m, right):
    return dot(left, [dot(row, right) for row in m])


def norm1(x):
    return sum(map(abs, x))


def tail(side, k):
    ell, r, z = (8, Q(".420"), Q(".898")) if side == 4 else (6, Q(".256"), Q(".797"))
    assert k >= ell
    return r ** (k // ell) * z ** (k % ell)


def mean_cov(rows):
    n = len(rows)
    mean = [sum(col, Q(0))/n for col in zip(*rows)]
    centered = [[v-m for v, m in zip(row, mean)] for row in rows]
    columns = list(zip(*centered))
    cov = [[dot(a,b)/(n*(n-1)) for b in columns] for a in columns]
    return mean, cov


def inverse_shear(m):
    # Eliminate off-diagonal first-order responses using the observed means.
    a, b, c = m
    det = a[0]*b[1]-a[1]*b[0]
    assert det > 0
    rounder = lambda v: Q(round(v*65536), 65536)
    ell0 = rounder((c[1]*b[0]-c[0]*b[1])/det)
    ell1 = rounder((c[0]*a[1]-c[1]*a[0])/det)
    r0 = rounder((a[1]*b[2]-a[2]*b[1])/det)
    r1 = rounder((a[2]*b[0]-a[0]*b[2])/det)
    left = [[1,0,0], [rounder(-b[0]/a[0]),1,0], [ell0,ell1,1]]
    # Columns of the right shear
    right = [[1,0,0], [rounder(-a[1]/a[0]),1,0], [r0,r1,1]]
    return left, right


def source(archives):
    import numpy as np
    output = {"archives": {}, "groups": {}}
    all_arrays = {}
    for name in FILES:
        path = archives / name
        output["archives"][name] = sha256(path.read_bytes()).hexdigest()
        with np.load(path, allow_pickle=False) as obj:
            all_arrays[name] = obj["frames"]
    for idx, side in enumerate((4,6)):
        additions = [[] for _ in range(24)]
        for name, (layout, weight) in FILES.items():
            raw = all_arrays[name]
            if raw.ndim == 3 and side == 4:
                continue
            raw = raw if raw.ndim == 3 else raw[idx]
            n, frames, _ = raw.shape
            assert n in (24,32,48) and frames*(2 if n == 48 else 1) == weight
            for i in range(24):
                group = raw[2*i:2*i+2] if n == 48 else raw[i:i+1]
                group = group.reshape(-1, raw.shape[-1])
                def col(k):
                    return sum(map(Q.from_float, group[:,k]), Q(0))/len(group)
                if layout == "old":
                    m = [col(45+3*j) for j in range(6)]
                    b = [col(46+3*j)-SHIFT*m[j] for j in range(6)]
                    bb = col(47)-2*SHIFT*col(46)+SHIFT**2*m[0]
                else:
                    m = list(map(col, (40,0,3,6,9,12)))
                    b = list(map(col, (41,1,4,7,10,13)))
                    bb = col(44)
                coords = [m[j]-m[j+2] for j in range(3)]
                coords += [b[j]-b[j+2] for j in range(4)]
                additions[i].append((weight, coords + [m[1],m[2],bb]))
        groups = []
        for terms in additions:
            weight = sum(w for w, _ in terms)
            row = [sum(w*coords[j] for w, coords in terms)/weight for j in range(len(NAMES))]
            groups.append(list(map(str,row)))
        output["groups"][str(side)] = groups
    return output


def certify(side, groups):
    mean, cov = mean_cov(groups)
    left, right = inverse_shear(matrix(mean))
    k = Q(5) if side == 4 else Q(37,10)
    err = Q(1,10**9) + 24*side**3*(tail(side,283)+tail(side,288))
    # Each primitive has an independent absolute numerical allowance.
    primitive = [2*err]*3+[2*(1+SHIFT)*err]*4+[err, err, (1+SHIFT)**2*err]
    basis = [[int(i==j) for j in range(len(NAMES))] for i in range(len(NAMES))]

    def band(row, radius):
        avg = dot(row, mean)
        se = root(bilinear(row,cov,row),upper=True)
        pad = dot(list(map(abs,row)),primitive)
        return avg - radius*se-pad, avg + radius*se+pad

    intervals = []
    for a in left:
        for b in right:
            weights = [bilinear(a,matrix(col),b) for col in basis]
            intervals.append(band(weights,k))
    lower_det = None
    cof = [[Q(0)]*3 for _ in range(3)]
    for vals in product(*intervals):
        rows = [vals[i:i+3] for i in (0,3,6)]
        det = dot(rows[0],cross(rows[1],rows[2]))
        lower_det = det if lower_det is None else min(lower_det,det)
        for i in range(3):
            cofactor_row = cross(rows[(i+1)%3],rows[(i+2)%3])
            for j in range(3):
                cof[i][j] = max(cof[i][j],abs(cofactor_row[j]))
    assert lower_det > 0
    w1, w2, wbb = [band(basis[j],6)[1] for j in (7,8,9)]
    star_row = [0,0,0,*STAR,0,0,0,0]
    star_interval = band(star_row,6)
    assert star_interval[1] < 0
    jm = Q(379,2)/BETA**2
    jr = Q(4)*((1+4/BETA)**6-1)
    jb = (root(jr,True)+SHIFT*root(jm,True))**2
    prices = [root(w,True) for w in (jm,jb,wbb)]
    left_costs = [dot(list(map(abs,a)),prices) for a in left]
    gains = [dot(left_costs,[cof[i][j] for i in range(3)])/lower_det for j in range(3)]
    # If z are the sheared coordinates, |z_j| <= gains[j]*sqrt(loss_1).
    # Bound target coefficient norm without assuming orthogonality of the sheared columns.
    k_coef2 = sum(dot([abs(b[i]) for b in right], gains)**2 for i in range(3))
    inv_terms = [root(w,True) for w in (jm,w1,w2)]
    k_inv = dot([dot(list(map(abs,b)),inv_terms) for b in right],gains)
    absolute = 1/(k_coef2*k_inv)
    relative = absolute / (3*w2)
    a, b, _ = STAR
    star_loss1 = star_interval[1]**2/jb
    star_m1 = a*a*jm+(b*b+2*a)*w1+w2
    star_abs = star_loss1*root(star_loss1/star_m1)
    star_rel = star_abs/(sum(STAR)**2*w2)
    return {"groups":len(groups),"radius":float(k),"native_pad":float(err),
            "transformed_det_lower":float(lower_det),"W1_upper":float(w1),
            "W2_upper":float(w2),"WBB_upper":float(wbb),
            "rectangle_M_star_interval":list(map(float,star_interval)),
            "J_M_upper":float(jm),"J_B_upper":float(jb),
            "all_absolute_lower":float(absolute),"all_relative_lower":float(relative),
            "star_absolute_lower":float(star_abs),"star_relative_lower":float(star_rel)}


def controls():
    a,b,_ = STAR
    p = lambda x: a+b*x+x*x
    t = Q(3,20)
    floor = min(p(t),p(t*t))
    assert t*t < -b/2 < t and floor == Q(349,640000)
    # One-atom reversible positive spin chains allow no single-layout conclusion
    # from a lower bound on mass and one inverse moment alone. Both star roots
    # are genuine interior nodes, and their squares lie below the smaller root.
    assert p(Q(1,40)) > 0 > p(Q(3,100)) and p(Q(7,50)) < 0 < p(t)
    assert t*t < Q(1,40)
    # At beta=2 a spin of rate in (1/40,.03) and a second spin of
    # rate 1-epsilon, epsilon<=.1, satisfy both stated Wilson moment bounds.
    assert 1-Q(3,100)**2 > Q(19,486*4)
    assert 40+Q(1,9)*2+Q(3,200) < Q(379,8)
    g = Q(19,486)
    r = Q(19,92097)
    lower = g*r**4*floor**2
    for n in range(1,100):
        x = Q(n,100)
        assert p(x)**2+p(x*x)**2 >= floor**2
        nodes = [x,x*x,x**3]
        rows = [[s**j for j in (1,2,3)] for s in nodes]
        assert abs(dot(rows[0],cross(rows[1],rows[2]))) == x**10*(1-x)**3*(1+x)
    return {"star_two_layout_beta_squared_lower_at_d1":float(lower),
            "star_polynomial_uniform_square_floor":str(floor**2)}


def beta_tail_upper(z, p, q):
    """Upper bound for I_z(p+1/2,q+1/2) when q=0 or q=1."""
    a, b = Q(2*p+1,2), Q(2*q+1,2)
    coeff = Q(1)
    terms = Q(0)
    for j in range(128):
        terms += coeff*z**j/(a+j)
        coeff *= (1-b+j)/(j+1)
    if q == 0:
        terms += z**128/((1-z)*(a+128))
    # For q=1 each omitted term is negative. Pi > 333/106.
    beta_lo = Q(333,106)*Q(factorial(2*p)*factorial(2*q),
                  4**(p+q)*factorial(p)*factorial(q)*factorial(p+q))
    return z**p*root(z,True)*terms/beta_lo


def risks():
    vals = [beta_tail_upper(Q(23)/(23+k*k),10,1) for k in (Q(5),Q(37,10))]
    scalar = beta_tail_upper(Q(23,59),11,0)
    total = sum(vals)+8*scalar+Q(3,100)
    assert total < Q(".04963")
    return {"four_cube_direction_upper":float(vals[0]), "six_cube_direction_upper":float(vals[1]),
            "one_scalar_two_sided_upper":float(scalar),"joint_working_risk_upper":float(total)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw",action="store_true",help="verify exact summaries against five Wilson frame archives")
    parser.add_argument("--write",action="store_true",help="rebuild both compact JSON artifacts from the original archives")
    args = parser.parse_args()
    if args.write:
        fixture = source(HERE.parent)
        (HERE/"inputs.json").write_text(json.dumps(fixture,indent=2)+"\n")
    else:
        fixture = json.loads((HERE/"inputs.json").read_text())
        if args.raw:
            assert fixture == source(HERE.parent)
    result = {key:certify(int(key),[list(map(Q,row)) for row in values])
              for key,values in fixture["groups"].items()}
    result["controls"] = controls()
    result["risks"] = risks()
    if args.write:
        (HERE/"report.json").write_text(json.dumps(result,indent=2)+"\n")
    else:
        assert result == json.loads((HERE/"report.json").read_text())
    print(json.dumps(result,indent=2))


if __name__ == "__main__":
    main()
