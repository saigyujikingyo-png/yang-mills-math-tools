"""Uniform influence bounds after exact temporal-link integration in 4D Wilson SU(2)."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import ceil, comb, log

from columns.certificate import exp_upper, upper


SCALE = Q(5,4)
ORIGIN = (0, 0, 0)
UNIT = ((1,0,0), (0,1,0), (0,0,1))
REFERENCE_EDGE = (ORIGIN, UNIT[0])


def step(x, axis, sign):
    coords = list(x)
    coords[axis] += sign
    return tuple(coords)


def edge(x, y):
    return tuple(sorted((x,y)))


def rooted_cycles(length):
    """Enumerate unoriented simple cubic-lattice cycles through the origin."""
    cycles = set()
    def extend(walk):
        x = walk[-1]
        left = length + 1 - len(walk)
        if sum(abs(t) for t in x) > left:
            return
        for axis, sign in product(range(3), (-1,1)):
            y = step(x,axis,sign)
            if left == 1:
                if y == ORIGIN:
                    cycles.add(frozenset(edge(a,b) for a,b in zip(walk,walk[1:]+[ORIGIN])))
            elif y not in walk:
                extend(walk+[y])
    extend([ORIGIN])
    return cycles


@lru_cache(None)
def local_counts():
    squares = rooted_cycles(4)
    hexagons = rooted_cycles(6)
    # One common vertex of a pair can lie one edge from the origin. Generate
    # every square near every constituent square through the origin.
    near = set()
    for p in squares:
        for v in {x for link in p for x in link}:
            for q in squares:
                near.add(frozenset(edge(tuple(a+b for a,b in zip(x,v)),
                                        tuple(a+b for a,b in zip(y,v))) for x,y in q))
    pairs = {p | q for p in squares for q in near if len(p & q) == 1}
    return tuple((len(family), sum(REFERENCE_EDGE in graph for graph in family))
                 for family in (squares,hexagons,pairs))


def squared_dimensions(z):
    """Sum of (n+1)^2 z^n, n>=1."""
    return (1+z)/(1-z)**3-1


def dimensions(z):
    return 1/(1-z)**2-1


def local_activities(beta):
    b = beta/4
    if not 0 <= b < 1:
        raise ValueError("The elementary character majorant requires 0 <= beta < 4.")
    theta = 12*b**8 + (dimensions(b**3)**2 - 4*b**6)*dimensions(b)
    return squared_dimensions(b**4), squared_dimensions(b**6), theta


@lru_cache(None)
def tree_references():
    # y=z(1+y)^5. A positive value y<=1/4 selects the small branch.
    counts = [1]+[6*comb(5*n+5,n-1)//n for n in range(1,8)]
    out = []
    for u in map(Q, ("1/128","1/64","1/32","1/16","1/10","1/8","1/6","1/5","1/4")):
        z = u/(1+u)**5
        tail = (1+u)**6 - sum(count*z**n for n,count in enumerate(counts))
        out.append((z,tail))
    return out


def tree_tail(z):
    """Sum of rooted supports of size >=8 bounded on the six-regular covering tree."""
    choices = [tail*(z/ref)**8 for ref,tail in tree_references() if z <= ref]
    return min(choices) if choices else None


def interface_row(beta):
    """Return upper bounds on the row, its non-square part, and the KP parameter."""
    beta = Q(beta)
    if beta < 0:
        raise ValueError("Use nonnegative temporal Wilson coupling.")
    if beta == 0:
        return Q(0), Q(0), Q(0)
    t4, t6, t7 = local_activities(beta)
    q = exp_upper(beta)-1
    for i in range(62,-1,-1):
        alpha = Q(1,2**i)
        w = SCALE*exp_upper(alpha)
        tail = tree_tail(q*w)
        if tail is None:
            continue
        activities = (t4*w**4, t6*w**6, t7*w**7)
        counts = local_counts()
        pinned = tail + sum(nv*val for (nv,_),val in zip(counts,activities))
        if pinned > alpha:
            continue
        square_extras = counts[0][1]*t4*SCALE**4*(exp_upper(4*alpha)-1)
        higher = tail + sum(ne*val for (_,ne),val in zip(counts[1:],activities[1:]))
        remainder = 6*(square_extras+higher)/SCALE**6
        full = 4*counts[0][1]*t4 + remainder
        return upper(full), upper(remainder), alpha
    raise ValueError("No convergent polymer witness with these parameters.")


def time_contraction(beta_t, beta_s):
    """One-step factor and covariance prefactor for bounded functions on time slices."""
    beta_s = Q(beta_s)
    if beta_s < 0:
        raise ValueError("Use nonnegative spatial Wilson coupling.")
    row, rest, alpha = interface_row(beta_t)
    slack = 1-12*beta_s
    if slack <= 0 or 8*row > slack:
        raise ValueError("The weighted Dobrushin row does not certify this pair.")
    factor = 4*row/slack
    return factor, 1/slack, row, rest, alpha


if __name__ == "__main__":
    print("rooted_at_vertex_and_edge",local_counts())
    for value in ("1/200", "1/100", "1/50", "1/32", "1/25", "1/20", "1/16"):
        beta = Q(value)
        try:
            factor, prefactor, row, rest, alpha = time_contraction(beta,beta)
        except ValueError as exc:
            print(value,str(exc))
            continue
        print(value, "q_upper_x1e12", ceil(factor*10**12), "rate_approx", -log(float(factor)),
              "B_upper_x1e12", ceil(row*10**12), "KP", alpha)
