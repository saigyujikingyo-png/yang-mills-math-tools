"""Local derivatives of the vacuum-normalized Wilson time-step at zero spatial coupling."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product


def spatial_faces(length):
    if length < 4:
        raise ValueError("Use a cubic torus of side at least four.")
    faces = []
    for x in product(range(length), repeat=3):
        for i, j in combinations(range(3), 2):
            xi, xj = list(x), list(x)
            xi[i] = (xi[i]+1) % length
            xj[j] = (xj[j]+1) % length
            faces.append({(x,i):1, (tuple(xi),j):1, (tuple(xj),i):-1, (x,j):-1})
    return faces


def outer_word(p, q, common):
    """Oriented boundary on a commuting background; signs cancel on the common link."""
    out = p.copy()
    relative = p[common]*q[common]
    for edge, sign in q.items():
        out[edge] = out.get(edge,0) - relative*sign
    return {edge:sign for edge,sign in out.items() if sign}


def one_link_witness(length, cosine=Q(3,5), sine=Q(4,5)):
    """Large-beta_t derivatives for a genuine cubic plaquette near one nonidentity link."""
    cosine, sine = Q(cosine), Q(sine)
    if cosine**2+sine**2 != 1:
        raise ValueError("Use rational coordinates on the unit circle.")
    faces = spatial_faces(length)
    base = faces[0]  # xy face at the origin
    changed = ((0,0,0),0)
    by_edge = defaultdict(list)
    for k, face in enumerate(faces):
        for edge in face:
            by_edge[edge].append(k)

    def trace_and_direction(word):
        sign = word.get(changed,0)
        value = cosine if sign else Q(1)
        # Gradient dot product with the probe on this Abelian background.
        shared = sum(coeff*word.get(edge,0) for edge,coeff in base.items())
        derivative = sign*sine**2*shared
        return value, derivative

    # U1=V/6 after extracting the continuum coefficient. U2 is the
    # second log derivative of the normalized endpoint weight, divided by beta_t^2.
    table = [trace_and_direction(p) for p in faces]
    first = sum(d for _,d in table)/6
    second = -sum(2*v*d for v,d in table)/144
    for common, incident in by_edge.items():
        for i, j in combinations(incident, 2):
            vi, di = table[i]
            vj, dj = table[j]
            if not any(e in base for e in faces[i]) and not any(e in base for e in faces[j]):
                continue
            _, outline = trace_and_direction(outer_word(faces[i],faces[j],common))
            zero_spin = outline/4
            product_derivative = vi*dj+vj*di
            # Ordered pairs appear in the variance of V.
            second += 2*(zero_spin/108 - (product_derivative-zero_spin)/468)
    return first, second


def log_weight_channels(A, B):
    """Spectral factors of the centered second log endpoint weight, for finite beta_t."""
    a = A**4
    def factor(nu):
        return (nu-a*a)/((1-a)**2*(1-nu))
    return factor(B**4), factor(A**6), factor(A**6*B)


if __name__ == "__main__":
    for x,y in ((Q(3,5),Q(4,5)),(Q(0),Q(1)),(Q(5,13),Q(12,13))):
        f, s = one_link_witness(4,x,y)
        print("cosine",x,"lim first derivative",f,"lim second derivative / beta_t",s)
