"""Derivative energies of the two components of one SU(2) tensor trial."""
from fractions import Fraction as F
from pathlib import Path
import sys
from sphere import kernels, DEN


ROOT = Path(__file__).resolve().parent
PRIOR = ROOT.parent / "small-numeric72"
sys.dont_write_bytecode = True
sys.path.insert(0,str(PRIOR))
from trials import apply_h, basis, inner, moment

Z = 8*7**2*4


def tensor():
    lines = (PRIOR/"vectors.txt").read_text().splitlines()
    values = list(map(int,lines[lines.index("tensor")+1:]))
    tags = basis(48,2)
    assert len(values) == len(tags) == 972
    return dict(zip(tags,values))


def components(w):
    out = [{} for _ in range(8)]
    def insert(p, i, j, k, a):
        if a:
            assert min(i,j,k) >= 0
            out[p][i,j,k] = out[p].get((i,j,k),0)+a
    for (i,j,k,m),v in w.items():
        h = m-1
        insert(h,i,j,k,4*(j+k+h)*v)
        insert(2+h,i,j,k,-v)
        insert(2+h,i-1,j,k,4*i*v)
        insert(4+h,i,j-1,k,-4*j*v)
        insert(6+h,i,j,k,2*v if not h else -2*v)
    return out


def mul(P,Q):
    out = {}
    for (i,j,k),x in P.items():
        for (a,b,c),y in Q.items():
            key = i+a,j+b,k+c
            out[key] = out.get(key,0)+x*y
    return out


def weighted(P,W):
    return sum(v*sum(u*moment(i+a,j+b,k+c) for (a,b,c),u in W.items())
               for (i,j,k),v in P.items())


def derivatives(w,norm):
    polys = components(w)
    diagonal = offdiagonal = 0
    for (i,j),(d,o) in kernels().items():
        product = mul(polys[i],polys[j])
        factor = 1 if i==j else 2
        diagonal += factor*weighted(product,d)
        offdiagonal += factor*weighted(product,o)
    return F(45*diagonal,8*DEN*norm),F(45*offdiagonal,12*DEN*norm)


def residual(w, shift=F("6.01449916")):
    h = apply_h(w,7,4)
    norm = inner(w,w)
    mu = F(inner(w,h),Z*norm)
    var = F(inner(h,h),Z**2*norm)-mu*mu
    # Common rational shift is sufficient for the weighted residual.
    m = shift.numerator
    n = shift.denominator
    v = {k:n*h.get(k,0)-Z*m*w.get(k,0) for k in set(h)|set(w)}
    rv = {(i+1,j,k,a):x for (i,j,k,a),x in v.items()}
    res2 = F(2*inner(v,rv),7*(Z*n)**2*norm)
    return norm,mu,var,res2


if __name__ == "__main__":
    w = tensor()
    n,m,v,r = residual(w)
    d,t = derivatives(w,n)
    print(float(m),float(v),float(r),"weighted residual",float(r)**0.5)
    print("D_E, D_T, signed A_E-A_T",float(d),float(t),float((t-d)/2))
