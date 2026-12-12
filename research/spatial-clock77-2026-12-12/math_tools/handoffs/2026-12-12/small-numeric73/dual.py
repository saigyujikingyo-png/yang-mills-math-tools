"""Galerkin proposals for the linear projection error. Only exact residuals are used."""
from moments import ROOT, F, Z, inner, apply_h, tensor
from signed import operator, SCALE
from trials import factor, solve, image, gram, basis
import sys


SHIFT = F("6.01449916")


def combination(*terms):
    out = {}
    for a,w in terms:
        for k,b in w.items():
            out[k] = out.get(k,0)+a*b
    return {k:b for k,b in out.items() if b}


def propose(w, cut, op=operator, spin=2, shift=SHIFT):
    tags = basis(cut,spin)
    dot = [sum(a*gram(t,k) for k,a in w.items()) for t in tags]
    norm = inner(w,w)
    u = op(w)
    mean = F(inner(w,u),SCALE*norm)
    target = [sum(a*gram(t,k) for k,a in u.items()) for t in tags]
    D = 10**110
    m = (D*Z*shift.numerator)//shift.denominator
    r = (D*Z*mean.numerator)//mean.denominator
    rhs = [D*Z*b//SCALE-r*a for a,b in zip(dot,target)]
    matrix = []
    for i,t in enumerate(tags):
        h = image(t,7,4)
        matrix.append([D*sum(c*gram(x,u) for x,c in h.items())-m*gram(t,u)
                       +D*Z*dot[i]*dot[k]//norm for k,u in enumerate(tags[:i+1])])
    factor(matrix,D)
    sol = solve(matrix,rhs,D)
    return dict(zip(tags,(x//D for x in sol)))


def load(cut, spin=2, name="dual.txt"):
    tags = basis(cut,spin)
    values = list(map(int,(ROOT/name).read_text().splitlines()))
    assert len(values) == len(tags)
    return dict(zip(tags,values))


def evaluate(w,j,norm,kw,mean,u,shift=SHIFT):
    # residual (K-mean)w - (h-shift)u, cleared denominators
    L = SCALE*Z*mean.denominator*shift.denominator
    r = combination((L//SCALE,kw),(-mean.numerator*(L//mean.denominator),w),
                    (-L//Z,apply_h(u,7,4)),
                    (shift.numerator*(L//shift.denominator),u))
    eps2 = F(inner(r,r),norm*L**2)
    c = F(inner(j,u),Z*norm)-shift*F(inner(w,u),norm)
    return eps2,c,F(inner(u,u),norm)


if __name__ == "__main__":
    D = int(sys.argv[1]) if len(sys.argv)>1 else 32
    import isotropic
    import quartic
    name = sys.argv[2] if len(sys.argv)>2 else "signed"
    assert name in ("ground","isotropic","signed","quartic")
    spin = 0 if name=="ground" else 2
    w = tensor() if spin else isotropic.ground()
    op = {"signed":operator,"quartic":quartic.operator}.get(name,isotropic.operator)
    shift = SHIFT if spin else F("4.116719735")
    u = propose(w,D,op,spin,shift)
    print(*u.values(),sep="\n",flush=True)
    norm = inner(w,w)
    kw = op(w)
    mean = F(inner(w,kw),SCALE*norm)
    e,c,t = evaluate(w,apply_h(w,7,4),norm,kw,mean,u,shift)
    print("eps,c,norm",float(e)**.5,float(c),float(t)**.5,file=sys.stderr)
