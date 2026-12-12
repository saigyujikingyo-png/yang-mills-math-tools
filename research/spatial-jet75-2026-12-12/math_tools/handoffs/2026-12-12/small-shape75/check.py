"""Finite jet, directional and representation checks."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
import numpy as np
from fractions import Fraction as F
from math import factorial


SOURCE = {
    "YM/Lattice/Scale.lean":
        "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1",
    "YM/Wilson/Law.lean":
        "8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c",
    "YM/Gauge/MatrixGroup.lean":
        "6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8",
}
ROOT = Path(__file__).resolve().parent


def check_text(standalone):
    numbers = []
    targets = set()
    for name in sorted(ROOT.glob("*.md")):
        text = name.read_text()
        numbers += [int(s) for s in re.findall(r"\\tag\{([0-9]+)\}", text)]
        for lhs, rhs in ((r"\(", r"\)"), (r"\[", r"\]"), ("{", "}"),
                         (r"\begin{split}", r"\end{split}")):
            assert text.count(lhs) == text.count(rhs), (name, lhs, rhs)
        for ref in re.findall(r"\[[^\]\n]+\]\(([^()\n]+)\)", text):
            if ref.startswith(("https://", "http://")):
                continue
            if standalone and ref.startswith("../"):
                continue
            target = ROOT / ref.split("#")[0]
            assert target.is_file(), (name, target)
            targets.add(target)
    assert sorted(numbers) == list(range(1183, 1222)), sorted(numbers)
    print("equations", len(numbers), "local links", len(targets))


def parity():
    for n in range(2,151):
        M = 4*n//3
        for r in range(1,n+1):
            N = 3*(n-1)+r
            assert min(6*M,12*(n-1)) >= 2*N+2
            assert np.sign(N-(3*n+1))==np.sign(r-4)
    for A in range(12):
        for b in range(12):
            if A+b>=2:
                assert 2*A+3*b-3-(b+1)==2*(A+b-2)
            if A+b>=3:
                assert 2*A+3*b-6-b==2*(A+b-3)
    print("jet order comparisons through n=150")


def wick():
    # Joint integration, including a correlated shift and a fresh second seam.
    nodes,weights = np.polynomial.hermite_e.hermegauss(19)
    weights /= np.sqrt(2*np.pi)
    x,y,z = np.meshgrid(nodes,nodes,nodes,indexing="ij")
    wt = np.einsum("i,j,k->ijk",weights,weights,weights,dtype=np.longdouble)
    v = .625
    rho = .75
    shift = rho*x+np.sqrt(1-rho**2)*z
    w = np.sqrt(v)*(x+1j*y)
    for r in range(1,6):
        # Phi=|y|^2 Re(y1+i y2)^(2r), first harmonic contraction 4r+2.
        order = 2*r
        phi = np.abs(w)**2*(w**order).real
        expected = v*(rho*np.sqrt(v))**order*(4*r+2)
        for k in range(order+1):
            val = np.sum(wt*phi*shift**k)/factorial(k)
            assert abs(val-(expected if k==order else 0))<5.e-8,(r,k,val)
            if k<order:
                # The fresh shift is independent of the insertion.
                mixed = np.sum(wt*phi*x**k*z**(order-k))/factorial(order)
                assert abs(mixed)<2.e-10,(r,k,mixed)
        electric = (1j**order)*np.sum(wt*phi*shift**order)/factorial(order)
        assert abs(electric-(-1)**r*expected)<2.e-9
        # Magnetic shift by +a e1. Read [a^(2r)] from binomial coefficients.
        term = np.abs(w)**2 + 2*w.real*order*w.real
        term += order*(order-1)/2*(w**2).real
        assert abs(np.sum(wt*term)-v*(4*r+2))<1.e-11
        # A saturated Lie bracket of two colour slots in three dimensions.
        angular = (1j*order*w**order).real
        val = np.sum(wt*angular*(x+.4*y)**(order-2))/factorial(order-2)
        assert abs(val)<5.e-11,(r,val)
    print("joint Gaussian coefficients and electric signs through 2r=10")


def direction():
    for D in range(6,137,2):
        # Direct Laplacian of (D+1)f-3f_5/2 after clearing denominators.
        t = np.polynomial.Polynomial([0,1])
        raw = (D+1)*(D+(D-5)*t)*(1+t)-5*(D+(D-7)*t)
        assert np.array_equal(raw.coef,[D*(D-4),2*D*D-8*D+30,(D+1)*(D-5)])
    r = np.geomspace(1.e-6,1.e6,1201)
    f = (1+r**2)**(-1.5)
    chi = (1-2*r**2)/(1+r**2)**2.5
    assert np.all(1-chi<=2*r)
    assert np.all((2*f+chi)*r**4<=48/5**2.5+1.e-10)
    print("directional oscillator and virial coefficients")


def rectangle():
    nodes,weights = np.polynomial.legendre.leggauss(32)
    t,s = np.meshgrid((nodes+1)/2,(nodes+1)/2,indexing="ij")
    w = np.outer(weights,weights)/4
    for shape in [(4,4,4),(4,5,19),(9,7,12),(21,4,13),(5,6,111)]:
        p = np.stack(np.meshgrid(*[2*np.pi*np.arange(L)/L for L in shape],
                                 indexing="ij"),axis=-1).reshape(-1,3)[1:]
        a = 4*np.sin(p/2)**2
        S = a.sum(axis=1)
        m = np.sum(a/np.sqrt(S*(S+4))[:,None],axis=0)/np.prod(shape)
        c = 1-m.sum()
        delta = c-m
        e,u = c+m,m.sum()-m
        assert min(delta)>0 and np.allclose(e+u,1)
        assert np.array_equal(np.argsort(m),np.argsort(shape)) or len(set(shape))==1
        for r in range(1,25):
            d = np.roll(e**r,1)+np.roll(e**r,-1)-u**r
            lam = d.sum()/2-d
            assert np.min(d)>2.**(-r) and np.min(lam)>0
            for k in range(3):
                x,y = delta[(k+1)%3],delta[(k+2)%3]
                loss = r*(r-1)*x*y*np.sum(w*(2*c-t*x-s*y)**(r-2))
                assert abs((d[k]+loss)/(2*c)**r-1)<2.e-13,(shape,r,k)
                assert loss/(2*c)**r<=r*(r-1)*(4*c-1)**2/(16*c*c)+1.e-13
    print("finite rectangular weights checked through n=25")


def harmonic():
    rng = np.random.default_rng(24075)
    for n in range(4,27):
        d = n*n-1
        alpha = F(2*n*n-3,n*n+1)
        y = F(2*(n-2),2*n-3)
        mix = y*F((n-3)*(n+1),n*n+1)
        p,q = mix.numerator,mix.denominator
        a,b = 2*n*(q-p),p
        assert a>0 and b>0
        if n==4:
            assert a==26*b
        # Raw sums on weights, without using the trace reductions.
        values = list(map(int,rng.integers(-3,4,size=n-1)))
        values.append(-sum(values))
        def powers(k):
            P = sum(x**k for x in values)
            ext = sum((x+y)**k for i,x in enumerate(values) for y in values[:i])
            ad = sum((x-y)**k for x in values for y in values)
            return P,P+2*ext,a*P+b*ad
        Q,Q0,Q1 = powers(2)
        P,P0,P1 = powers(4)
        assert Q0==(2*n-3)*Q and Q1==(a+2*n*b)*Q
        W0 = F(P0,n*(2*n-3))
        W1 = F(P1,n*(a+2*n*b))
        H = F(P,n)-alpha*F(Q,n)**2
        assert -(W1-W0)/24==-H/(2*(2*n-3))
        # Conditional complex Gaussian trace moments.
        M = [[n*(x-y)**2 for y in values] for x in values]
        S = list(map(sum,M))
        assert sum(s*s for s in S)==n*n*(n*n*P+3*n*Q*Q)
        assert sum(v*v for row in M for v in row)==n*n*(2*n*P+6*Q*Q)
        EP = n*d*(2*n*n-3)
        EQ2 = n*n*d*(n*n+1)
        E4 = 2*n*(n*n*EP+3*n*EQ2)
        EN4 = 4*n*EP+(4*n*n+12)*EQ2
        eta = F(2*n**4*d*(n*n-4)*(n*n-9),n*n+1)
        assert E4-alpha*EN4==eta>0
    print("exact representation and harmonic moments for SU(4)..SU(26)")


def main():
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("--source-root", type=Path)
    parser.add_argument("--standalone", action="store_true")
    args = parser.parse_args()
    check_text(args.standalone)
    if args.source_root:
        for name,expected in SOURCE.items():
            actual = sha256((args.source_root/name).read_bytes()).hexdigest()
            assert actual==expected, (name,actual)
        print("checked OpenAI-YM source files",len(SOURCE))
    parity()
    wick()
    direction()
    rectangle()
    harmonic()
    print("small-shape75 checks passed")


if __name__=="__main__":
    main()
