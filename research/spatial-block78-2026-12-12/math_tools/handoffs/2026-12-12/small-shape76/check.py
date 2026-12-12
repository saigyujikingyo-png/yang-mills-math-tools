"""True scaling, centre and geometric checks."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
import numpy as np
from fractions import Fraction as F
import roots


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
    assert sorted(numbers) == list(range(1222, 1274)), sorted(numbers)
    print("equations", len(numbers), "local links", len(targets))


def exponents():
    # Test all relative errors at the endpoint L = o(h^(-1/15)).
    a = F(1,15)
    R = F(7,30)
    delta = F(4,15)
    r = F(2,3)-4*a
    terms = {
        "IMS":F(2,5)-6*a,
        "tail":2*R-delta-3*a,
        "chain BCH":1-3*R-4*a,
        "chain regularization":delta-4*a,
        "chain ratios":1-2*R-delta-a,
        "vacuum":F(2,3)-4*a,
        "cross":1-R-a/2,
        "endpoint width":1-2*R-3*a,
        "endpoint displacement":r-3*a,
        "endpoint curvature":3*r-1-3*a,
    }
    assert min(terms.values())==0 and r>0
    assert {k for k,v in terms.items() if not v}=={
        "IMS","tail","chain regularization","endpoint curvature"}
    for n,j,k in ((4,5,6),(4,40000,6000),(100000,4,5),(70,300,4)):
        V = n*j*k
        M = j*k
        P = (1+j/n)*(1+k/n)
        sigma = P/n
        A = np.sqrt(M*P)/n
        T = np.sqrt(M/P)
        assert np.isclose(V/A,n*n*T)
        assert np.isclose(T/A,1/sigma)
        assert 2<=T<=n and A*n/M<=.5
        assert sigma/M>=1/n**3
    print("relative exponent checks",len(terms))


def twist(shape,i,theta):
    energies = [4*np.sin(np.pi*np.arange(size)/size)**2 for size in shape]
    p = np.arange(shape[i])*2*np.pi
    def total(t):
        energies[i] = 4*np.sin((p+t)/(2*shape[i]))**2
        return 2*np.arcsinh(np.sqrt(energies[0][:,None,None]
                      +energies[1][None,:,None]+energies[2][None,None,:])/2)
    return np.sum(total(theta)-total(0),dtype=np.longdouble)


def order():
    for shape in ((4,5,6),(4,7,61),(11,12,20),(11,17,17)):
        for angle in [.002,.2,1.3,np.pi]:
            vals = [shape[i]*twist(shape,i,angle) for i in range(3)]
            for i in range(2):
                if shape[i]==shape[i+1]:
                    assert abs(vals[i]-vals[i+1])<1.e-9
                else:
                    assert vals[i]>vals[i+1]>0
    print("twisted axis ordering on finite grids")


def continuum(theta,a,b):
    # The transverse zero mode is evaluated analytically.
    w = theta*(2*np.pi-theta)
    s = np.sin(theta/2)**2
    f = w/(2*np.pi)
    g = w*w/(48*np.pi)
    t,wt = np.polynomial.legendre.leggauss(140)
    t = 24*(1+t)
    wt *= 24/np.pi
    for p in range(-9,10):
        for q in range(-9,10):
            if not (p or q):
                continue
            x,y = 2*np.pi*p/a,2*np.pi*q/b
            r = np.sqrt(t*t+x*x+y*y)
            v = np.sinh(r/2)**2
            f += wt@np.log1p(s/v)
            deriv = s*np.sinh(r)/(2*v*(s+v))
            g += wt@(deriv*(r**3+(t**4+x**4+y**4)/r))/24
    return f,g


def limit():
    for angle in (.6,2.4,np.pi):
        a,b=.75,1.25
        f,g = continuum(angle,a,b)
        rows = []
        for n in (8,16,32):
            raw = n*twist((n,3*n//4,5*n//4),0,angle)
            rows.append(float((raw-f)*n*n-g))
        errors = np.abs(rows)
        assert np.all(errors[1:]<.35*errors[:-1]),rows
        assert errors[-1]<.01*g,(g,rows)
    q,wq = np.polynomial.legendre.leggauss(100)
    theta = np.pi*(1+np.sin(np.pi*q/2))
    wt = wq*np.pi**2*np.cos(np.pi*q/2)/2
    v = theta*(2*np.pi-theta)
    for f,g,I,ratio in (
       (v/(2*np.pi),v**2/(48*np.pi),np.pi**2.5/2,np.pi**2/64),
       (v**2/(24*np.pi**2),v**2*(2*np.pi**2+v)/(180*np.pi**2),
           2*np.pi**2/(3*np.sqrt(3)),14*np.pi**2/75)):
        assert abs(wt@np.sqrt(2*f)-I)<1.e-11
        assert abs(wt@(g/np.sqrt(2*f))/I-ratio)<1.e-11
    print("continuum correction checks, last errors",np.round(rows,8))


def winding():
    # A fixed window of transverse images. Each image carries the same log.
    y,w = np.polynomial.legendre.leggauss(700)
    x = (y+1)/2
    theta = np.pi*x*x
    wt = 2*np.pi*w*x
    F3 = (theta*(2*np.pi-theta))**2/(24*np.pi**2)
    u = np.arange(-24,25)
    radii,counts = np.unique(np.hypot(u[:,None],u[None,:]),return_counts=True)
    radii,counts = radii[1:],counts[1:]
    ans = []
    for D in (16,64,256,1024,4096,16384):
        R = D*radii
        z = counts/R**3
        v = np.outer(R,theta)
        h = -np.expm1(-v)-v*np.exp(-v)
        # Neglected reflected images are O(exp(-pi*D)).
        change = (z@h)/(2*np.pi)
        ans.append((wt@(2*change/(np.sqrt(2*(F3+change))
                                    +np.sqrt(2*F3))))/z.sum())
    slopes = np.diff(ans)/np.log(4.)
    assert np.all(np.diff(abs(slopes-np.sqrt(3)/np.pi))<0)
    assert abs(slopes[-1]-np.sqrt(3)/np.pi)<.0005,slopes
    print("log correction slopes",np.round(slopes,7),"target",np.sqrt(3)/np.pi)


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
    roots.check()
    exponents()
    order()
    limit()
    winding()
    print("small-shape76 checks passed")


if __name__=="__main__":
    main()
