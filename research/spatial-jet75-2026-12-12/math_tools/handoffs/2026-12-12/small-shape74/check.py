"""Finite-pair, shape and representation checks."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
import numpy as np
import axisproof
import match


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
    assert sorted(numbers) == list(range(1143, 1183)), sorted(numbers)
    print("equations", len(numbers), "local links", len(targets))


def theta(shape):
    shape = np.array(shape,dtype=float)
    s = shape/np.prod(shape)**(1/3)
    x,w = np.polynomial.legendre.leggauss(120)
    t = 1+32*(1+x)
    def f(s):
        q = np.arange(1,12)
        e = np.exp(-np.pi*t[:,None,None]*(q[None,None,:]/s[None,:,None])**2)
        # Expand the product with expm1 for a stable tail.
        return np.expm1(np.log1p(2*e.sum(axis=-1)).sum(axis=-1))
    return -2./3+32*w@(np.sqrt(t)*f(s)+f(1/s)/t)


def pair(shape,C=8,R=3):
    def grid(n):
        x = 2*np.pi*np.arange(n//2+1)/n
        w = np.full(x.size,2./n)
        w[0] = 1./n
        if n%2==0:
            w[-1] = 1./n
        return x,w
    (x,wx),(y,wy),(z,wz) = map(grid,shape)
    values = np.zeros(3)
    cL = 1.
    for h,x0 in enumerate(x):
        p = np.stack(np.meshgrid([x0],y,z,indexing="ij"),axis=-1).reshape(-1,3)
        wt = wx[h]*np.multiply.outer(wy,wz).reshape(-1)
        if h==0:
            p,wt = p[1:],wt[1:]
        l,c,ss,u,g,gp,gpp,_,m = match.fields(p)
        cL -= wt@(u*g)
        for idx,(i,j) in enumerate(((0,1),(1,2),(0,2))):
            w = l[:,i]+l[:,j]
            v = l[:,i]*l[:,j]
            sig = ss[:,i]+ss[:,j]
            tau = ss[:,i]*c[:,j]+ss[:,j]*c[:,i]
            Z = C*(gp*c[:,i]*c[:,j]/6+gpp*tau/3)
            Z -= g/4*(R*w+C*(c[:,i]+c[:,j]))
            Z += C*gp*(-sig/4+(4-l[:,i])*(4-l[:,j])/8)
            Z += C*g*(m[:,i]+m[:,j])
            Z -= C/2*((c[:,i]+c[:,j])*g/u+2*sig*(gp/u-g/u**2))
            A = (-R/2+C/12)*g*(2*u-w)
            A += C*(u+2)*g*((m[:,i]+m[:,j])/2-4*sig*g**4)
            J = -.25+.25*(u+2)*g-4*u*g**3+((2*u+1)*w-(u+2)*v)*g**3/3
            J += 4/3*(u*(u+1)*sig-(u*u+4*u+6)*v*(1-w/8))*g**5
            merged = -R*u*g+C*(J+.25-11*gp/3)
            assert np.allclose(A+2*Z,merged,rtol=1.e-10,atol=1.e-10)
            values[idx] += wt@(A+2*Z)
    vol = np.prod(shape)
    values += R-C/4-11*C*np.log(vol)/(72*np.pi**2)
    return values,cL


def finite():
    cube = theta([1,1,1])
    assert abs(cube+.49996189409957454)<1.e-12
    s = np.array([2,3,4])
    answer = theta(s)
    assert answer > cube
    y = np.log(s)-np.log(s).mean()
    z = np.array([theta(np.exp(t*y)) for t in np.arange(-3,4)/3])
    assert np.all(np.diff(z,n=2)>0)
    limit = .670733487647003958+11*8/(48*np.pi**2)*(answer-cube)
    rows = [pair(n*s) for n in [4,8,16,32]]
    values = np.stack([x[0] for x in rows])
    eps = np.abs(values-limit).max(axis=1)
    assert np.all(eps[1:] < .4*eps[:-1]), eps
    c = np.array([x[1] for x in rows])-.25
    assert np.all(c>0)
    assert np.max(np.abs(c[:-1]/c[1:]-16))<1.
    print("rectangular finite parts",np.round(values[-1],9),"limit",limit)
    print("representation ratios",np.round(c[:-1]/c[1:],6))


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
    axisproof.compare()
    match.check()
    finite()
    print("small-shape74 checks passed")


if __name__=="__main__":
    main()
