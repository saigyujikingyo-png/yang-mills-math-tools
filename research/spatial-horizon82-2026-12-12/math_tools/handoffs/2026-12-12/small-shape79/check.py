"""Centre tubes, lattice cochains, mixed electric phases and torus spectra."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from fractions import Fraction as F
from itertools import product
import numpy as np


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
    assert sorted(numbers) == list(range(1350, 1432)), sorted(numbers)
    print("equations", len(numbers), "local links", len(targets))


def scales():
    d, a, b = F(99, 100), F(1, 15), F(2, 5)
    assert d > 5*a and d-2*a > b
    assert 2*d-1-a/2 == F(71, 75)
    assert 3*d-2*a-2 == F(251, 300)
    assert 2*d-3*a == F(89, 50)
    assert 2*b-a == F(11, 15) > F(7, 10)
    assert d-2*a == F(257, 300)
    assert d-a == F(277, 300)
    print("rational powers", d, a, b)


def symplectic():
    # Compact Sp(n), H=U(n). Symmetric n x n off-diagonal matrices.
    rng = np.random.default_rng(1351)
    for n in [1, 2, 4, 7]:
        eye = np.eye(n)
        zero = np.zeros((n, n))
        j = .5j*np.diag([1]*n+[-1]*n)
        swap = np.block([[zero, eye], [-eye, zero]])
        cpi = np.diag(np.exp(np.pi*j.diagonal()))
        assert np.max(abs(cpi@cpi+np.eye(2*n))) < 1e-14
        assert np.max(abs(swap@j@swap.T+j)) < 1e-14
        assert np.max(abs(swap@cpi@swap.T+cpi)) < 1e-14
        roots = []
        for i in range(n):
            for k in range(i, n):
                r = eye[i]+eye[k]
                roots.append(r)
                s = np.outer(eye[i], eye[k])+np.outer(eye[k], eye[i])
                m = np.block([[zero, s], [-s, zero]])
                assert np.allclose(cpi@m@cpi.conj().T, -m)
                m1 = j@m-m@j
                assert np.allclose(j@m1-m1@j, -m)
        roots = np.array(roots)
        cad = 4*n*(n+1)
        assert cad/4 == 2*len(roots)
        x = rng.normal(size=n)
        x -= x.mean()
        assert abs((roots@x).sum()) < 1e-12
        # Metric is |x|^2/n. Test the real root-table contraction.
        gram = n*(roots@roots.T)
        assert np.allclose(gram.sum(axis=1), cad/2)
        y = rng.normal(size=len(roots))
        delta = y@y-2*y@gram@y/cad
        assert abs(delta-(gram*(y[:, None]-y[None, :])**2).sum()/cad) < 1e-12
        assert delta > -1e-13
    print("Sp(n) orientation and broken roots", [1, 2, 4, 7])


def mod_rank(a, p):
    a = a.copy()%p
    i = 0
    for k in range(a.shape[1]):
        candidates = np.flatnonzero(a[i:, k])
        if not len(candidates):
            continue
        j = i+candidates[0]
        a[[i,j]] = a[[j,i]]
        a[i] = a[i]*pow(int(a[i,k]), -1, p)%p
        targets = np.flatnonzero(a[i+1:,k])+i+1
        a[targets] = (a[targets]-a[targets,k,None]*a[i])%p
        i += 1
        if i == a.shape[0]:
            break
    return i


def cochains():
    shape = (4, 5, 6)
    volume = int(np.prod(shape))
    eye = np.eye(volume, dtype=int)
    idx = np.arange(volume).reshape(shape)
    fwd = [eye[np.roll(idx, -1, axis=i).ravel()]-eye for i in range(3)]
    d0 = np.vstack(fwd)
    zero = np.zeros_like(eye)
    # Pairs ordered (1,2), (2,0), (0,1) in zero-based indexing.
    d1 = np.block([[zero, -fwd[2], fwd[1]],
                   [fwd[2], zero, -fwd[0]],
                   [-fwd[1], fwd[0], zero]])
    d2 = np.hstack(fwd)
    assert not (d1@d0).any() and not (d2@d1).any()
    assert all(mod_rank(d1,p) == 2*volume-2 for p in (2,3))
    # The CRT gives exactly 6^(V+2) lifts. Test fluxes including torsion.
    grid = np.indices(shape).reshape(3, volume)
    seam = [grid[i]==shape[i]-1 for i in range(3)]
    rng = np.random.default_rng(1394)
    for _ in range(10):
        tau = rng.integers(0,6,size=3)
        sigma = np.array([tau[i]*(seam[(i+1)%3]&seam[(i+2)%3])
                          for i in range(3)]).ravel()
        b = rng.integers(0,6,size=d1.shape[1])
        c = (d1@b+sigma)%6
        assert not ((d2@c)%6).any()
        for i in range(3):
            table = c.reshape(3,volume)[i]
            assert all(table[grid[i]==k].sum()%6 == tau[i] for k in range(shape[i]))
    vals, mat = np.linalg.eigh(d1.T@d1)
    pos = vals > 1.e-7
    posmat = mat[:,pos]
    actual = vals[pos]
    symbol = 2-2*np.cos(2*np.pi*grid/np.array(shape)[:,None])
    freqs = symbol.sum(axis=0)
    expected = np.sort(np.repeat(freqs[1:], 2))
    assert np.max(abs(actual-expected)) < 2.e-13
    u = ((1-symbol[:,1:]/freqs[1:])*np.sqrt(freqs[1:]/(4+freqs[1:]))).sum(axis=1)/volume
    # Build real electric and magnetic covariances independently from SVD.
    omega = np.arccosh(1+actual/2)
    kvar = np.eye(3*volume)-posmat@posmat.T
    electric = kvar+(posmat*((1-np.exp(-omega))/np.sinh(omega)))@posmat.T
    curl = d1@posmat
    magnetic = (curl/(2*np.sinh(omega)))@curl.T
    assert np.max(abs(electric.diagonal().reshape(3,volume)-(1-u[:,None]))) < 2.e-13
    assert np.max(abs(magnetic.diagonal().reshape(3,volume)-u[:,None])) < 2.e-13
    print("cochains Z/6", shape, "rank", len(actual), "u", np.round(u, 9))
    return np.array(shape), volume, seam, u


def normal(order=30):
    z, w = np.polynomial.hermite.hermgauss(order)
    return np.sqrt(2)*z, w/np.sqrt(np.pi)


def skew_torus():
    shape, volume, seam, u = cochains()
    vectors = np.array([[1.,0.], [0.,1.], [1.,1.], [1.,-1.]])
    cost = np.array([.14,.31,.42,.13])
    metric = (vectors.T*cost)@vectors
    basis = np.linalg.cholesky(metric).T
    gamma = 2*np.pi*basis
    dual = np.linalg.inv(basis).T
    assert np.allclose(dual.T@gamma, 2*np.pi*np.eye(2))
    weights = vectors@dual.T
    assert np.allclose((weights.T*cost)@weights, np.eye(2))
    ell = np.array([[1,0], [-1,2], [0,-3]])@dual.T
    xi = (shape/volume)[:,None]*ell
    assert np.allclose(volume*np.sum(xi**2), np.sum(shape**2*(ell**2).sum(axis=1))/volume)
    for i in range(3):
        assert np.allclose(seam[i].sum()*(xi[i]@gamma), ell[i]@gamma)
    assert abs(np.exp(1j*(xi[0]@gamma[:,0]))-1) > .01
    vecs = np.array(list(product(range(-25,26), repeat=2)))@dual.T
    for t in (.35, 1.2, 3.5):
        q = .5*t*(vecs**2).sum(axis=1)
        assert np.exp(-q/2).sum() <= 2*np.exp(-q).sum()+1e-11
    # Joint Gaussian of an electric edge and <xi,v>/h, retaining cross terms.
    alpha = xi[2]
    xi2 = volume*np.sum(xi**2)
    r = 1-u[2]
    h = .71
    cov = np.block([[r*np.eye(2), alpha[:,None]], [alpha[None,:], np.array([[xi2]])]])
    z, w = normal(20)
    points = np.array(np.meshgrid(z,z,z)).reshape(3,-1).T@np.linalg.cholesky(cov).T
    prob = np.einsum("i,j,k->ijk", w,w,w).ravel()
    def fourth(x):
        return ((x@weights.T)**4)@cost/24
    a = np.exp(-h*h*xi2/2)
    lhs = (prob*(np.cos(h*points[:,2])-a))@fourth(points[:,:2])
    m = (weights.T*(cost*(weights**2).sum(axis=1)))@weights/2
    rhs = a*(-h*h*r*(alpha@m@alpha)/2+h**4*fourth(alpha))
    assert abs(lhs-rhs) < 4.e-13 and rhs < 0
    print("skew lattice, joint electric characteristic", float(lhs-rhs))


def mixed_phase():
    z, w = normal(9)
    x = np.array(np.meshgrid(z,z,z,z,indexing="ij")).reshape(4,-1).T
    weights = np.einsum("i,j,k,l->ijkl", w,w,w,w).ravel()
    t2, r2 = x[:,0]**2, (x[:,1:]**2).sum(axis=1)
    assert abs(weights@((t2+r2)/2)-2) < 1.e-13
    assert abs(weights@((t2**2+6*t2*r2)/24)-7/8) < 1.e-13
    # Verify the mixed Hessian shift, including the pure fourth power.
    theta = .25
    phase = np.exp(-theta**2/2)
    cost = (t2**2+6*t2*r2+r2**2)/24
    measured = weights@((np.cos(theta*x[:,0])-phase)*cost)
    predicted = phase*(-theta**2+theta**4/24)
    assert abs(measured-predicted) < 2.e-13
    # Two U(2) Wilson edge prices 1-cos(theta)cos(s), with transverse
    # torus displacement and unequal semisimple background increments.
    z,w = normal(60)
    b = .8
    s = np.array([.3,1.9])
    t = np.array([z+b,z-b]).T/np.sqrt(2)
    freq = 1.37
    errors = []
    for h in [.08,.04,.02,.01]:
        # 1-cos(theta)cos(s) from half-angle addition, avoiding cancellation.
        p = np.sin(.5*h*(t+s))**2+np.sin(.5*h*(t-s))**2
        rho = np.exp(.5*(z*z+b*b+s@s)-p.sum(axis=1)/(h*h))
        m = (w*rho)@np.exp(1j*h*freq*z)/(w@rho)
        diff = m-np.exp(-.5*(h*freq)**2)
        errors.append([diff.real/h**4, diff.imag/h**3])
    errors = np.array(errors)
    assert np.max(abs(errors[-1]/errors[-2]-1)) < .003
    assert min(abs(errors[-1])) > .05
    print("mixed U(2) errors scaled by h^4 and h^3", np.round(errors[-1],8))


def two_edge_check():
    # Compact two-edge graph with curl x1-x2, transfer in the sector m.
    # Spectra of M D M equal those of sqrt(D) M^2 sqrt(D) above zero.
    modes = np.arange(8192)
    phase_cost = 2*np.sin(np.pi*modes/len(modes))**2
    r = 1-.5/np.sqrt(3)
    vacuum_coefficient = (2*r*r+1/3-2)/8
    for h in [.12,.08,.05,.035]:
        coef = np.fft.fft(np.exp(-phase_cost/(h*h))).real/len(modes)
        idx = np.arange(-int(10/h),int(10/h)+1)
        magnetic = coef[idx[:,None]-idx[None,:]]
        def first(m):
            root = np.sqrt(np.maximum(coef[idx],0)*np.maximum(coef[m-idx],0))/coef[0]
            return np.linalg.eigvalsh(root[:,None]*magnetic*root[None,:])[-1]
        l0 = first(0)
        free = np.exp(-.5*np.arccosh(2))
        vc = np.log(l0/free)/h**2
        assert abs(vc-vacuum_coefficient) < h**2
        out = []
        for m in [1,3]:
            cc = (-np.log(first(m)/l0)-h*h*m*m/4)/(h**4*m**2)
            assert abs(cc-r/8) < h**2
            out.append(cc)
    print("two-edge vacuum and charge", round(vc,7), np.round(out,7),
          "limits", round(vacuum_coefficient,7), round(r/8,7))


def descent():
    # The finite subgroup in T x Z_n has generator (1/m,n/d).  Order
    # d in the semisimple centre, order m dividing d on the torus side.
    for n,d,m,b in [(12,6,6,2), (12,6,3,1), (6,6,1,0),
                    (6,3,1,0), (1,1,1,2), (1,1,1,0)]:
        assert n%d == d%m == 0
        model = np.arange(1,b+1)/m
        samples = product(range(-1,2),repeat=b)
        for ell in samples:
            ell = np.array(ell)
            good = [k for k in range(n) if abs(np.exp(
                2j*np.pi*(ell@model+k/d))-1) < 1e-12]
            assert len(good) == n//d
            for w in range(n):
                t = np.arange(2,2+b)*.081
                phases = np.exp(2j*np.pi*(t@ell+w*np.array(good)/n))
                for a in range(d):
                    moved = np.exp(2j*np.pi*((t+a*model)@ell+
                                       ((w+a*(n//d))%n)*np.array(good)/n))
                    assert np.max(abs(moved-phases)) < 1e-12
                if w%(n//d):
                    assert abs(phases.sum()) < 1e-12
                else:
                    t0 = t-(w//(n//d))*model
                    assert abs(phases.sum()-(n//d)*np.exp(2j*np.pi*t0@ell)) < 1e-12
    print("deck descent, disconnected centres and insertions passed")


def twist_trace():
    # A finite Z/2 auxiliary transfer on the 2^2 slice.  Explicit Schur
    # projection over all site gauges cross-checks changing the time axis.
    shape = (2,2)
    v = 4
    idx = np.arange(v).reshape(shape)
    nxt = [np.roll(idx,-1,axis=j).ravel() for j in range(2)]
    states = np.array(list(product([0,1],repeat=8))).reshape(-1,2,v)
    sites = np.array(list(product([0,1],repeat=v)))
    gauges = np.stack([sites^sites[:,p] for p in nxt],axis=1)
    magnetic = states[:,0]^states[:,1]^states[:,1,nxt[0]]^states[:,0,nxt[1]]
    beta = .81
    costs = np.exp(-beta*(states.sum(axis=(1,2))))
    powers = 2**np.arange(7,-1,-1)
    ids = states.reshape(-1,8)@powers
    ids0 = gauges.reshape(-1,8)@powers
    electric = np.mean([costs[(ids[:,None]^ids[None,:])^g] for g in ids0],axis=0)
    assert np.linalg.eigvalsh(electric)[0] > -1e-11
    traces = {}
    for s in (0,1):
        field = magnetic.copy()
        field[:,-1] ^= s
        amp = np.exp(-.5*beta*field.sum(axis=1))
        step = amp[:,None]*electric*amp[None,:]
        whole = step@step
        for i,j in product([0,1],repeat=2):
            seam = np.zeros((2,v),dtype=int)
            seam[0,[2,3]] = i
            seam[1,[1,3]] = j
            twist = seam.ravel()@powers
            traces[s,i,j] = whole[ids,ids^twist].sum()
            assert 0 < traces[s,i,j] <= traces[s,0,0]+1e-12
    for key,val in traces.items():
        assert abs(val-traces[key[1],key[2],key[0]]) < 1.e-11
        assert val <= traces[0,0,0]+1e-12
    print("finite twist trace ratios", [round(v/traces[0,0,0],6)
                                          for v in traces.values()])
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
    scales()
    symplectic()
    skew_torus()
    mixed_phase()
    two_edge_check()
    descent()
    twist_trace()
    print("small-shape79 checks passed")


if __name__ == "__main__":
    main()
