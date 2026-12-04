"""Cold-replay the independent 6^3 ordinary Wilson cohort from the pinned sources."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json
from math import cos, exp, pi, sin, sinh, sqrt
from pathlib import Path
import subprocess
from zipfile import ZipFile

import numpy as np
from scipy.integrate import quad
from scipy.special import iv

HERE = Path(__file__).resolve().parent
CFG = json.loads((HERE/"design.json").read_text())["cohort"]
ZIP_HASH = "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"
PINS = {
    "scalar/mixed_paired_free_arc_boundary.cpp": "b87406f16e901e7202102de9a3d218458dec152c30fc329bc688fdcaf32cdd78",
    "slabs/heatbath.cpp": "15437179b5587d753cb1ce443591df84257c486abf50d03f0a4cc2343b512fe6",
    "field.hpp": "d78b287b282382c3c8a8519c5291fb8df9138205faecaa98935d95f7de102cb9",
}


def build(work):
    data = (HERE/"wilson-inputs.zip").read_bytes()
    assert sha256(data).hexdigest() == ZIP_HASH
    with ZipFile(BytesIO(data)) as archive:
        for name, digest in PINS.items():
            body = archive.read(name)
            assert sha256(body).hexdigest() == digest
            dest = work/name
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(body)
    for target in ("fields", "observe", "field_check", "point"):
        subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize",
                        "-I", str(work), str(HERE/f"{target}.cpp"), "-o", str(work/target)], check=True)


def angle_integral(a, b, cosine):
    # Haar S^3 around the second pole has sin(phi)^2 dphi density and S^2 angles.
    # Integrate the second SU(2) link in closed form before this scalar quadrature.
    beta = 2.299188
    sine = sqrt(max(0., 1-cosine*cosine))
    def kernel(phi, numerator):
        x = cos(phi)
        transverse = a*sine*sin(phi)
        orient = sinh(transverse)/transverse if transverse else 1.
        rho = sqrt(max(0., b*b + beta*beta + 2*b*beta*x))
        if rho == 0.:
            z, moment = 1., 0.
        else:
            z = 2*iv(1,rho)/rho
            moment = iv(2,rho)/iv(1,rho)*(b*x + beta)/rho
        density = sin(phi)**2*exp(a*cosine*x)*orient*z
        return density*moment if numerator else density
    def integrate(numerator):
        return quad(kernel, 0., pi, args=(numerator,), epsabs=2.e-13, epsrel=2.e-13)[0]
    return integrate(True)/integrate(False)


def geometry_and_integrals(work):
    data = subprocess.check_output([str(work/"field_check")])
    examples = np.loadtxt(BytesIO(data)).reshape(28,4)
    errors = [abs(angle_integral(a,b,c)-expected) for a,b,c,expected in examples]
    assert max(errors) < 2.e-12
    # With both external fields zero the joint face still feels its Wilson action.
    assert np.all(examples[:2,:2] == 0.) and np.all(examples[:2,3] > .45)
    print("field cuts, gauge, x/y sign, reflection and mixed difference verified;",
          "max two-edge integral disagreement", max(errors), flush=True)


def measure(work, chain, nframes, seed, point=False):
    generate = [str(work/"fields"), str(chain), str(nframes), str(seed)]
    observe = ([str(work/"point"), str(nframes)] if point else
               [str(work/"observe"), str(chain), str(nframes), str(CFG["inner_seed"])])
    with subprocess.Popen(generate, stdout=subprocess.PIPE) as fields:
        try:
            raw = subprocess.check_output(observe, stdin=fields.stdout)
        finally:
            fields.stdout.close()
        if fields.wait():
            raise RuntimeError(f"parent field generator failed on chain {chain}")
    return np.frombuffer(raw, dtype="<f8").reshape(nframes,42 if point else 54)


def run(args):
    work = args.directory.resolve()
    work.mkdir(parents=True, exist_ok=False)
    build(work)
    geometry_and_integrals(work)
    # innovation41, six-box cold-start fixture; only the two unchanged bare rows are compared.
    known = measure(work, 0, 1, 681924130527841)[0]
    assert np.array_equal(known[52:], [1839993935.,979134401.])
    np.testing.assert_allclose(known[39:51].reshape(3,4)[:,:2], [
        [.06771951255394025,-.0013764061905380035], [.003625951659965612,.00218299275194523],
        [.00025256189129808937,-.0019860605124791503]], atol=4.e-13, rtol=0)
    print("pinned parent fingerprint and all six unchanged bare signed moments verified", flush=True)
    if args.checks_only:
        return
    with np.load(HERE/("point.npz" if args.point_only else "frames.npz"), allow_pickle=False) as archive:
        saved = archive["frames"]
    def check_chain(i):
        replica = measure(work, i, CFG["frames"], CFG["outer_seed"], args.point_only)
        if replica.tobytes() != saved[i].tobytes():
            raise ValueError(f"byte mismatch on outer chain {i}")
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(check_chain, range(CFG["chains"])))
    print("384 frames,",saved.size,"binary64 entries bit-identical;",sha256(saved.tobytes()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, help="new temporary directory")
    p.add_argument("--jobs", type=int, choices=range(1,7), default=2,
                   help="parallel field/reader pipelines; each has two single-thread processes")
    p.add_argument("--checks-only", action="store_true", help="geometry, numerical oracle and old parent fixture")
    p.add_argument("--point-only", action="store_true", help="regenerate the supplementary point-cost frames")
    run(p.parse_args())
