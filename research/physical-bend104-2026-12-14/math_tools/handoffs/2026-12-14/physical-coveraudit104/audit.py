"""Exact controls and frozen-source locations for the cover audit."""
from fractions import Fraction as F
from itertools import product
import re


def check(ok, label):
    if not ok:
        raise RuntimeError(label)


def rank(rows):
    """Exact row space dimension. Rows can be redundant."""
    piv = {}
    for v in rows:
        v = list(map(F, v))
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in piv:
                piv[i] = [a/v[i] for a in v]
                break
            c = v[i]
            v = [a-c*b for a, b in zip(v, piv[i])]
    return len(piv)


def invariant_forms():
    """Two copies of the compact three-dimensional cross-product algebra."""
    rows = []
    # d/dt B(exp(tX)e_i,exp(tX)e_j)=0 for each plane rotation.
    for k, a in product(range(2), range(3)):
        i0, j0 = 3*k+a, 3*k+(a+1) % 3
        A = [[0]*6 for _ in range(6)]
        A[i0][j0], A[j0][i0] = 1, -1
        for i, j in product(range(6), repeat=2):
            v = [0]*36
            for u in range(6):
                v[6*u+j] += A[u][i]
                v[6*i+u] += A[u][j]
            rows.append(v)
    test = [int(i == j < 3) for i, j in product(range(6), repeat=2)]
    dot = lambda a, b: sum(x*y for x, y in zip(a, b))
    check(rank(rows) == 34 and all(dot(r, test) == 0 for r in rows), "Lie invariance")
    for i, j in product(range(6), repeat=2):
        v = [0]*36
        v[6*i+j] = 1
        v[6*((i+3) % 6)+(j+3) % 6] = -1
        rows.append(v)
    check(rank(rows) == 35 and any(dot(r, test) for r in rows), "full invariance")
    print("Real bilinear forms on two su(2) factors: dimensions 2 and 1. Block projection rejected.")


def sectors():
    for sizes in [(2,)*4, (2112, 8, 16, 64)]:
        q = 1
        for a in sizes:
            q *= a
        powers = []
        for d in [1, 8, 16]:
            active = {1: (), 8: (1, 2, 3), 16: (0, 1, 2, 3)}[d]
            # Map base periods to independent involutions. Test all parity classes.
            images = {tuple((v[i] * sizes[i]//2) % sizes[i] if i in active else 0
                            for i in range(4)) for v in product(range(2), repeat=4)}
            check(len(images) == d and q % d == 0, f"orbit size {d}")
            powers.append(q // d)
        zero, short, long = powers
        check(8*short == 16*long == zero, "volume")
        check(F(16, q)*(short-long) == 1 and F(16, q)*short == 2, "heat normalization")
        check(F(16, q)*((short-zero)-(long-zero)) == 1, "zero modes")
        print("Cover", sizes, "components", tuple(powers), "coefficient", F(16, q))
    # A single involution reused in two spatial directions does not give index eight.
    wrong = {(i ^ j, k) for i,j,k in product(range(2), repeat=3)}
    check(len(wrong) == 4, "non-independent involutions")
    check(F(1,10)-8*F(3,256) == F(1,160), "response margin")
    check(F(1,10)-F(1,32) == F(11,160), "high-layer comparison")
    check(F(128,256) == F(1,2) and F(1,256)-F(3,256) == -F(1,128), "Climate")
    print("Negative control: reusing a spatial involution gives degree 4. Width margins passed.")


def unpacking(data, seen):
    """Lexical screening. This does not elaborate Lean or resolve shadowing."""
    typed = re.compile(r"\b(\w+'*)\s*:\s*[GH]\.Simple\b")
    start = re.compile(r"^(?=(?:private |protected |local |noncomputable )*"
                       r"(?:theorem|lemma|def|abbrev|structure|variable|section|namespace|end|instance)\b)", re.M)
    found = []
    for p in sorted(seen):
        s = data[p]
        if not typed.search(s):
            continue
        sections = set()
        starts = [m.start() for m in start.finditer(s)] + [len(s)]
        for a, b in zip(starts, starts[1:]):
            t = s[a:b]
            if t.startswith("variable"):
                sections.update(typed.findall(t))
            if t.startswith("end "):
                sections.clear()
            bound = set(re.findall(r"\b(\w+'*)\s*:\s*", t.split(":=")[0]))
            for n in sorted(set(typed.findall(t)) | (sections - bound)):
                atom = re.escape(n)
                pattern = (r"(?<![\w.'])"+atom+r"\s*\.\s*(?:[12]|left|right)\b"
                           r"|(?:And\.(?:left|right)|rcases|cases|obtain\s+⟨[^⟩]*⟩\s*:=)\s+"+atom+r"(?![\w'.])")
                for hit in re.finditer(pattern, t):
                    found.append((p, s.count("\n", 0, a+hit.start()) + 1))
    direct = [("Extra/MULTISOURCE_TRAJECTORIES/Collision",39), ("FullVolume/Scalar",26),
              ("Gauge/Casimir",23), ("Gauge/Casimir",38)]
    # The remaining matches use another local h or a case split named h.
    shadow = [("Further/PHYSICAL_PERIOD_LIMIT_F933/Joint",191), ("MergeProof/West/Dol",71),
              ("Next/MAXWELL/Depth",137), ("Next/MAXWELL/Depth",139), ("Next/MAXWELL/Ends",126),
              ("Next/MAXWELL/Hidden",81), ("Next/RANK/Distant",87),
              ("Push/CORRECTED_COLUMNS/Links",120), ("Push/FINITE_DETECTION/NoLinear",129)]
    check(sorted(found) == sorted(direct+shadow), f"review direct projections {found}")
    print(f"Direct-unpacking scan: {len(direct)} projections, {len(shadow)} lexical false positives reviewed.")


def locations(ym, names):
    data = {name[3:-5]: (ym.parent/name).read_text() for name in names}
    # This intentionally reports literal import reachability, not kernel dependency.
    roots = ["FullVolume/Stage/Radars", "FullVolume/Gain/Motion"]
    todo = list(roots)
    seen = set()
    while todo:
        p = todo.pop()
        if p in seen:
            continue
        seen.add(p)
        todo.extend(q.replace(".", "/") for q in re.findall(r"^import\s+YM\.([\w.]+)", data[p], re.M))
    check(len(seen) == 5399, "literal import reachability")
    unpacking(data, seen)
    pat = re.compile(r"\.ideals\b|\b(?:invariant_scalar|bilinear_real)\b")
    expected = {
        "Gauge/Casimir": [30,99,118,142],
        "Next/STATIONARY/Joint/OnShell": [85,99],
        "Next/STATIONARY/Films/LeadingRay": [408],
        "Next/MAXWELL/Simple": [46,72],
        "Push/FINITE_DETECTION/NoLinear": [35],
        "Push/LOOP_COEFFICIENT/Color": [37,76],
        "Push/STRESS_FLUX/Color": [42,68,75,86],
        "Extra/WEAK_SCALING_ACTLAW/Color": [30,67],
        "UVNext/FREE_STRESS_CERTIFICATE/Color": [42,90],
        "AnalyticBridge/VERIFIED_RESET_STEP/Projection": [39],
    }
    got = {p: [i for i, t in enumerate(data[p].splitlines(), 1) if pat.search(t)]
           for p in seen if pat.search(data[p])}
    check(got == expected, f"unexpected primitive locations {got}")
    probes = {
        "FullVolume/Scalar": {26:"h.1"},
        "Extra/MULTISOURCE_TRAJECTORIES/Collision": {39:"h.1"},
        "FullVolume/Stage/Radars": {74:"lemma radars",75:"∀ D: Rolls",76:"Release.base"},
        "FullVolume/Stage/Trading": {22:"theorem company",23:".halo=500",33:"Sheltered"},
        "PCalc/Loop": {110:"kinetic N m"},
        "RG/History": {114:"driftSmall"},
        "FullVolume/C/Ribbon": {30:"structure Chord",40:"lemma acquires",44:"abbrev Flight"},
        "FullVolume/Rise/Yes": {47:"structure Purch",51:"lemma sunsets",77:"lemma quotes"},
        "FullVolume/Rise/Lemon": {26:"lemma speaks",34:"lemma columns"},
        "FullVolume/Table/Whiz": {30:"lemma at_top",42:"structure Circle",50:"lemma cycle",70:"lemma instruct"},
        "FullVolume/Table/Vola": {35:"lemma register",49:"lemma passage"},
        "FullVolume/Table/Aces": {42:"lemma espy",48:"lemma income"},
        "FullVolume/Orbit/Stardust": {33:"lemma gloss",52:"lemma savory",65:"lemma staff"},
        "FullVolume/Gain/Rate": {50:"lemma jingle",78:"lemma termsN",82:"lemma incomeP",94:"lemma ticket"},
        "FullVolume/Gain/Motion": {26:"lemma bootN",29:"lemma bootP",34:"lemma bootD"},
        "FullVolume/Table/Atlas": {20:"abbrev normedWidth",24:"def fromLambda"},
        "FullVolume/Amp/Shelf": {10:"structure Pulse",18:"def glint"},
    }
    for p, ps in probes.items():
        check(p in seen, f"import reachability {p}")
        for index, target in ps.items():
            check(target in data[p].splitlines()[index-1], f"location {p}:{index}")
    print(f"Verified {len(names)} YM files, {len(seen)} modules reachable by literal imports, "
          f"{sum(map(len,got.values()))} primitive locations, {sum(map(len,probes.values()))} other probes.")

