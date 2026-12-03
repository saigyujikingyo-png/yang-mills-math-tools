"""Exact checks for spatial fits and buffered time losses."""
import argparse
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def solve(a, b):
    rows = [list(map(F, row)) + [F(x)] for row, x in zip(a, b)]
    for j in range(len(rows)):
        pivot = rows[j][j]
        assert pivot > 0
        rows[j] = [x / pivot for x in rows[j]]
        for i in range(len(rows)):
            if i != j:
                t = rows[i][j]
                rows[i] = [x - t * y for x, y in zip(rows[i], rows[j])]
    return [row[-1] for row in rows]


def fit(gram, b, subset):
    a = [[gram[i][j] for j in subset] for i in subset]
    y = [b[i] for i in subset]
    return sum(x * t for x, t in zip(y, solve(a, y)))


def aperture():
    count = 0
    for size in (4, 6, 8):
        sites = list(range(size))
        for m, M in ((F(1), F(1)), (F(1, 4), F(7)), (F(1), F(8424))):
            for zero, other in ((m, M), (M, m)):
                G = [[other*(i == j)+(zero-other)/size for j in sites] for i in sites]
                for n in range(1, size+1):
                    tau = F(n, size)
                    subset = sites[:n]
                    actual = fit(G, [1]*size, subset) / fit(G, [1]*size, sites)
                    assert actual == zero*tau/(zero*tau+other*(1-tau))
                    data = [((i*7+3) % 11)-4 for i in sites]
                    whole = fit(G, data, sites)
                    summed = sum(fit(G, data, [(i+s) % size for i in subset]) for s in sites)/n
                    assert m/M*whole <= summed <= M/m*whole
                    count += 1
    return count


def smooth():
    count = 0
    for nodes, b, v in (([F(1,7),F(3,4),F(99,100)],[3,-2,4],[-2,5,3]),
                        ([F(0),F(9,16),F(7,8)],[1,3,-4],[3,-2,6])):
        gram = sum((1-x*x)*p*p for x,p in zip(nodes,b))
        price = sum(F(p*p)/(1-x) for x,p in zip(nodes,b))/gram
        norm = sum(q*q for q in v)
        for j in (1, 2, 4, 7, 23):
            for m in (1, 2, 5, 9):
                old = sum(sum(q*p*(1-x*x)*x**(j+i) for x,p,q in zip(nodes,b,v))**2/gram for i in range(m))
                rhs = sum(q*q*x**(2*j)*(1-x**(2*m))*(1-x)*(1-x*x) for x,q in zip(nodes,v))
                assert old <= price*rhs <= 2*price*norm*F(j,j+1)**(2*j)/(j+1)**2
                for k in (1, 3, 8, 19):
                    C = sum(p*p*sum(x**i for i in range(k)) for x,p in zip(nodes,b))/gram
                    assert old <= 2*C*(F(1,(j+1)**2)+F(1,k*(2*j+1)))*norm
                    count += 1
    for j in (2,3,7,32,256):
        s = 1-F(1,j)
        C = (1-s**j)/((1-s)*(1-s**2))
        assert j**2/ F(4) <= C <= j**2
        assert s**(2*j)*(1-s**(2*j)) >= F(1,32)
    return count


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--full', action='store_true')
    parser.add_argument('--lean', action='store_true')
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        raise ValueError('enable assertions')
    report = {'aperture': aperture(), 'smooth': smooth(),
              'single_shear_price': 200*994555*81//2, 'two_shear_price': 400*994555*81}
    path = HERE/'report.json'
    if args.write:
        path.write_text(json.dumps(report, indent=2)+'\n')
    assert report == json.loads(path.read_text())
    print(report)
    if args.lean:
        raw = (HERE/'Rest.lean').read_text()
        names = re.findall(r'^theorem (\w+)', raw, re.M)
        proc = subprocess.run(['lean','-DwarningAsError=true','--stdin'],cwd=ROOT/'math_tools/lean',
                              input=raw+''.join('#print axioms Rest32.'+name+'\n' for name in names),
                              capture_output=True,text=True)
        if proc.returncode:
            raise RuntimeError(proc.stdout+proc.stderr)
        assert names and 'sorryAx' not in proc.stdout
        assert all('Rest32.'+name in proc.stdout for name in names)
        print(len(names),'Lean scalar checks')
    if args.full:
        for line in (HERE/'inputs.sha256').read_text().splitlines():
            digest, name = line.split(maxsplit=1)
            assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == digest, name
        checks = json.loads((HERE/'replays.json').read_text())
        for command in checks:
            subprocess.run([sys.executable,'-B',*command],cwd=ROOT,check=True)


if __name__ == '__main__':
    main()
