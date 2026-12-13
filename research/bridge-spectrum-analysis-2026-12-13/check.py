"""Read-only replay. Use Python 3.11+ and leave assertions enabled."""
import sys
sys.dont_write_bytecode=True
if not __debug__:
    raise SystemExit("Assertions disabled: run python3 -B check.py without -O")
import argparse
import hashlib
import os
from fractions import Fraction as F
import json
import math
from pathlib import Path
import re
import subprocess

for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
ROOT=Path(__file__).resolve().parent


def read(path):
    return json.loads((ROOT/path).read_text(encoding='utf-8'))


def verify_content():
    rows=(ROOT/"SHA256SUMS").read_text().splitlines()
    seen=set()
    for line in rows:
        digest,name=line.split("  ")
        assert re.fullmatch(r"[a-f0-9]{64}",digest)
        assert name not in seen and name==Path(name).name
        seen.add(name)
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    from bundle import FILES
    assert seen==set(FILES)
    for m in seen:
        if m.endswith(".md"):
            data=(ROOT/m).read_text(encoding="utf-8")
            for url in re.findall(r"\]\(([^)]+)\)",data):
                if "://" not in url and not url.startswith("#"):
                    assert url.partition('#')[0] in seen,(m,url)
    card=read('card.json')
    assert read('catalog.json')['cards']['bridge-spectrum-analysis']==card
    for key in ['next_step','skeptic','falsifiers','reproduce']:
        assert card[key]
    for key in ['notes','code','data']:
        for name in card[key]:
            assert Path(name).name in seen
    return len(seen)


def tail_rows(full):
    import harmonic as h
    rows=[]
    for v in ['2.299188','2.510363','8','64','128']:
        b=F(v)
        j=h.choose(b,12)
        t=h.global_tail(b,12,j)
        assert t[1]<F(1,10**14)
        fixed=h.global_tail(b,12,23)
        row=dict(beta=v,degree=j,whole=h.decimal_upper(t[1]),
                 at_23=h.decimal_upper(fixed[1]) if fixed else None)
        rows.append(row)
    assert [r["degree"] for r in rows]==[20,21,41,181,327]
    if full:
        for row in rows[-2:]:
            b=F(row["beta"])
            e=(1,0,0,0)
            (lo,hi),stats=h.adapt(b,12,(6*b,0,0,0),(-6*b,0,0,0),b,e,e,1)
            assert (hi-lo)*48*b*b*12**6<F(1,10**14)
            row["opposite"]=stats
    return rows


def core(archive_dir=None):
    import matching,barrier,odd,gate,overlap,window,boundcore,archive,capacity,tangent
    tests=dict(tangent=tangent.verify(),tensor=capacity.verify(),matching=matching.verify(),barrier=barrier.verify(),odd=odd.verify(),
               overlap=overlap.verify(),window=window.verify(),gate=gate.verify(),
               synthetic=gate.solve(read("example.json")),
               envelopes=[boundcore.enclosure(w) for w in read("witnesses.json")],
               archived=archive.check(archive_dir))
    assert all(0<=a<=b<=10**15 and b-a<1000 for a,b in tests['envelopes'])
    assert tangent.solve(read('tangent-example.json'))==tests['tangent']['example']
    return tests


def run_full():
    import audit,bands,decimate,envelope,quaternion,q8report
    # The numerical tests always check the inequalities. Some rotated bases
    # depend on the LAPACK eigenspace choice, so omit their gauges from snapshots.
    numeric=decimate.verify()
    for r in numeric['wilson']:
        assert 0<=r["lower_purity"]<=r["full_purity"]+1e-9
    example=[[r["dimension"],r["beta"],r["full_purity"]] for r in numeric.pop("wilson")]
    small=quaternion.verify()
    full=q8report.verify()
    for s,p in zip(small,full,strict=True):
        assert s['Z16']==p['Z16'] and s['b']==p['b']
        for r in s["rows"]:
            assert r["certified"]<=r["adaptive"]<=r["two"]<=r["exact"]
    assert small[1]["rows"][-1]["adaptive"]*9<5*10**10
    assert small[1]["rows"][-1]["two"]*9>5*10**10
    return dict(alternative=audit.verify(),bands=bands.verify(),decimate=numeric,
                one_site_diagnostics=example,quaternion=small,reports=full,
                discovery=envelope.verify(search=True))


def compare(a,b):
    if isinstance(b,dict):
        assert set(a)==set(b)
        for k in b:
            compare(a[k],b[k])
    elif isinstance(b,list):
        for x,y in zip(a,b,strict=True):
            compare(x,y)
    elif type(b) is float:
        assert math.isfinite(a) and math.isclose(a,b,rel_tol=1.e-8,abs_tol=1.e-10),(a,b)
    else:
        assert type(a)==type(b) and a==b,(a,b)


def lean():
    source=(ROOT/"Scalars.lean").read_text()
    assert not re.search(r"\b(sorry|admit|axiom|native_decide)\b",source)
    p=subprocess.run(["lean","Scalars.lean"],cwd=ROOT,capture_output=True,text=True)
    if p.returncode or "sorryAx" in p.stdout:
        raise RuntimeError(p.stdout+p.stderr)
    return len(re.findall(r"^theorem ",source,re.M))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true',help='also run independent integration and NumPy tests')
    parser.add_argument('--lean',action='store_true',help='also check the pinned Lean scalar statements')
    parser.add_argument('--archive',type=Path,help='independently re-extract all pins from the 16 .f32 files')
    parser.add_argument('--emit',action='store_true',help='emit the computed snapshot only, before packaging')
    args=parser.parse_args()
    total=verify_content() if not args.emit else None
    data=core(args.archive)
    data["tails"]=tail_rows(args.full)
    if args.full:
        data["extended"]=run_full()
    data=json.loads(json.dumps(data,allow_nan=False))
    if args.emit:
        print(json.dumps(data,ensure_ascii=False,sort_keys=True,indent=1,allow_nan=False))
        return
    expected=read("REPORT.json")
    if not args.full:
        expected.pop("extended")
        for name in expected["tails"]:
            name.pop("opposite",None)
    compare(data,expected)
    print(f"PASS core, {total} digests, 16 pin rows, 12 minimax envelopes, 560 tangent and 243 positive matrix checks")
    if args.archive:
        print("PASS recomputed pins and raw archive digest")
    if args.full:
        print("PASS full, two lattice sums, two kernel algorithms, 378 band and 270 disk checks")
    if args.lean:
        print(f"PASS {lean()} Lean scalar theorems")


if __name__=='__main__':
    main()
