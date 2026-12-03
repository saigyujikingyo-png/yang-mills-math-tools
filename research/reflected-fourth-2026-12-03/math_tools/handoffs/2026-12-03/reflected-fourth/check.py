"""Read-only verification. Replays use transient builds only."""
import argparse
from hashlib import sha256
import json,math,re,subprocess
from measure import HERE,ROOT,OLD
import analysis,certify,controls


def equal(x,y):
    if isinstance(x,dict):
        assert set(x)==set(y)
        for k in x:equal(x[k],y[k])
    elif isinstance(x,list):
        assert len(x)==len(y)
        for a,b in zip(x,y):equal(a,b)
    elif isinstance(x,str):assert x==y
    else:assert math.isclose(x,y,rel_tol=1e-9,abs_tol=1e-12),(x,y)


def main():
    assert __debug__
    p=argparse.ArgumentParser()
    for s in ("lean","fixture","replay"):p.add_argument("--"+s,action="store_true")
    p.add_argument("--jobs",type=int,default=4)
    a=p.parse_args()
    assert a.jobs>0
    lines=(HERE/"inputs.sha256").read_text().splitlines()
    for line in lines:
        h,f=line.split("  ",1)
        assert sha256((ROOT/f).read_bytes()).hexdigest()==h,f
    print(len(lines),"inputs matched")
    c=json.loads((HERE/"card.json").read_text())
    for s in c["code"]+c["notes"]:assert (ROOT/s).is_file(),s
    assert certify.run()==json.loads((HERE/"certificates.json").read_text())
    assert controls.run()==json.loads((HERE/"controls.json").read_text())
    print("14 Bernstein polynomials, 64 coupled purity intervals, 864 reflected trace controls")
    r=analysis.report()
    equal(r,json.loads((HERE/"report.json").read_text()))
    print("192 x 96 original short cycles plus two boxes with 48 x 64 outer fields")
    print("alternating gain",r["h_equals_a"]["gain"])
    for L,v in r["h_equals_4a"].items():
        assert v["old_intervals"]==json.loads((OLD/"bridge-analysis.json").read_text())["boxes"][L]["interval"]
        print("box",L,"kept intervals",v["old_intervals"],"45 pairs, delayed",v["filters"]["off2"]["delayed"]["averaged_squares"])
    if a.lean:
        src=(HERE/"Reflected.lean").read_text()
        names=re.findall(r"^theorem (\w+)",src,re.M)
        assert len(names)==16
        src+="".join("\n#print axioms ReflectedFourth."+s for s in names)+"\n"
        z=subprocess.run(["lean","--stdin"],text=True,input=src,capture_output=True)
        assert z.returncode==0 and "sorryAx" not in z.stdout+z.stderr,z.stdout+z.stderr
        assert all("ReflectedFourth."+s in z.stdout for s in names)
        print("16 arithmetic lemmas checked, no sorryAx")
    if a.fixture:
        import fixture
        fixture.run()
    if a.replay:
        import cyclic,orbit,refresh
        cyclic.sample(a.jobs)
        # The extension replays all 149 original columns and the 108 square cross terms.
        orbit.sample(a.jobs)
        refresh.sample(a.jobs)
    print("OK")


if __name__=="__main__":main()
