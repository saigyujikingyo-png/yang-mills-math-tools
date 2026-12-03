"""Read-only replay. Default verification and all new results use the Python standard library."""
from fractions import Fraction as F
import argparse, hashlib, json, math, re, subprocess, sys, tempfile
from pathlib import Path
from zipfile import ZipFile
import bridge, floors, more, match, caps, rotation, pilot
from floors import HERE, ROOT

UP="ec2650070d556afcd8cc632beb84afd46fe1f245040ea60e26707344077436d1"
ARCHIVE=HERE.parent/"slow-bridge-transfer"
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def series(n,x):
    # Factor out (x/2)^n/n! from I_n(x).
    q=x*x/4
    a=s=F(1)
    for i in range(1,27):
        a*=q/(i*(i+n));s+=a
    r=q/(27*(27+n))
    return s,s+a*r/(1-r)

def frequency_check():
    checks=0
    for x in (F("2.299188"),F("2.510363")):
        c,C=floors.constants(x)
        assert C==4/x+x/6+2
        for j in range(257):
            lo,hi=series(j+1,x)
            a,b=series(j+2,x)
            assert 1<2*(j+2)/x*lo/b<=2*(j+2)/x*hi/a<4/x+x/6+2*j*(j+2)/(3*x)
            checks+=1
    return checks

def confirm_prior():
    q=json.loads((ARCHIVE/"neutral.json").read_text())
    assert [q[k]["neutral_lower_billionths"] for k in ("3","6")]==[663819475,625738540]
    assert sum(q[k]["saved_rows"] for k in q)==98304
    out=subprocess.check_output([sys.executable,"-B",ROOT/"scalar/shear_omitted_floor.py"])
    assert out==(HERE.parent/"omitted-floor/shear_omitted_floor.json").read_bytes()
    assert json.loads(out)["lists_checked"]==121164

def numeric():
    # Optional symmetric pencil test with two distinct, noncommuting multiplicity blocks.
    import numpy as np
    rng=np.random.default_rng(918237078)
    for _ in range(128):
        x=rng.normal(size=(2,2))
        y=rng.normal(size=(2,2))
        L=np.eye(2)+3*x@x.T
        H=y@y.T
        H*=.25/np.linalg.eigvalsh(H)[1]
        A=(L+H)/2
        R=(L-H)/2
        K=R.T@R
        assert np.linalg.eigvalsh(K-.225*A)[0]>-1e-9
        W=np.kron(np.eye(2),A)
        W2=np.kron(np.eye(2),A@A+K)
        G=np.linalg.qr(rng.normal(size=(4,4)))[0]@np.diag([.1,1,2,3.1])
        F=G.T@W@G
        pencil=np.block([[G.T@W2@G-.2*F,F],[F,G.T@G]])
        assert np.linalg.eigvalsh(pencil).min()>-1e-9
    print("128 noncommuting doublet blocks, unwhitened 8 by 8 tests")

def replay(data):
    sys.path.insert(0,str(ARCHIVE))
    import neutral_replay
    neutral_replay.DATA=data
    ref=json.loads((ARCHIVE/"neutral.json").read_text())
    rows=neutral_replay.report()
    for k in ("3","6"):
        assert rows[k].keys()==ref[k].keys()
        for t in ref[k]:
            assert math.isclose(rows[k][t],ref[k][t],abs_tol=1e-10,rel_tol=1e-10),(t,k)
    print("32 neutral ladders, 98304 rows refitted independently by box")

def replay_zip(p):
    assert digest(p)==UP,"Expected the fixed original slow-bridge-transfer release"
    with ZipFile(p) as arc,tempfile.TemporaryDirectory() as tmp:
        # Only data, no downloaded module is executed.
        base=Path(tmp)
        for L in (3,6):
            for name in [f"l{L}.json"]+[f"l{L}/ladder{i:02d}.txt.gz" for i in range(16)]:
                f=base/name;f.parent.mkdir(parents=True,exist_ok=True)
                f.write_bytes(arc.read("scalar/mixed_paired_center_sewn_data/"+name))
        replay(base)

def main():
    if not __debug__:raise RuntimeError("Assertions must be enabled")
    p=argparse.ArgumentParser()
    for s in ("lean","numeric","replay"):p.add_argument("--"+s,action="store_true")
    p.add_argument("--archive",type=Path)
    a=p.parse_args()
    lines=(HERE/"inputs.sha256").read_text().splitlines()
    for line in lines:
        z,f=line.split("  ",1)
        assert digest(ROOT/f)==z,f
    card=json.loads((HERE/"card.json").read_text())
    for f in card["notes"]+card["code"]:assert (ROOT/f).is_file()
    confirm_prior()
    assert floors.report()==json.loads((HERE/"floors.json").read_text())
    assert bridge.report()==json.loads((HERE/"bridge.json").read_text())
    assert more.report()==json.loads((HERE/"more.json").read_text())
    assert match.check()==720
    assert caps.report()==json.loads((HERE/"caps.json").read_text())
    assert rotation.report()==json.loads((HERE/"rotation.json").read_text())
    pilot.verify()
    print("729 reciprocal laws, 14810 slow-spectrum controls, 20 raw streams and 12800 diagnostic rows")
    print("16384 order bounds, 720 ruler searches, 768 angles, 4608 prefix brackets, 1536 circle tests, 5 crystals, extra bond and moment guards")
    print(len(lines),"hashes, 121164 earlier lists, both volume floors and 18513 two-atom checks")
    print(frequency_check(),"rigorous Bessel-ratio enclosures")
    if a.lean:
        src=(HERE/"Third.lean").read_text()
        names=re.findall(r"^theorem (\w+)",src,flags=re.M)
        assert len(names)==36 and "sorry" not in src
        src+="".join("\n#print axioms WilsonThird."+s for s in names)+"\n"
        r=subprocess.run(["lean","--stdin"],text=True,input=src,capture_output=True)
        assert r.returncode==0 and "sorryAx" not in r.stdout+r.stderr,r.stdout+r.stderr
        assert all("WilsonThird."+n in r.stdout for n in names)
        print("36 arithmetic lemmas without sorryAx")
    if a.numeric:
        numeric()
        import seam
        seam.audit()
    if a.archive:replay_zip(a.archive)
    elif a.replay:replay(ROOT/"scalar/mixed_paired_center_sewn_data")
    print("OK")

if __name__=="__main__":main()
