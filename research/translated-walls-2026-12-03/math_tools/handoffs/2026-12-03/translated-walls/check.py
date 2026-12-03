"""Self-contained, read-only checks. Compilation and replay use temporary storage."""
import argparse,json,sys,subprocess,re,math
from hashlib import sha256
import numpy as np
import orbit,local,audit,replay
from replay import ROOT,HERE

def compare(x,y):
    if isinstance(x,dict):
        assert x.keys()==y.keys()
        for k in x:compare(x[k],y[k])
    elif isinstance(x,list):
        assert len(x)==len(y)
        for a,b in zip(x,y):compare(a,b)
    elif isinstance(x,float):assert math.isclose(x,y,rel_tol=1e-9,abs_tol=1e-9),(x,y)
    else:assert x==y,(x,y)

def verify():
    if not __debug__:raise RuntimeError("Assertions must be enabled")
    parser=argparse.ArgumentParser()
    for t in ("lean","fixture","replay"):parser.add_argument("--"+t,action="store_true")
    parser.add_argument("--jobs",type=int,default=4)
    args=parser.parse_args()
    assert args.jobs>0
    q=(HERE/"inputs.sha256").read_text().splitlines()
    for row in q:
        h,f=row.split("  ",1)
        assert sha256((ROOT/f).read_bytes()).hexdigest()==h,f
    card=json.loads((HERE/"card.json").read_text())
    for p in card["notes"]+card["code"]:assert (ROOT/p).is_file()
    out=subprocess.check_output([sys.executable,"-B",ROOT/"scalar/shear_exchange_energy.py"])
    assert out==(HERE.parent/"exchange-energy/shear_exchange_energy.json").read_bytes()
    print(len(q),"hashes, fixed upstream report identical")
    ref=json.loads((HERE/"reference.json").read_text())
    with np.load(HERE/"strips.npz",allow_pickle=False) as z:
        x=np.ascontiguousarray(np.stack([z["reference4"],z["reference6"]]),dtype="<f8")
        assert x.shape==(2,16,5) and sha256(x.tobytes()).hexdigest()==ref["reference_sha256"]
    old=HERE.parent/"reflected-fourth/moments.npz"
    if old.is_file():
        assert sha256(old.read_bytes()).hexdigest()==ref["source_sha256"]
        with np.load(old,allow_pickle=False) as a:assert np.array_equal(a["frames"][:,:16,0,25:30],x)
    compare(audit.run(),json.loads((HERE/"controls.json").read_text()))
    print("16 curved boxes, 4 integrated stars, 1023 cut sums, 160 odd pencils, 4 rational pair laws")
    compare(local.data(),json.loads((HERE/"local.json").read_text()))
    compare(orbit.summarize(),json.loads((HERE/"orbits.json").read_text()))
    print("160 original time pairs, 32 local costs, 96 log-scale intervals")
    if args.fixture:
        assert audit.fixture()==144
        print("144 independent complex trace comparisons")
    if args.lean:
        src=(HERE/"Walls.lean").read_text()
        terms=re.findall(r"^theorem (\w+)",src,re.M)
        assert len(terms)==15 and "sorry" not in src
        src+="".join("\n#print axioms TranslatedWalls."+n for n in terms)+"\n"
        x=subprocess.run(["lean","--stdin"],input=src,capture_output=True,text=True)
        assert not x.returncode and "sorryAx" not in x.stdout+x.stderr,x.stdout+x.stderr
        assert all("TranslatedWalls."+s in x.stdout for s in terms)
        print("15 arithmetic lemmas, no sorryAx")
    if args.replay:replay.check(args.jobs)
    print("OK")

if __name__=="__main__":verify()
