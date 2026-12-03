"""Verify the local-wall release offline, optionally returning to the full upstream frames."""
from pathlib import Path
from hashlib import sha256
import argparse, json, math, os, subprocess, sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
HASHES={
    "axis_chains.npz":"60e56ff34c5ea59fc3187c6eef09953db84e327ec499434d367bbae75028aa5f",
    "contrast_chains.npz":"a2df4d0358fde21fe1bf80cd6992ff158b13140235d5ab5cd45349b5c8334d63"
}


def compare(x,y):
    if isinstance(x,dict):
        assert set(x)==set(y)
        for k in x:
            compare(x[k],y[k])
    elif isinstance(x,list):
        assert len(x)==len(y)
        for a,b in zip(x,y):
            compare(a,b)
    elif isinstance(x,float):
        assert math.isclose(x,y,rel_tol=2e-11,abs_tol=1e-29),(x,y)
    else:
        assert x==y,(x,y)


def verify(sources=None,lean=False):
    os.environ["OPENBLAS_NUM_THREADS"]="1"
    for f,h in HASHES.items():
        assert sha256((HERE/f).read_bytes()).hexdigest()==h
    reports=[]
    for module,args,f in (("shear_exchange_energy",[],"exchange-energy/shear_exchange_energy.json"),
                          ("shear_cyclic_gain",[],"joint-field/cyclic-controls.json"),
                          ("shear_bridge_purity",["controls"],"joint-field/purity-controls.json")):
        output=subprocess.check_output([sys.executable,"-B","-m","scalar."+module,*args],cwd=ROOT)
        assert output==(HERE.parent/f).read_bytes(),module
        reports.append(f)
    for name in ("exchange","predict","su2","axes","fractions_audit"):
        args=[sys.executable,"-B",str(HERE/(name+".py"))]
        if sources and name in ("axes","fractions_audit"):
            args+=["--sources",str(sources.resolve())]
        got=json.loads(subprocess.check_output(args,cwd=ROOT))
        ref=json.loads((HERE/(name+".json")).read_text())
        if name=="su2":
            assert max(got.pop("max_errors"))<2e-11
            ref.pop("max_errors")
        compare(ref,got)
        reports.append(name+".json")
    if lean:
        subprocess.run(["lean","-DwarningAsError=true",str(HERE/"Wall.lean")],cwd=ROOT,check=True)
    return dict(checked=reports,verified_inputs=len(HASHES),full_sources=bool(sources),
                lean=(HERE/"Wall.lean").read_text().count("theorem ") if lean else 0)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--sources",type=Path)
    ap.add_argument("--lean",action="store_true")
    opt=ap.parse_args()
    print(json.dumps(verify(opt.sources,opt.lean)))
