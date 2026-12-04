"""Rebuild the cut products, old bounds, finite tests and standalone algebra."""
import argparse
from contextlib import redirect_stdout
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from io import StringIO
import json
from pathlib import Path
import subprocess

import numpy as np

import analysis
import geometry
import history
import neighbors
import pins

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]


def independent_cuts(raw,pack):
    local=raw[...,22:46].reshape(*raw.shape[:-1],4,2,3)
    remote=raw[...,46:70].reshape(*raw.shape[:-1],4,2,3)
    arms=raw[...,70:].reshape(*raw.shape[:-1],4,3)
    for i in range(3):
        for j in range(3):
            def check(key,a):
                np.testing.assert_allclose(pack[key][...,i,j],a,rtol=2e-13,atol=1e-15)
            for which,name in enumerate(("C_local","C")):
                cross=sum(local[...,s,which,i]*remote[...,r,d,j]
                          for s in range(4) for r in range(4) for d in range(2))/32
                check(name,cross)
            check("W",raw[...,4+i]*raw[...,4+j])
            check("H",sum(arms[...,s,i]*arms[...,r,j] for s in range(4) for r in range(4) if r!=s)/12)
            check("D",sum(remote[...,r,0,i]*remote[...,s,1,j]+remote[...,r,0,j]*remote[...,s,1,i]
                          for s in range(4) for r in range(4))/32)
    ids=set(map(tuple,raw[:,:,:,0,2:4].reshape(-1,2)))
    for path,key,cols in (("physical39-measure/frames.npz","frames",slice(58,60)),
                           ("paired-prefix/source.npz","frames",slice(-2,None)),
                           ("old-plane-strata/raw.npz","cuts",slice(27,29))):
        with np.load(HERE.parent/path,allow_pickle=False) as data:
            a=data[key]
            if key=="cuts":a=a[:,:,:,0]
            old_ids=set(map(tuple,a[...,cols].reshape(-1,2)))
            assert len(old_ids)>0 and not ids.intersection(old_ids)


def verify(with_lean):
    manifest=json.loads((HERE/"inputs.json").read_text())
    for name,digest in manifest["files"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    for name,digest in manifest["outputs"].items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==digest,name
    with np.load(HERE/"raw.npz",allow_pickle=False) as a:raw=a["cuts"]
    report=json.loads((HERE/"report.json").read_text())
    assert analysis.build(raw)==report
    with np.load(HERE/"cuts.npz",allow_pickle=False) as archive:
        pack={k:archive[k] for k in archive.files}
    for k,v in analysis.moments(raw).items():np.testing.assert_array_equal(v,pack[k])
    independent_cuts(raw,pack)
    spec=spec_from_file_location("original_spatial_prediction",HERE.parent/"spatial-prediction/analyze.py")
    spatial=module_from_spec(spec);spec.loader.exec_module(spatial)
    with redirect_stdout(StringIO()):rebuilt=spatial.calculate()
    saved=json.loads((HERE.parent/"spatial-prediction/report.json").read_text())
    for side,values in rebuilt.items():
        for key,val in values.items():np.testing.assert_allclose(val,saved[side][key],atol=5e-13,rtol=1e-11)
    checks=dict(geometry=geometry.results(),history=history.certify(report),
                neighbors=neighbors.calculate(),two_pins=pins.verify_pins())
    assert checks==json.loads((HERE/"checks.json").read_text())
    if with_lean:
        source=(HERE/"BentShear.lean").read_text()
        theorems=[l.split()[1] for l in source.splitlines() if l.startswith("theorem ")]
        assert len(theorems)==11
        source+="".join("\n#print axioms BentShear."+n for n in theorems)
        log=subprocess.check_output(["lean","-DwarningAsError=true","--stdin"],cwd=HERE,input=source,text=True)
        assert "sorryAx" not in log and "Lean.ofReduceBool" not in log
    print("64 independent outer chains; 1280 fields; 15360 signed cuts; 74 nominal margins.")
    print("Explicit ordered arm costs, 104/110 signed constraints, 504 rational vertices, 64 action substitutions.")
    print("Both frozen third-direction gates include zero. Two real/complex neighbor lower bounds: .114/.320.")
    if with_lean:print("11 Lean scalar and counting claims passed.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--lean",action="store_true")
    verify(p.parse_args().lean)
