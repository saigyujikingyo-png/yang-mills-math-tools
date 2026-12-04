"""Cold verification of the analytic constants, genuine endpoint rows, and frozen design."""
import argparse
from hashlib import sha256
import json
from math import isclose
from pathlib import Path, PurePosixPath
import subprocess
import sys
import tempfile
from zipfile import ZipFile

import numpy as np
import algebra
import derivatives
import measure
import rows

HERE = Path(__file__).resolve().parent
PINS={"frames.npz":"bd61dd73c9ab45c690185e373e6876f29e31f58af0a88fbcecc63b82809209c6",
      "anchors.npz":"f9d640acec5c44621734c789a023ce9e654c97b804fac3b2c579adb1ace1d8bf",
      "design.json":"b812f052d357d92dc1ea2c0275583319af54880d16f8be0a223635246ed5ddbc"}

def compare(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k,v in a.items():
            compare(v,b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):
            compare(x,y)
    elif isinstance(a,float):
        assert isclose(a,b,rel_tol=4e-12,abs_tol=2e-20),(a,b)
    else:
        assert a==b,(a,b)

def check_upstream(run):
    contact=HERE.parent/"reciprocal-shear/CONTACT.md"
    assert sha256(contact.read_bytes()).hexdigest()=="6e0bfff9b2661012e7f458bfce5da84a9cf3c5117e32e1a76af0fcdcf2f83fe9"
    six=HERE.parent/"innovation41/frames.npz"
    assert sha256(six.read_bytes()).hexdigest()=="988b0d382b427000b3c054ba6273156ba5abc0b77f30654fc693f884d83aafc8"
    archive=HERE.parent/"buffered-shear.zip"
    assert sha256(archive.read_bytes()).hexdigest()=="3f54ae4fe990adb2371188b54c9f06d263c6f266ace04bf69239315e529bc8c8"
    prefix="math_tools/handoffs/2026-12-04/measure44/"
    from io import BytesIO
    with ZipFile(archive) as z:
        names=z.namelist()
        assert len(names)==len(set(names))==61 and z.testzip() is None
        assert all(not PurePosixPath(n).is_absolute() and ".." not in PurePosixPath(n).parts for n in names)
        for name,pin in measure.PINS.items():
            data=z.read(prefix+name)
            assert sha256(data).hexdigest()==pin and data==(measure.SRC/name).read_bytes()
        with np.load(BytesIO(z.read(prefix+"frames.npz"))) as src, np.load(HERE/"anchors.npz") as anc:
            np.testing.assert_array_equal(anc["four"],src["frames"][:8,:12])
        with np.load(six) as src, np.load(HERE/"anchors.npz") as anc:
            np.testing.assert_array_equal(anc["six_ids"],src["frames"][1,:8,:12,52:54])
        if run:
            with tempfile.TemporaryDirectory() as work:
                z.extractall(work)
                subprocess.run([sys.executable,"-B","replay-all.py"],cwd=work,check=True)

def main(a):
    for name,h in PINS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==h
    check_upstream(a.upstream)
    with np.load(HERE/"frames.npz",allow_pickle=False) as data:
        measure.audit(data["frames"])
    result={"filters":algebra.filter_tests(),"endpoints":algebra.endpoint_tests(),
            "quaternion_coordinate_checks":derivatives.test(),"rational_true_bridge_checks":algebra.joint_checks(),
            "long_arm_4":algebra.long_endpoint(),"near":rows.analyze(HERE/"frames.npz")}
    target=HERE/"report.json"
    if a.record:
        with target.open("x") as writer:
            json.dump(result,writer,indent=2,allow_nan=False)
            writer.write("\n")
    else:
        compare(result,json.loads(target.read_text()))
    if a.lean:
        code=(HERE/"FejerWinding.lean").read_text()
        names=[line.split()[1] for line in code.splitlines() if line.startswith("theorem ")]
        assert len(names)==16
        content=code+"".join("\n#print axioms FejerWinding."+n for n in names)
        log=subprocess.check_output(["lean","-DwarningAsError=true","--stdin"],input=content,cwd=HERE,text=True)
        assert "sorryAx" not in log and "Lean.ofReduceBool" not in log
    if a.seeds:
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run([sys.executable,"-B",str(HERE/"measure.py"),str(Path(tmp)/"run"),
                            "--jobs",str(a.jobs)],check=True)
    print("Verified the complete cube variance and inverse-step Fejer costs, true signed endpoint and scan rows, and separate 4/6 provenance.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record",action="store_true")
    p.add_argument("--upstream",action="store_true")
    p.add_argument("--lean",action="store_true")
    p.add_argument("--seeds",action="store_true")
    p.add_argument("--jobs",type=int,choices=range(1,17),default=6)
    main(p.parse_args())
