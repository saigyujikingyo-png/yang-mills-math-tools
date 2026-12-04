"""Cold replay of the two-moment bounds, stencils and signed Wilson rows."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path, PurePosixPath
import subprocess
import sys
import tempfile
from zipfile import ZipFile

import aperture
import moments
import readout

HERE = Path(__file__).resolve().parent
UPSTREAM = HERE.parent / "cone-shear.zip"
ORIGINAL_HASH = "20e8015a0ef8750bcc8fc4457d0faf33558b694837310d9e6f552c58fd9c1b09"
FIELDS_HASH = "e77193e5acc4f4f6011e7cb410d0004680615b4ec67046696e625078be47c9b3"


def verify_lean():
    code = (HERE/"TwoScale.lean").read_text()
    names = [s.split()[1] for s in code.splitlines() if s.startswith("theorem ")]
    assert len(names) == 13
    inp = code+"".join("\n#print axioms TwoScale."+name for name in names)
    log = subprocess.check_output(["lean","-DwarningAsError=true","--stdin"],cwd=HERE,
                                  input=inp,text=True)
    assert "sorryAx" not in log and "Lean.ofReduceBool" not in log


def compare(new, recorded):
    if isinstance(new,dict):
        assert new.keys() == recorded.keys()
        for k,v in new.items():
            compare(v, recorded[k])
    elif isinstance(new,(list,tuple)):
        assert len(new) == len(recorded)
        for x,y in zip(new,recorded):
            compare(x,y)
    elif isinstance(new,float):
        assert math.isclose(new,recorded,rel_tol=2e-13,abs_tol=1e-36),(new,recorded)
    else:
        assert new == recorded,(new,recorded)


def run(args):
    assert sha256(UPSTREAM.read_bytes()).hexdigest()==ORIGINAL_HASH
    assert sha256((HERE/"two-h.npz").read_bytes()).hexdigest()==FIELDS_HASH
    with tempfile.TemporaryDirectory(prefix="shear-two-scale-verify-") as tmp:
        root = Path(tmp)
        with ZipFile(UPSTREAM) as archive:
            names = archive.namelist()
            assert len(names)==len(set(names))==124 and archive.testzip() is None
            assert all(not PurePosixPath(n).is_absolute() and ".." not in PurePosixPath(n).parts for n in names)
            archive.extractall(root)
        if args.upstream:
            subprocess.run([sys.executable,"-B",str(root/"replay-all.py")],cwd=root,check=True)
        result = dict(moments=moments.calculate(root),aperture=aperture.calculate(),
                      thermal=readout.calculate(root))
        store = HERE/"report.json"
        if args.record:
            with store.open("x") as f:
                json.dump(result,f,indent=2,allow_nan=False)
                f.write("\n")
        else:
            compare(result,json.loads(store.read_text()))
        if args.seeds:
            import measure
            out = root/"new.npz"
            measure.generate(root,out,args.jobs)
            assert out.read_bytes()==(HERE/"two-h.npz").read_bytes()
    if args.lean:
        verify_lean()
    enabled = [n for n in ("lean","upstream","seeds") if getattr(args,n)]
    print("Verified two-moment optimum, dyadic W2 criterion, fixed-aperture bounds, Maxwell witness, "
          "and 20 signed rows from 64 Wilson chains.",*enabled)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean",action="store_true",help="also check 13 rational certificates")
    parser.add_argument("--seeds",action="store_true",help="rerun all original streams with the extended observer")
    parser.add_argument("--upstream",action="store_true",help="repeat the eight upstream audits")
    parser.add_argument("--record",action="store_true",help="create the numerical report once")
    parser.add_argument("--jobs",type=int,default=4)
    opts = parser.parse_args()
    if opts.jobs < 1:
        parser.error("jobs must be positive")
    run(opts)
