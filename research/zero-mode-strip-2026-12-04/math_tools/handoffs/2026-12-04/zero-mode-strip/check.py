"""Read-only end-to-end verification of the zero-mode strip card."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile
from scipy.stats import t as student
import exact

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]

def short_circles():
    with TemporaryDirectory() as td:
        with ZipFile(HERE.parent/"denom48"/"historical-purity.zip") as z:
            assert set(z.namelist())=={"upstream.py","purity-ladders.zip","purity-design.json"}
            z.extractall(td)
        raw=subprocess.check_output([sys.executable,"-B","-c",
            "import json,upstream; print(json.dumps(upstream.purity()))"],cwd=td,text=True)
        result=json.loads(raw)
    sys.path.insert(0,str(ROOT))
    from scalar.mixed_paired_expansion import read
    from scalar.mixed_paired_sewn import inspect
    fit=inspect([read("sewn", i) for i in range(16)],ten_step_character=False)
    six=math.exp(fit["log_ratio"]-student.isf(.015,15)*fit["se_working"])
    assert ".583473" in raw and .675653956<six<.675653958
    assert fit["min_trips_per_label"]==0
    print("Original pure-circle ladders, four",result,"six",six)

def lean():
    src=(HERE/"ZeroModeStrip.lean").read_text()
    names=re.findall(r"^theorem (\w+)",src,re.M)
    assert len(names)==12
    r=subprocess.run(["lean","-DwarningAsError=true","--stdin"],input=src+"\n"+
        "\n".join("#print axioms ZeroModeStrip."+s for s in names),
        cwd=ROOT/"math_tools/lean",capture_output=True,text=True)
    if r.returncode or "sorryAx" in r.stdout+r.stderr:raise RuntimeError(r.stdout+r.stderr)
    print("Lean scalar statements",len(names))

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full",action="store_true")
    cli.add_argument("--lean",action="store_true")
    args=cli.parse_args()
    if not __debug__:raise RuntimeError("enable Python assertions")
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest,name=line.split("  ",1)
        assert sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    subprocess.run([sys.executable,"-B",str(HERE/"analyze.py")],check=True)
    exact.main()
    if args.full:short_circles()
    if args.lean:lean()
    print("Frozen width-one study, true endpoints ell >=96 and >=144, both volumes reproduced")

if __name__=="__main__":main()
