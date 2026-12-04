"""Verify pinned raw observations, posterior bounds, finite-state controls and the stage report."""
import argparse
from hashlib import sha256
import json
import importlib.util
from math import isclose
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

import bounds
import observations
import one_step
import replicas

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]


def compare(actual, saved):
    if isinstance(actual,dict):
        assert actual.keys()==saved.keys()
        for key,value in actual.items():
            compare(value,saved[key])
    elif isinstance(actual,list):
        assert len(actual)==len(saved)
        for left,right in zip(actual,saved):
            compare(left,right)
    elif isinstance(actual,float):
        assert isclose(actual,saved,rel_tol=4e-10,abs_tol=1e-85),(actual,saved)
    else:
        assert actual==saved,(actual,saved)


def lean():
    s=(HERE/"EndpointCovariance.lean").read_text()
    names=re.findall(r"^theorem (\w+)",s,re.M)
    assert len(names)==14
    src=s+"\n"+"\n".join(f"#print axioms EndpointCovariance.{n}" for n in names)
    proc=subprocess.run(["lean","-DwarningAsError=true","--stdin"],cwd=ROOT/"math_tools/lean",
                        input=src,text=True,capture_output=True)
    if proc.returncode or "sorryAx" in proc.stdout+proc.stderr:
        raise RuntimeError(proc.stdout+proc.stderr)
    print(len(names),"Lean scalar lemmas")


def run():
    sys.path.insert(0,str(HERE.parent/"measure44"))
    import upstream
    purity=upstream.purity()
    assert purity["purity_lower_985"]>.583473007
    analytic=bounds.checks()+[bounds.certificate(26,"original"),bounds.certificate(27,"original")]
    assert analytic[-1]["spatial_share_lower"]>8.10e-70
    return dict(weak_source=observations.run(),one_step=one_step.run(),analytic=analytic,
                short_ladder=purity,controls=replicas.check())


def seeds():
    def reader(name, file):
        spec=importlib.util.spec_from_file_location(name,file)
        mod=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    with TemporaryDirectory() as work:
        for directory in ("measure44","strip45"):
            src=HERE.parent/directory
            engine=reader("replay_"+directory,src/"replay.py")
            scratch=Path(work)/directory
            scratch.mkdir()
            exe=engine.build(scratch)
            for prefix,ch in ((("",0),("confirm-",1)) if directory=="measure44" else (("",2),)):
                cfg=json.loads((src/(prefix+"design.json")).read_text())["sampling"]
                common=[exe,ch,1,cfg["warmup"],cfg["stride"]]
                if directory=="measure44":
                    raw=engine.run_chain(*common,cfg["inner_readings"],cfg["outer_seed"],cfg["inner_seed"])
                else:
                    raw=engine.run(*common,cfg["fork_burn"],cfg["fork_readings"],cfg["outer_seed"],cfg["fork_seed"])
                with np.load(src/(prefix+"frames.npz"),allow_pickle=False) as archived:
                    assert raw[0].tobytes()==archived["frames"][ch,0].tobytes()
                print("complete first frame from seed",directory,prefix,ch,raw.shape[1],flush=True)


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions for this audit.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true")
    parser.add_argument("--lean",action="store_true")
    parser.add_argument("--write-report",action="store_true")
    parser.add_argument("--raw",action="store_true",help="rebuild one complete frame per input cohort from seed")
    args=parser.parse_args()
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest,name=line.split("  ",1)
        assert sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    r=run()
    dest=HERE/"report.json"
    if args.write_report:
        dest.write_text(json.dumps(r,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
    if args.full:
        compare(r,json.loads(dest.read_text()))
    if args.lean:
        lean()
    if args.raw:
        seeds()
    print("distinct Wilson frames",r["one_step"]["frames"])
    for key in ("independent_chain_model","paired_cold_hot"):
        part=r["one_step"][key]
        print(key,part["A_upper"],part["conclusion"])
    print("old-event 27-step bound",r["analytic"][-1]["spatial_share_lower"])
    print("exact conditional signs",r["controls"]["signed"])


if __name__=="__main__":
    main()
