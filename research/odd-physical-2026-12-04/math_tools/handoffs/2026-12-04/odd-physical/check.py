"""Reproduce the one-sided physical-word study without changing archived files."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np
from scipy.linalg import eigvalsh
from sample import HERE,CASES,build

ROOT=HERE.parents[3]
ENV=dict(os.environ,OPENBLAS_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")

def run(file,*args):
    subprocess.run([sys.executable,"-B",str(HERE/file),*map(str,args)],cwd=ROOT,env=ENV,check=True)

def lean():
    src=(HERE/"OddPhysical.lean").read_text()
    names=re.findall(r"^theorem (\w+)",src,re.M)
    assert len(names)==9
    data=src+"".join("#print axioms OddPhysical."+n+"\n" for n in names)
    proc=subprocess.run(["lean","-DwarningAsError=true","--stdin"],text=True,input=data,cwd=ROOT/"math_tools/lean",env=ENV,capture_output=True)
    if proc.returncode:raise RuntimeError(proc.stdout+proc.stderr)
    assert "sorryAx" not in proc.stdout and all("OddPhysical."+n in proc.stdout for n in names)
    print(len(names),"Lean rational identities")

def compatibility():
    import json
    j=json.loads((HERE/"report.json").read_text())
    for l,row in j["families"]["physical"].items():
        z=np.array(row["endpoints"]);mu=np.array(row["means"]);c=mu[:4].reshape(2,2)
        w=np.array([[mu[4],mu[5]],[mu[5],mu[6]]])
        y=np.clip(0,*z[8]);d=np.array([[z[7,1],y],[y,z[9,1]]])
        assert eigvalsh(w).min()>0 and eigvalsh(4*d-c.T@np.linalg.solve(w,c)).min()>0,l

def samples():
    with TemporaryDirectory() as td:
        exe=build(Path(td),HERE/"odd.cpp")
        with np.load(HERE/"odd-physical.npz",allow_pickle=False) as ref:
            for key,side,i in (("train",4,0),("test",4,3),("test",6,2)):
                result=subprocess.run([str(exe),str(side),str(i),"1",str(CASES[key][2])],stdout=subprocess.PIPE,check=True)
                assert result.stdout==np.asarray(ref[key][int(side==6),i,0],dtype="<f8").tobytes()
    print("Three Wilson seed/frame byte comparisons")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for item in ("raw","full","lean"):p.add_argument("--"+item,action="store_true")
    p.add_argument("--jobs",type=int,default=6);a=p.parse_args()
    if a.jobs<1 or not __debug__:p.error("positive concurrency and active Python assertions required")
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest,path=line.split("  ",1)
        assert sha256((ROOT/path).read_bytes()).hexdigest()==digest,path
    for script in ("control.py","geometry.py","audit.py","certificates.py"):
        run(script)
    compatibility()
    if a.lean:lean()
    if a.full:samples()
    if a.raw:
        with TemporaryDirectory() as td:run("sample.py",Path(td)/"cold","--jobs",a.jobs)
    print("Odd physical checks passed.",flush=True)
if __name__=="__main__":main()
