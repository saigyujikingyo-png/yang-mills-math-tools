"""Recompute all ETD57 finite controls twice. Keep ETD56 beside this directory."""
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import tempfile
import numpy
import scipy

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "etd56-wilson-dilation-20270102"
NAMES = ["stress.py","limits.py","conditional.py","sectors.py",
         "periodic.py","plaquette.py","count.py","bridge.py"]
FILES = [HERE/n for n in NAMES]+[OLD/"dilation.py"]
ENV = dict(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", LC_ALL="C")


def run():
    out = {}
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        for p in FILES:
            (root/p.name).write_bytes(p.read_bytes())

        def execute(name, *args):
            cmd = ["python3","-I","-B",name,*args]
            result = subprocess.run(cmd,env={**os.environ,**ENV},cwd=root,
                                    capture_output=True,text=True,timeout=120)
            return dict(command=cmd,exit_code=result.returncode,
                        stdout=result.stdout,stderr=result.stderr)

        for name in NAMES+["dilation.py"]:
            record = execute(name)
            if record["exit_code"] or record["stderr"]:
                raise RuntimeError(record)
            out[name] = record

        prefix = '{"common_action_id":"mock","joint_enclosure":true,"j":4,"space":[8,8,8],'
        invalid = ['"quantity":"A","bounds":"00"', '"quantity":"A","bounds":{"0":"x",".01":"y"}',
                   '"quantity":"A","bounds":[0,1],"bounds":[0,0]',
                   '"quantity":"logZ","bounds":{"4":"00","8":"00"}',
                   '"quantity":"logZ","bounds":{"4":[0,1],"4":[0,0],"8":[0,0]}']
        valid = ['"quantity":"purity","bounds":["0.978",1]',
                 '"quantity":"A","bounds":[0,".023"]',
                 '"quantity":"logZ","bounds":{"4":[1,1],"8":["1.98",2]}']
        status = ["conditional_finite_pass","inconclusive","conditional_finite_pass"]
        for i,fields in enumerate(invalid+valid):
            raw = prefix+fields+"}"
            (root/"input.json").write_text(raw,encoding="utf8")
            results = [execute(n,"input.json") for n in ("dilation.py","stress.py")]
            for a in results:
                if i < len(invalid):
                    if a["exit_code"] != 1 or a["stdout"] or not a["stderr"] or "Traceback" in a["stderr"]:
                        raise RuntimeError(a)
                elif (a["exit_code"] or a["stderr"] or
                      json.loads(a["stdout"])["status"] != status[i-len(invalid)]):
                    raise RuntimeError(a)
            out[f"input_{i}"] = dict(raw=raw,results=results)
    return out


if __name__ == "__main__":
    first,second = run(),run()
    if first != second:
        raise RuntimeError("two isolated runs differ")
    print(json.dumps(dict(scope="ETD57. Finite tests only. No Wilson sample or continuum certificate.",
        python=platform.python_version(),numpy=numpy.__version__,scipy=scipy.__version__,
        environment=ENV,runs=2,identical=True,
        sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in FILES+[HERE/"replay.py"]},
        results=first),indent=2))
