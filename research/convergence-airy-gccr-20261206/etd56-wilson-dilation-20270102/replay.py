"""Rebuild and run deterministic finite tests and two 4D diagnostics twice."""
import hashlib
import json
import os
from pathlib import Path
import platform
from shutil import copyfile
import subprocess
import tempfile
import numpy
import scipy

HERE = Path(__file__).resolve().parent
FILES = ["audit.py", "control.py", "dilation.py", "link.py", "rectangle.py", "seed.py", "pilot.cpp"]
ENV = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", LC_ALL="C")


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run():
    data = {}
    with tempfile.TemporaryDirectory() as folder:
        dest = Path(folder)
        for name in FILES:
            copyfile(HERE/name, dest/name)
        for name in FILES[:-1]:
            data[name] = [["python3", "-I", "-B", name]]
        for edge in [4, 8]:
            build = ["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                     "-ffp-contract=off"]
            if edge == 8:
                build += ["-DSEED_BOX"]
            data[f"pilot{edge}"] = [build+["pilot.cpp", "-o", "pilot"], ["./pilot"]]
        out = {}
        for k, commands in data.items():
            out[k] = []
            for cmd in commands:
                result = subprocess.run(cmd, cwd=dest, env=ENV, text=True,
                                        capture_output=True, check=True)
                if result.stderr:
                    raise RuntimeError(result.stderr)
                out[k].append(dict(command=cmd, exit_code=result.returncode,
                                   stdout=result.stdout))
    return out


if __name__ == "__main__":
    a, b = run(), run()
    if a != b:
        raise AssertionError("two runs differ")
    print(json.dumps(dict(
        scope="ETD56. Finite algebra tests, conditional bounds and short 4D Wilson pilots only.",
        runs=2, identical=True, python=platform.python_version(), numpy=numpy.__version__,
        scipy=scipy.__version__, compiler=subprocess.check_output(
            ["g++","--version"], text=True).splitlines()[0],
        environment={k: ENV[k] for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "LC_ALL")},
        sha256={name:digest(HERE/name) for name in FILES+["replay.py"]}, results=a
    ), indent=2))
