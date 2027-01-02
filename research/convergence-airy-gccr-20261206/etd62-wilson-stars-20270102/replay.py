"""Two isolated replays of local finite controls. Run python3 -I -B replay.py."""
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    import numpy
    root = Path(__file__).resolve().parent
    commands = ("near.py","gauge.py","orbit.py","dual.py","far.py","slab.py","flow.py","localtest.py","layers.py")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    results = []
    for command in commands:
        file,*args = command.split()
        runs = []
        for _ in range(2):
            with tempfile.TemporaryDirectory() as fresh:
                target = Path(fresh)/file
                target.write_bytes((root/file).read_bytes())
                r = subprocess.run([sys.executable,"-I","-B",str(target),*args],
                                   cwd=fresh, env=env, capture_output=True, timeout=180)
                if r.returncode or r.stderr or not r.stdout:
                    raise RuntimeError((command,r.returncode,r.stderr))
                runs.append(r.stdout)
        if runs[0] != runs[1]:
            raise RuntimeError("non-reproducible output for "+command)
        results.append(dict(command="python3 -I -B "+command,stdout=runs[0].decode(),
                            stdout_sha256=sha256(runs[0]).hexdigest(),identical_runs=2))
    print(json.dumps(dict(round="ETD62",python=platform.python_version(),numpy=numpy.__version__,
                          numerical_threads=1,scope="finite controls, no actual Wilson sampling",
                          script_sha256={p.name:sha256(p.read_bytes()).hexdigest()
                                         for p in sorted(root.glob("*.py"))},results=results),
                     ensure_ascii=False,indent=2))
