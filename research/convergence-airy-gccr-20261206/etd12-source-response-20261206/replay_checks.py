#!/usr/bin/env python3
"""Replay four independent finite checkers without modifying their stored logs."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
CASES = [
    ('chiral', 'chiral_repair_checks.py', 'CR-CHECKS.json'),
    ('matching', 'pm_checks.py', 'PM-CHECKS.json'),
    ('sweep', 'sweep_checks.py', 'SW-CHECKS.json'),
    ('tags', 'tc1_checks.py', 'TC1-CHECKS.json'),
]


def main():
    records = []
    for directory, script, output in CASES:
        src = ROOT / directory / script
        expected = json.loads((ROOT / directory / output).read_text())
        with tempfile.TemporaryDirectory(prefix='etd12-replay-') as td:
            target = Path(td) / script
            shutil.copy2(src, target)
            env = dict(os.environ, OPENBLAS_NUM_THREADS='1')
            run = subprocess.run([sys.executable, str(target)], cwd=td,
                                 env=env, capture_output=True, text=True,
                                 timeout=120)
            if run.returncode:
                raise RuntimeError(f'{directory}: {run.stderr}')
            generated = Path(td) / output
            actual = json.loads(generated.read_text() if generated.exists() else run.stdout)
            if actual != expected:
                raise AssertionError(f'{directory}: replay differs from archived check JSON')
        records.append({'line': directory, 'script': script,
                        'sha256': hashlib.sha256(src.read_bytes()).hexdigest(),
                        'exit_code': 0, 'archived_json_equal': True})
    print(json.dumps({'baseline': '474aa90ee9d2a8e119bbfeb50c74b05243977103',
                      'integration_parent': '878b54e80e34a20d5bf975c711c00e1281f808c2',
                      'checkers': records,
                      'scope': 'exact finite algebra/tail certificates and labelled high-precision diagnostics; no full external-proof validation, Monte Carlo or Lean replay',
                      'mass_gap': 'OPEN'}, indent=2))


if __name__ == '__main__':
    main()
