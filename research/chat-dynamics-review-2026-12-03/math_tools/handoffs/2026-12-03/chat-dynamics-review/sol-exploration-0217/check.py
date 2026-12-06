#!/usr/bin/env python3
"""Replay only this packet's finite controls; never run a production chain."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    root = Path(__file__).resolve().parent
    receipt = json.loads((root / 'root_replay.json').read_text(encoding='utf-8'))
    for item in receipt['results']:
        name = item['suite']
        directory = root / name
        for filename, key in [('check.py', 'check_sha256'),
                              ('results.json', 'baseline_sha256')]:
            actual = hashlib.sha256((directory / filename).read_bytes()).hexdigest()
            if actual != item[key]:
                raise SystemExit(f'{name}/{filename}: does not match frozen replay receipt')
        with tempfile.TemporaryDirectory(prefix='ym-sol-finite-') as work:
            process = subprocess.run(
                [sys.executable, '-I', '-B', str(directory / 'check.py')],
                cwd=work, capture_output=True, text=True, timeout=120)
        if process.returncode:
            raise SystemExit(f'{name} failed\n{process.stdout}\n{process.stderr}')
        if name == 'sol_fibre_operators':
            result = json.loads(process.stdout)
            expected = json.loads((directory / 'results.json').read_text(encoding='utf-8'))
            if result != expected:
                raise SystemExit('fibre geometry output differs from frozen JSON')
            print('fibre: 4 exact rational geometries, residue and conditional-fibre controls passed')
        elif name == 'sol_response_mechanism':
            print(process.stdout.strip())
        elif name == 'sol_crossdomain_bounds':
            result = json.loads(process.stdout)
            print(f"bridge: {len(result['counts'])} groups / {result['total']} exact finite controls passed")
        else:
            raise SystemExit('Unknown suite in replay receipt')
    print('All three finite suites passed. No Wilson sampling, upstream replay or Lean run.')


if __name__ == '__main__':
    main()
