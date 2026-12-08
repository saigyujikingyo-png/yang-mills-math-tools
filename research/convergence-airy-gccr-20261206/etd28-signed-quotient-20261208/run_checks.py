#!/usr/bin/env python3
"""Replay the four scoped ETD28 checks and record raw output and hashes."""
import datetime
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

import numpy
import scipy

if not __debug__:
    raise RuntimeError('Run without -O; assertions are part of the checks')

BASE = Path(__file__).resolve().parent
SCRIPTS = ['erasure_topology_checks.py', 'geometry_checks.py',
           'gram_bound_checks.py', 'checks.py']

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    record = {'baseline': '09a6e00cb4e0a00bf80f17fb86662e703b468a88',
              'executed_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
              'python': platform.python_version(), 'numpy': numpy.__version__,
              'scipy': scipy.__version__, 'commands': [],
              'scope': 'Finite exact algebra and floating continuous-group/geometry diagnostics; no Wilson Gibbs, Lean, interval or physical-limit certificate.'}
    for script in SCRIPTS:
        result = subprocess.run([sys.executable, script], cwd=BASE,
                                capture_output=True, text=True, check=False)
        log = BASE / (Path(script).stem + '.log')
        log.write_text(result.stdout + result.stderr, encoding='utf-8')
        item = {'command': 'python ' + script, 'exit_code': result.returncode,
                'script_sha256': sha(BASE/script), 'log_sha256': sha(log)}
        if result.returncode == 0:
            item['result'] = json.loads(result.stdout)
            if item['result'].get('status') != 'PASS':
                raise RuntimeError('Missing explicit pass: '+script)
        record['commands'].append(item)
        (BASE/'CHECKS.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
        if result.returncode != 0:
            print(json.dumps(item))
            return result.returncode
    record['status'] = 'PASS'
    (BASE/'CHECKS.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'status':'PASS','commands':len(SCRIPTS),
                      'record':'CHECKS.json','executed_utc':record['executed_utc']}))
    return 0

if __name__ == '__main__':
    raise SystemExit(main())
