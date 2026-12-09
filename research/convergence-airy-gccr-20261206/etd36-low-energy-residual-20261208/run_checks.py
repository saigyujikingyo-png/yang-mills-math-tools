#!/usr/bin/env python3
"""Replay the five frozen checkers without overwriting author output files."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
SPECS = [
    ('growing_sources', 'checks.py', 'checks.json'),
    ('magnetic_residual', 'check_magnetic_residual.py', 'CHECK-RESULTS.json'),
    ('signed_profile', 'check_signed_profile.py', 'CHECKS.json'),
    ('thermal_checks', 'rigorous_su2_intervals.py', 'SU2-INTERVALS.json'),
    ('thermal_compression', 'check_entropy_budget.py', 'ENTROPY-BUDGET-CHECKS.json'),
]

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def one(spec):
    name, script_name, report_name = spec
    source = ROOT / name / script_name
    before = sha(source)
    start = datetime.now(timezone.utc).isoformat()
    tick = time.monotonic()
    target_dir = Path(tempfile.mkdtemp(prefix='etd36_ler_replay_'))
    target = target_dir / script_name
    shutil.copy2(source, target)
    env = dict(os.environ)
    env['OPENBLAS_NUM_THREADS'] = '1'
    env['OMP_NUM_THREADS'] = '1'
    proc = subprocess.run([sys.executable, str(target)], cwd=target_dir,
                          env=env, capture_output=True, text=True)
    logs = ROOT / 'replay_logs'
    logs.mkdir(exist_ok=True)
    (logs / (name+'.stdout')).write_text(proc.stdout)
    (logs / (name+'.stderr')).write_text(proc.stderr)
    result = {'name': name, 'script': str(source.relative_to(ROOT)),
              'start_utc': start, 'seconds': round(time.monotonic()-tick, 3),
              'exit_code': proc.returncode, 'stderr_empty': not proc.stderr,
              'input_sha256_before': before, 'input_sha256_after': sha(source),
              'copied_script_sha256': sha(target)}
    if (target_dir/report_name).exists():
        copied_report = logs/(name+'.report.json')
        shutil.copy2(target_dir/report_name, copied_report)
        report = json.loads(copied_report.read_text())
        result.update(report_status=report.get('status'), report=str(copied_report.relative_to(ROOT)),
                      report_sha256=sha(copied_report),
                      counts=report.get('counts', report.get('assertion_counts')))
    result['pass'] = (proc.returncode == 0 and not proc.stderr and
                      before == result['input_sha256_after'] == sha(target) and
                      str(result.get('report_status', '')).startswith('PASS'))
    print(('PASS ' if result['pass'] else 'FAIL ')+name, flush=True)
    return result

def main():
    results = []
    with ThreadPoolExecutor(max_workers=3) as pool:
        for future in as_completed([pool.submit(one, spec) for spec in SPECS]):
            results.append(future.result())
    results.sort(key=lambda x:x['name'])
    status = all(r['pass'] for r in results)
    report = {'status': 'PASS' if status else 'FAIL', 'program_count': len(results),
              'checks': results, 'scope': 'Frozen same-team replay in isolated temporary directories. Exact/interval/ordinary-numeric scopes remain distinct; no extra ETD events or full 4D Wilson computation.'}
    (ROOT/'REPLAY.json').write_text(json.dumps(report, indent=2)+'\n')
    if not status:
        raise SystemExit(1)

if __name__ == '__main__':
    main()
