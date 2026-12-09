#!/usr/bin/env python3
"""Replay the five frozen programs in new isolated directories.

Exact rational acceptance is re-executed unchanged. Floating diagnostics are
compared separately with an explicit tolerance; elapsed times are excluded.
No external model, Lean, Gibbs, or target4D certificate is implied.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
SPECS = [
    ('root_certificate', 'root/checks.py', [], 'checks.json'),
    ('root_schmidt', 'root/check_schmidt.py', [], 'schmidt_checks.json'),
    ('dressed_strip', 'dressed_trial/checks.py', ['--full'], 'results_full.json'),
    ('ir_phase', 'ir_obstruction/checks.py', [], 'checks.json'),
    ('chiral_variance', 'source_variance/check_source_variance.py', [], 'RESULTS.json'),
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def strip_timing(x):
    if isinstance(x, dict):
        return {k: strip_timing(v) for k, v in x.items() if k != 'elapsed_seconds'}
    if isinstance(x, list):
        return [strip_timing(v) for v in x]
    return x


def compare(x, y, path='root'):
    if isinstance(x, dict) and isinstance(y, dict):
        assert x.keys() == y.keys(), path
        return sum(compare(x[k], y[k], path + '.' + k) for k in x)
    if isinstance(x, list) and isinstance(y, list):
        assert len(x) == len(y), path
        return sum(compare(a, b, path + f'[{i}]') for i, (a, b) in enumerate(zip(x, y)))
    if isinstance(x, float) and isinstance(y, float):
        assert math.isfinite(x) and math.isfinite(y), path
        assert math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-10), (path, x, y)
        return int(x != y)
    assert x == y, (path, x, y)
    return 0


def run_one(spec, scratch, logdir):
    name, relative, args, result_name = spec
    original = ROOT / relative
    frozen = sha(original)
    work = scratch / name
    work.mkdir()
    target = work / original.name
    shutil.copyfile(original, target)
    env = os.environ.copy()
    env['OPENBLAS_NUM_THREADS'] = '1'
    env['OMP_NUM_THREADS'] = '1'
    started = time.monotonic()
    proc = subprocess.run([sys.executable, target.name, *args], cwd=work, env=env,
                          capture_output=True, check=False)
    elapsed = time.monotonic() - started
    (logdir / f'{name}.stdout').write_bytes(proc.stdout)
    (logdir / f'{name}.stderr').write_bytes(proc.stderr)
    assert proc.returncode == 0, (name, proc.stderr.decode())
    assert proc.stderr == b'', name
    saved = original.parent / result_name
    actual = work / result_name
    expected_data = json.loads(saved.read_text())
    actual_data = json.loads(actual.read_text())
    assert actual_data['status'] == expected_data['status'], name
    assert actual_data['status'].startswith('PASS'), name
    floating_differences = compare(strip_timing(expected_data), strip_timing(actual_data))
    assert sha(original) == frozen == sha(target), name
    shutil.copyfile(actual, logdir / f'{name}.json')
    return {'id': name, 'source': relative, 'source_sha256': frozen,
            'executed_command': [sys.executable, target.name, *args],
            'actual_cwd': str(work), 'portable_command': 'python ' + original.name + ' ' + ' '.join(args),
            'exit_code': proc.returncode, 'stderr_empty': True, 'result_status': actual_data['status'],
            'source_unchanged': True, 'frozen_result_sha256': sha(saved), 'replay_result_sha256': sha(actual),
            'result_byte_identical': saved.read_bytes() == actual.read_bytes(),
            'result_equal_after_only_elapsed_exclusion': strip_timing(expected_data) == strip_timing(actual_data),
            'floating_entries_different_within_declared_tolerance': floating_differences,
            'exact_nonfloating_entries_equal': True, 'elapsed_seconds': elapsed,
            'log_prefix': 'replay_logs/' + name}


def main():
    scratch = Path(tempfile.mkdtemp(prefix='boundary_coherence_replay_'))
    logdir = ROOT / 'replay_logs'
    logdir.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=5) as pool:
        records = list(pool.map(lambda s: run_one(s, scratch, logdir), SPECS))
    result = {'status': 'PASS', 'date': '2026-12-09', 'programs': len(records),
              'comparison': {'excluded_fields': ['elapsed_seconds'],
                             'float_relative_tolerance': 1e-9, 'float_absolute_tolerance': 1e-10,
                             'exact_rational_integer_string_fields': 'exact equality required'},
              'scope': 'same-team frozen replay; zero new research events; not independent outside review',
              'records': records}
    (ROOT / 'REPLAY.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
