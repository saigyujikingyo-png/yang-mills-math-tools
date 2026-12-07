#!/usr/bin/env python3
"""Replay this packet's six checkers in independent temporary directories.

The last two are NEW review implementations, not the other head's missing archive.
Written output is kept separate from the immutable author logs.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
CASES = [
    ('fisher/coarse_fisher_checks.py', 'fisher/COARSE-FISHER-CHECKS.txt', None),
    ('gaussian/ga_checks.py', 'gaussian/GA-CHECKS.jsonl', None),
    ('compact/compact_checks.py', 'compact/SC-CHECKS.json', 'SC-CHECKS.json'),
    ('cut/r10_checks.py', 'cut/R10-CHECKS.json', 'R10-CHECKS.json'),
    ('fisher/concurrent_etd13_review_checks.py', 'fisher/CONCURRENT-ETD13-REVIEW-CHECKS.txt', None),
    ('gaussian/ci2_reconstruct.py', 'gaussian/CI2-INDEPENDENT-RECONSTRUCTION.jsonl', None),
]

def digest(b):
    return hashlib.sha256(b).hexdigest()

def run(case):
    script, expected, written = case
    src = ROOT / script
    env = dict(os.environ)
    env.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', PYTHONHASHSEED='0')
    with tempfile.TemporaryDirectory(prefix='neon-scale-replay-') as directory:
        temp = Path(directory)
        shutil.copy2(src, temp / src.name)
        result = subprocess.run([sys.executable, src.name], cwd=temp, env=env,
                                capture_output=True, timeout=60, check=False)
        if result.returncode:
            raise RuntimeError(f'{script}: {result.returncode}: {result.stderr.decode()}')
        data = (temp / written).read_bytes() if written else result.stdout
        reference = (ROOT / expected).read_bytes()
        if data != reference:
            raise AssertionError(f'Output mismatch: {script}: {digest(data)} != {digest(reference)}')
        return {'script': script, 'script_sha256': digest(src.read_bytes()),
                'author_log': expected, 'output_sha256': digest(data),
                'byte_identical': True, 'exit_code': 0,
                'stderr_empty': not bool(result.stderr)}

if __name__ == '__main__':
    with ThreadPoolExecutor(max_workers=3) as pool:
        records = list(pool.map(run, CASES))
    report = {'date': '2026-12-07', 'status': 'PASS',
              'baseline': 'f9e888ab0687965b25f1b01fd4976a2c72aab90d',
              'concurrent_integrated_checkpoint': 'c04b5db83c1d8f2bdf0c2735df1235d62ce7164c',
              'checkers_replayed': len(records), 'records': records,
              'original_ETD13_archive_replayed': False,
              'new_independent_CI2_reconstruction_replayed': True,
              'new_production_Wilson_MC': False, 'new_Lean': False,
              'cycle_credit_for_replays': 0,
              'note': 'Rational/integer controls and labelled floating diagnostics retain their different evidence grades.'}
    (ROOT / 'REPLAY.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))
