#!/usr/bin/env python3
"""Independently rerun the local audits and compare their recorded data.

Exact outputs must match exactly; designated double-precision diagnostics use
a small replay tolerance, which is NOT an enclosure of the infinite model.
The separate proofs specify the mathematical scope of each calculation.
"""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from importlib.metadata import version
from math import isclose, isfinite
from pathlib import Path
import json
import platform
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parent
JOBS = (
    ('tetrahedral_fusion_audit.py', 'TETRAHEDRAL-FUSION-CHECKS.json', False),
    ('tetrahedral_single_face_diagnostic.py', 'TETRAHEDRAL-SINGLE-FACE-DIAGNOSTICS.json', True),
    ('tetrahedral_full_spectrum_diagnostic.py', 'TETRAHEDRAL-FULL-SPECTRUM.json', True),
    ('signed_shadow_controls.py', 'SIGNED-SHADOW-CONTROLS.json', True),
    ('h2_exact_checks.py', 'H2-EXACT-CHECKS.json', False),
    ('twist_purity_diagnostic.py', 'TWIST-PURITY-DIAGNOSTIC.json', True),
    ('coarse_clock_controls.py', 'COARSE-CLOCK-CHECKS.json', False),
    ('odd_flux_and_cutoff_checks.py', 'DC02-ODD-FLUX-CHECKS.json', False),
    ('dc02_minimal_local_sector.py', 'DC02-MINIMAL-LOCAL-SECTOR.json', False),
    ('h3_casimir_scale_check.py', 'H3-CASIMIR-SCALE-CHECKS.json', False),
    ('dc01_projection_checks.py', 'DC01-PROJECTION-CHECKS.json', True),
)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def compare(actual, expected, floating, path='$'):
    if type(actual) is not type(expected):
        raise ArithmeticError('Type mismatch at '+path)
    if isinstance(actual, dict):
        if actual.keys() != expected.keys():
            raise ArithmeticError('Key mismatch at '+path)
        return sum(compare(actual[k], expected[k], floating, path+'.'+k)
                   for k in actual if k != 'elapsed_seconds')
    if isinstance(actual, list):
        if len(actual) != len(expected):
            raise ArithmeticError('Length mismatch at '+path)
        return sum(compare(a, b, floating, path+'['+str(i)+']')
                   for i, (a, b) in enumerate(zip(actual, expected)))
    if isinstance(actual, float):
        if not (isfinite(actual) and isfinite(expected)):
            raise ArithmeticError('Nonfinite diagnostic at '+path)
        equal = isclose(actual, expected, rel_tol=1e-11, abs_tol=1e-13) if floating else actual == expected
    else:
        equal = actual == expected
    if not equal:
        raise ArithmeticError('Value mismatch at '+path+': '+repr(actual)+' != '+repr(expected))
    return 1


def run(job):
    script, recorded, floating = job
    started = time.perf_counter()
    process = subprocess.run([sys.executable, '-I', '-B', str(ROOT/script)],
                             text=True, capture_output=True, timeout=180, check=True)
    actual = json.loads(process.stdout)
    expected = json.loads((ROOT/recorded).read_text())
    checked = compare(actual, expected, floating)
    return {'script': script, 'recorded_result': recorded, 'status': 'PASS',
            'source_sha256': digest(ROOT/script), 'recorded_sha256': digest(ROOT/recorded),
            'leaf_values_compared': checked,
            'floating_replay_tolerance': {'relative': 1e-11, 'absolute': 1e-13} if floating else None,
            'ignored_fields': ['elapsed_seconds'],
            'elapsed_seconds': round(time.perf_counter()-started, 6),
            'stderr': process.stderr.strip()}


def main():
    if sys.flags.optimize:
        raise RuntimeError('Run without -O')
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(run, JOBS))
    report = {'status': 'PASS', 'date': '2026-12-06',
              'scope': 'root process replay of independent mathematical controls; no four-dimensional mass-gap certificate',
              'environment': {'python': platform.python_version(),
                              **{p: version(p) for p in ('sympy', 'numpy', 'scipy', 'mpmath')}},
              'scripts_passed': len(results),
              'leaf_values_compared': sum(r['leaf_values_compared'] for r in results),
              'results': results}
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
