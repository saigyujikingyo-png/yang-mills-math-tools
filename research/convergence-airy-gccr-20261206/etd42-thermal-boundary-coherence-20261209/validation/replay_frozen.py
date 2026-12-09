#!/usr/bin/env python3
"""Run unchanged frozen source scripts in isolated output directories.

This is same-model cold replay, not an external mathematical audit. Exact
acceptance is distinguished from floating diagnostics in the source packets.
"""
from __future__ import annotations
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys


JOBS = [
    ('bd_exact','boundary_dressed',['check_exact.py'],['exact.json']),
    ('bd_numeric','boundary_dressed',['theta_numeric.py'],['theta_results.json']),
    ('bd_refine','boundary_dressed',['theta_numeric.py','--refine'],['theta_refine.json']),
    ('bd_beta4','boundary_dressed',['theta_certificate.py','--beta','4','--R','6'],['certificate_beta4_R6.json']),
    ('bd_beta8','boundary_dressed',['theta_certificate.py','--beta','8','--R','8'],['certificate_beta8_R8.json']),
    ('bd_beta16','boundary_dressed',['theta_certificate.py','--beta','16','--R','12'],['certificate_beta16_R12.json']),
    ('bc_main','boundary_coherence',['check_boundary_coherence.py'],['boundary_coherence_results.json']),
    ('ir_main','infrared_dynamics',['checks.py'],['checks.json']),
    ('ir_bw3_review','infrared_dynamics',['review_bw3.py'],['review_bw3.json']),
    ('bw_band','root',['check_coherence_band.py'],['coherence_band_results.json']),
    ('bw_cold','root',['check_band_cold.py'],['band_cold_results.json']),
    ('bw_cactus','root',['check_cactus_band.py'],['cactus_band_results.json']),
]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(job, source, output):
    name, group, args, expected = job
    src = source / group
    dest = output / name / group
    dest.mkdir(parents=True, exist_ok=False)
    # Preserve neighboring documents for review scripts whose input is a sibling
    # proof; only source code, proposal seeds, and proof text are copied.
    copied = {}
    for sg in (group, 'root') if group != 'root' else ('root',):
        target = output / name / sg
        target.mkdir(parents=True, exist_ok=True)
        for p in (source / sg).iterdir():
            if p.is_file() and (p.suffix in ('.py','.md') or p.name.startswith('trial_beta')):
                q = target / p.name
                shutil.copyfile(p, q)
                copied[f'{sg}/{p.name}'] = sha(q)
                assert sha(p) == sha(q)
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
    with (dest/'replay.stdout').open('wb') as out, (dest/'replay.stderr').open('wb') as err:
        proc = subprocess.run([sys.executable,*args], cwd=dest, env=env, stdout=out, stderr=err)
    rows=[]
    for name_out in expected:
        original=src/name_out; actual=dest/name_out
        rows.append({'output':name_out,'original_sha256':sha(original) if original.exists() else None,
                     'replay_sha256':sha(actual) if actual.exists() else None,
                     'byte_identical':original.exists() and actual.exists() and original.read_bytes()==actual.read_bytes()})
    d={'job':name,'group':group,'command':[sys.executable,*args], 'exit_code':proc.returncode,
       'stderr_bytes':(dest/'replay.stderr').stat().st_size, 'source_copy_sha256':copied,
       'outputs':rows,'scope':'Unchanged-script isolated same-environment replay; not independent model or formal validation'}
    (output/f'{name}.json').write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'job':name,'exit_code':proc.returncode,'stderr_bytes':d['stderr_bytes'],
                      'byte_identical_outputs':all(r['byte_identical'] for r in rows)}),flush=True)
    return d


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source',type=Path,default=Path(__file__).resolve().parents[1])
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--group',action='append',required=True)
    p.add_argument('--workers',type=int,default=3)
    a=p.parse_args(); source=a.source.resolve(); output=a.output.resolve(); output.mkdir(parents=True,exist_ok=True)
    jobs=[j for j in JOBS if j[1] in a.group and (source/j[1]/j[2][0]).exists()]
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.workers) as pool:
        rows=list(pool.map(lambda j:run(j,source,output), jobs))
    assert all(r['exit_code']==0 and r['stderr_bytes']==0 for r in rows), 'Replay failed; inspect preserved logs'
    assert all(x['byte_identical'] for r in rows for x in r['outputs']), 'Output mismatch; inspect before acceptance'
    print('ALL_FROZEN_REPLAYS_PASSED',len(rows),flush=True)


if __name__=='__main__':
    main()
