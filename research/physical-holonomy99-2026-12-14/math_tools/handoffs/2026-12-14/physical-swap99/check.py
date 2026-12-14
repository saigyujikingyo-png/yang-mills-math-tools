"""Run from this directory with python3 -B check.py.
Requires NumPy. No network, local configuration or file writes are needed.
"""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import json
from pathlib import Path
import re
import sys
import audit
import common
import glide
import maxwell
import posterior
import q8
import race
import square
import walk


def checks():
    result={m.__name__:m.run() for m in (audit,common,glide,maxwell,posterior,q8,race,square,walk)}
    result['common']['powers']=common.sharp_powers()
    return result


def links():
    folder=Path(__file__).resolve().parent
    count=0
    for p in folder.glob('*.md'):
        txt=p.read_text()
        assert txt.count(r'\[')==txt.count(r'\]'),p
        for link in re.findall(r'\]\(([^()\s]+)\)',txt):
            if link.startswith(('https:','http:','#')):
                continue
            rel=link.split('#')[0]
            # Upstream links are checked if they are present in this export.
            if rel.startswith('../') and not (folder/'../../2026-12-13/physical-orbit98').is_dir():
                continue
            assert (folder/rel).is_file(),(p.name,link)
            count+=1
    return count


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Re-run without -O to activate all checks')
    got=checks()
    out=Path(__file__).with_name('results.json')
    print(json.dumps(got,ensure_ascii=False,indent=2))
    if '--display' not in sys.argv:
        assert got==json.loads(out.read_text()),'results.json mismatch'
        print('all finite checks passed, local links checked',links())

