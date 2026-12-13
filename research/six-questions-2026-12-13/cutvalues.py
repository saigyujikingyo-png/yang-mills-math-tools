"""Disclose bounding rectangles. They are rechecked separately in recheck.py."""
from pathlib import Path
import json
from orbit import F,job

if __name__=="__main__":
    out={}
    for rec in json.loads(Path(__file__).with_name("cycle-results.json").read_text()):
        if rec['rule']!='cycle':continue
        x=job(9,F(rec['left']),F(rec['right']),Z=(F(rec['z']),),N=(F(rec['n']),))
        rate=10**30
        out[rec['id']]=[(int(x['goal']*rate)-1),int(x['D']*rate)+1]
    print(json.dumps(out,indent=2))
