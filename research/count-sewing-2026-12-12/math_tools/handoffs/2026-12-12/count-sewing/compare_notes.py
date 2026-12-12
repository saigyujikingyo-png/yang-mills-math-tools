"""Compare independent mathematical notes, using only the fixed public Git blob IDs."""
from pathlib import Path
import json
from hashlib import sha1

def compare(base):
    source=json.loads(Path(__file__).with_name('upstream.json').read_text())
    cnt=0
    for entry in source:
        for n,h in entry['files']:
            f=base/entry['name']/n
            b=f.read_bytes()
            assert sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==h,(f,h)
            cnt+=1
    print('SOURCE MATCH',len({e['commit'] for e in source}),'commits,',cnt,'files')

if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    import sys
    compare(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent)
