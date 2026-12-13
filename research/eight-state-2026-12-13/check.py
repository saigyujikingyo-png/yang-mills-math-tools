"""Read-only replay of the independent 87th round. Optional external field and Lean checks."""
from pathlib import Path
from argparse import ArgumentParser
import hashlib
import json
import re
import shutil
import subprocess
import sys

BASE=Path(__file__).resolve().parent


def require(b,where):
    if not b:
        raise RuntimeError(where)


def validate():
    files=set()
    for line in (BASE/'SHA256SUMS').read_text().splitlines():
        wanted,n=line.split('  ',1)
        p=BASE/n
        require(re.fullmatch('[a-zA-Z0-9_.-]+',n) and n not in files and p.is_file()
                and not p.is_symlink(),n)
        require(hashlib.sha256(p.read_bytes()).hexdigest()==wanted,n+' checksum')
        files.add(n)
    for p in BASE.iterdir():
        if p.suffix in ('.md','.py','.lean','.json','.tsv'):
            require(p.name in files,p.name+' not covered')
        if p.suffix=='.md':
            for loc in re.findall(r'\]\(([^()\s]+)\)',p.read_text()):
                if not loc.startswith(('http:','https:','#')):
                    require((BASE/loc.split('#',1)[0]).is_file(),p.name+' link '+loc)
    src=(BASE/'upstream.tsv').read_text().splitlines()
    require(len(src)==28,'upstream list')
    for line in src:
        sha,dg,name,s=line.split('\t')
        require(len(sha)==40 and len(dg)==64 and s=='exact' and name.startswith('research/'),'upstream')
        require('/blob/'+sha+'/'+name in (BASE/'SOURCES.md').read_text(),'url')
    return len(files)


def shell(*args):
    return subprocess.run(args,cwd=BASE,stdout=subprocess.PIPE,check=True,
                          text=True,encoding='utf8').stdout


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--full',action='store_true')
    p.add_argument('--lean',nargs='?',const='lean',help='Lean executable')
    p.add_argument('--raw',type=Path,help='original 16 f32 frame directory')
    a=p.parse_args()
    require(__debug__ and sys.version_info>=(3,11),'ordinary Python 3.11+')
    checked=validate()
    n=0
    def run(name,*args,expect=False):
        nonlocal n
        obj=json.loads(shell(sys.executable,'-B',name+'.py',*args))
        if expect:
            require(obj==json.loads((BASE/(name+'-results.json')).read_text()),name+' snapshot')
        n+=1
        return obj
    require(run('cards')['questions']==54,'cards')
    require('eight-stat' in run('cards','two-origins'),'dependencies')
    for k in ['twist','short','flux','cool','recheck','mirror','quotient']:
        run(k,expect=True)
    require(run('flux','--m','9','--purity','1/10','--zero','11/640')['rate_311'],'ninefold')
    require(not run('flux','--m','9','--purity','1/8','--zero','1')['rate_311'],'negative label')
    require(run('short','--m','12','--test','8','.15','.2')['sufficient'],'short')
    require(not run('short','--m','12','--test','8','.15','.2001')['sufficient'],'short reversal')
    require(run('quotient','--test','8','12','.020','.001','.2')['sufficient'],'visible')
    require(not run('quotient','--test','8','12','.020','.002','.2')['sufficient'],'visible reversal')
    if a.full:
        for k in ['axis','window','gauge']:
            run(k,expect=True)
        run('axis','example-counts.json')
        run('twist','--m','5/2','--eps','1/1000000')
        run('flux','--ten','.01')
        run('flux','--purity','.12','--aux-purity','.12','--electric','.04')
    rows=run('field',*(['--raw',str(a.raw.resolve())] if a.raw else []))
    require(rows['attempts']==96 and rows['archived_frames']==16,'field counts')
    lean=0
    if a.lean:
        exe=shutil.which(a.lean)
        require(exe,'Lean executable not found')
        print(shell(exe,'--version').strip())
        log=shell(exe,'Scalar.lean')
        code=(BASE/'Scalar.lean').read_text()
        require('sorry' not in log+code and 'axiom ' not in code,'Lean incomplete')
        lean=sum(line.startswith('theorem ') for line in code.splitlines())
        require(lean==29,'Lean theorem count')
    print(json.dumps(dict(files=checked,calls=n,full=a.full,lean=lean,original=bool(a.raw),
                          scope='finite checks and scalar identities only')))


if __name__=='__main__':
    main()
