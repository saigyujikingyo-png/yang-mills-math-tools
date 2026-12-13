"""Run offline from the extracted package. No dependencies except optional Lean and archive."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

HERE=Path(__file__).resolve().parent

def require(ok,where):
    if not ok:
        raise ValueError(where)

def manifest():
    covered=set()
    for line in (HERE/"SHA256SUMS").read_text().splitlines():
        digest,name=line.split("  ",1)
        require(Path(name).name==name and name not in covered,"path "+name)
        p=HERE/name
        require(p.is_file() and not p.is_symlink(),"not regular file "+name)
        require(hashlib.sha256(p.read_bytes()).hexdigest()==digest,"digest "+name)
        covered.add(name)
    for path in HERE.iterdir():
        if path.suffix in {'.py','.lean','.json','.md','.txt','.tsv'}:
            require(path.name in covered,"not listed "+path.name)
    return len(covered)

def cmd(*args):
    return subprocess.run(list(args),check=True,stdout=subprocess.PIPE,cwd=HERE,
                          text=True,encoding='utf8').stdout

def cli():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true",help="validate every interval by both programs")
    parser.add_argument("--lean",nargs="?",const="lean",help="optional Lean 4 binary")
    parser.add_argument("--raw",type=Path,help="optional local directory of 16 reference Wilson fields")
    parser.add_argument("--catalog",type=Path,help="optional local math_tools/catalog.json")
    return parser.parse_args()

def main(a):
    require(sys.version_info>=(3,11) and __debug__,"use ordinary Python 3.11+, not -O")
    files=manifest()
    print("manifest",files,flush=True)
    done=[]
    def run(name,*args,gold=None,plain=False):
        result=cmd(sys.executable,'-B',name+'.py',*args)
        obj=result if plain else json.loads(result)
        if gold is not None:
            require(obj==json.loads((HERE/gold).read_text()),"snapshot mismatch "+gold)
        done.append([name,*([z for z in args if not str(z).startswith('/')])])
        print("ok",name,' '.join(str(v) for v in args if not str(v).startswith('/')),flush=True)
        return obj
    require(len(run("legacy"))==18,"old tests")
    require(run("flywheel","audit")["questions"]==132,"audit")
    require(run("flywheel","legacy")["after"]==338,"overlay")
    if a.catalog:
        s=run("flywheel","legacy","--catalog",str(a.catalog.resolve()))
        print("catalog",s)
    print('boundaries',run("tests"))
    for program,filename in [("spectrum","examples.json"),("cover","scale-examples.json"),
                              ("rank","rank-examples.json"),("meeting","meeting-examples.json")]:
        run(program,filename,"--exact")
    run("archives")
    if a.raw:run("archives","--raw",str(a.raw.resolve()))
    run("redteam")
    run("dilation")
    run("twoheight")
    run("fine","--full",gold="fine-table.json")
    run("fine_verify")
    run("cutvalues",gold="cut-values.json")
    run("poles",gold="pole-table.json")
    run("z2",gold="z2-results.json")
    run("innovation",gold="innovation-results.json")
    run("race",gold="race-table.json")
    run("muntz",gold="muntz-table.json")
    run("muntz","--layer","layer-example.json")
    run("muntz","--order","8","--candidate","1")
    run("origin",gold="origin-table.json")
    run("edge",gold="edge-table.json")
    run("edge","--layer","layer-example.json","--emit")
    run("hankel",gold="hankel-table.json")
    run("shell",gold="shell-table.json")
    run("shell","--layer","layer-example.json")
    rec=run("recheck",*(() if a.full else ("19",)))
    print("independent",rec,flush=True)
    log=run("cycle_table","--verify",*(() if a.full else ("--row","19")),plain=True)
    print(log.strip(),flush=True)
    if a.full:
        require(rec["cover_rows"]==56 and rec["terminal_boxes"]==11501,"independent cover")
        require('56 intervals' in log and '11501 leaves' in log, "primary cover")
    nlean=0
    if a.lean:
        x=shutil.which(a.lean)
        require(x is not None, "Lean binary not found")
        print(cmd(str(Path(x).resolve()),"--version").strip())
        ans=cmd(str(Path(x).resolve()),"Scalar.lean")
        require("sorry" not in ans,"incomplete Lean proof")
        nlean=sum(z.startswith("theorem ") for z in (HERE/"Scalar.lean").read_text().splitlines())
    print(json.dumps(dict(program_calls=len(done),lean_theorems=nlean,
                    full=bool(a.full),raw=bool(a.raw),catalog=bool(a.catalog),
                    scope="finite computations only, no four-dimensional purity measurement")))
if __name__=="__main__":main(cli())
