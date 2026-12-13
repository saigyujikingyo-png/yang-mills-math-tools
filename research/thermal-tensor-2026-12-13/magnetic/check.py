"""Run from the independent directory. No network, no third-party packages."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

BASE=Path(__file__).resolve().parent
CASES=("proof","incidence","angular","ward","quadrature","frame")
OPTIONAL=("frame",)
REVIEW=("kind","assumes","gives","open","next_step","skeptic","falsifiers","reproduce")


def manifest():
    names=set()
    for line in (BASE/"SHA256SUMS").read_text().splitlines():
        h,name=line.split("  ",1)
        assert name not in names and Path(name).name==name and name not in (".","..")
        assert hashlib.sha256((BASE/name).read_bytes()).hexdigest()==h, name
        names.add(name)
    return names


def documents(names):
    catalogue=json.loads((BASE/"catalog.json").read_text()) 
    cards=(BASE/"CARDS.md").read_text()
    assert len(catalogue["cards"])==7
    mains=set()
    for key,c in catalogue["cards"].items():
        assert "### "+key+" · "+c["title"] in cards
        assert all(c[k] for k in REVIEW) and not c["lean"]
        assert set(c["notes"]+c["code"])<=names
        assert set(c["refs"])<=catalogue["sources"].keys()
        mains.update(c["notes"])
    count=0
    for name in names:
        if name.endswith(".md"):
            if name not in ("README.md","SOURCES.md","CARDS.md","STAGES.md"):
                assert name in mains,name
            doc=(BASE/name).read_text()
            for url in re.findall(r"\]\(([^)\n ]+)\)",doc):
                if url.startswith(("https://","#")):
                    continue
                rel=url.split("#")[0]
                assert rel in names,(name,rel)
                count+=1
    refs=json.loads((BASE/"source-index.json").read_text())
    assert len(refs)==17
    assert all(re.fullmatch(r"[0-9a-f]{40}",r["git_blob"]) and
               r["url"].startswith("https://github.com/") for r in refs)
    assert all("undefined" not in (BASE/name).read_text() for name in mains)
    for name,labels in (("MAGNETIC","M6"),("FOURIER","F6"),("PACKET","P7"),
                        ("WIDTH","W5"),("ELECTRIC","E5"),("INFORMATION","I7")):
        data=(BASE/(name+".md")).read_text()
        for i in range(1,int(labels[1])+1):
            assert "\\tag{"+labels[0]+str(i)+"}" in data
    return len(mains),count


def replay(case):
    file=case+".json"
    output=subprocess.run([sys.executable,"-E","-B",case+".py"],cwd=BASE,
                           stdout=subprocess.PIPE,check=True).stdout
    assert json.loads(output)==json.loads((BASE/file).read_bytes()), case
    assert output==(BASE/file).read_bytes(), case+" differs at byte level"
    print("ok",case,flush=True)


def run():
    if not __debug__:
        raise RuntimeError("enable Python assertions")
    p=argparse.ArgumentParser()
    p.add_argument("--quick",action="store_true",help="skip the floating-point Taylor comparison on fixed fields")
    args=p.parse_args()
    names=manifest()
    notes,links=documents(names)
    print("verified",len(names),"files,",notes,"notes,",links,"internal links",flush=True)
    for case in CASES:
        if not args.quick or case not in OPTIONAL:
            replay(case)


if __name__=="__main__":
    run()
