"""Screen a pinned author corpus for methods relevant to Schur returns and Wilson extensions."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen


INDEX = Path(__file__).resolve().parents[3]/"frontier_2026"/"openai-2026-12-02.tsv"
PATTERNS = {
    "renewal": r"\brenewal\b|\bfirst[- ]return\b",
    "schur_complement": r"\bschur\s+complements?\b|\bfeshbach\b",
    "finite_size": r"\bfinite[- ]size\s+criteri(?:on|a)\b",
    "gram_psd": r"\bgram\s+(?:matri(?:x|ces)|completion)\b",
    "exponential_moment": r"\bexponential\s+moments?\b",
    "conditional_mixing": r"\bapproximate\s+tensorization\b|\bspectral\s+independence\b",
}
SELECTED = {"e534636ce4ca0593aa24a9884e077b6e7a013bc9","e8cd0cc25081594c1454b93e4b80d47e9842156f",
            "b832aa4e231b7664a64d7e8464fae2cc2635cf22","295e30d16bdddec53efe94e9d15afc37b372f8dc",
            "af3a42230726632cc69175747c3b45856ff0275a","95188b3657ef7bb67f6d6aa81249ee8356b9a9a3"}
PIN="3344da59991ed94f9ba711217b29c1d760badfa6"


def fetch(url):
    with urlopen(Request(url,headers={"User-Agent":"wilson-public-methods-scan"}),timeout=60) as res:
        return res.read()


def scan(cache,download):
    with INDEX.open(encoding="utf-8", newline="") as stream:
        index=list(csv.DictReader(stream,delimiter="\t"))
    treepath=cache/f"preprints-tree-{PIN}.json"
    if not treepath.exists() and download:
        root=json.loads(fetch(f"https://api.github.com/repos/openai/math/git/trees/{PIN}"))
        pre=next(x["sha"] for x in root["tree"] if x["path"]=="preprints")
        treepath.write_bytes(fetch(f"https://api.github.com/repos/openai/math/git/trees/{pre}?recursive=1"))
    tree=json.loads(treepath.read_bytes())
    assert not tree["truncated"]
    blobs={r["path"]:r["sha"] for r in tree["tree"] if r["type"]=="blob"}
    compiled={name:re.compile(raw,re.I) for name,raw in PATTERNS.items()}
    docs=[]
    for row in index:
        url=row["pinned_paper"]
        path=url.split("/preprints/",1)[1]
        sha=blobs[path]
        txt=cache/f"{sha}.txt"
        pdf=cache/f"{sha}.pdf"
        if not txt.exists() and download:
            if not pdf.exists():
                pdf.write_bytes(fetch(url.replace("github.com/","raw.githubusercontent.com/").replace("/blob/","/")))
        payload=pdf.read_bytes()
        assert hashlib.sha1(b"blob "+str(len(payload)).encode()+b"\x00"+payload).hexdigest()==sha
        if not txt.exists() and download:
            subprocess.run(["pdftotext","-layout",pdf,txt],check=True)
        body=" ".join(txt.read_text(encoding="utf-8").split())
        assert body
        hits=[name for name,p in compiled.items() if p.search(body)]
        docs.append({"family":row["family_id"],"title":row["manuscript"],"blob":sha,"url":url,"hits":hits})
    return {"openai_pin":PIN,"total":len(docs),"families":len({d["family"] for d in docs}),"patterns":PATTERNS,
            "fulltext_hits":{key:sum(key in d["hits"] for d in docs) for key in compiled},
            "selected":[r for r in docs if r["blob"] in SELECTED],
            "matching_blobs":[[d["blob"],d["hits"]] for d in docs if d["hits"]]}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    parser.add_argument("--download",action="store_true",help="fetch missing public PDFs into the supplied cache")
    args=parser.parse_args()
    if args.download:
        args.cache.mkdir(exist_ok=True,parents=True)
    print(json.dumps(scan(args.cache,args.download),indent=2,ensure_ascii=False))
