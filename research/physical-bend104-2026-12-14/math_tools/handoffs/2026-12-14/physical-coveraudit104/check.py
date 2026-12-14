"""Read-only verification on the frozen October sources. Lean outputs are local."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path
from audit import invariant_forms, sectors, locations
from source_cases import source_cases

HERE = Path(__file__).resolve().parent
SUITE = ("MatrixGroup", "Lie", "Colors", "Casimir")
MANIFEST = "7b4aefb2b7554495342c87ae9123e3e4137d02f0c03a08ed3eefe5988f4d9329"
MATHLIB = "81a5d257c8e410db227a6665ed08f64fea08e997"
LEAN = "leanprover/lean4:v4.32.0"

def ensure(good,why):
    if not good:
        raise RuntimeError(why)

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def verify_pin(ym):
    manifest=ym.parent / "SOURCES.sha256"
    ensure(digest(manifest)==MANIFEST,"October manifest changed")
    files={p:d for d,p in (s.split(maxsplit=1) for s in manifest.read_text().splitlines())}
    names=sorted(s for s in files if s.startswith("YM/") and s.endswith(".lean"))
    ensure(len(names)==9457,"unexpected module count")
    for name in [*names,"lake-manifest.json","lean-toolchain"]:
        ensure(digest(ym.parent/name)==files[name],name)
    return names

def local_lean(ym, package, temp):
    pkgs=package / ".lake/packages"
    math=pkgs/"mathlib"
    base=math/".lake/build/lib/lean"
    def pinned(p):
        return {e["name"]:e["rev"] for e in json.loads((p/"lake-manifest.json").read_text())["packages"]}
    ensure(pinned(package)==pinned(ym.parent) and pinned(package)["mathlib"]==MATHLIB,"dependency pin mismatch")
    env=dict(os.environ)
    env["LEAN_PATH"]=os.pathsep.join([str(temp)]+[str(p/".lake/build/lib/lean") for p in sorted(pkgs.iterdir()) if (p/".lake/build/lib/lean").is_dir()])
    lean=["lean","+"+LEAN,"-j2","-DmaxHeartbeats=0","-DmaxRecDepth=4096"]
    def build(root,rel,strict=False):
        source=root/rel
        out=(temp/rel).with_suffix(".olean")
        out.parent.mkdir(exist_ok=True,parents=True)
        print("lean",rel,flush=True)
        process = subprocess.run(lean+(["-DwarningAsError=true"] if strict else [])+
                       ["-R",str(root),"-o",str(out),str(source)],env=env,cwd=temp,
                       text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        if process.returncode:
            print(process.stdout)
            process.check_returncode()
        if strict:
            expected = set(re.findall(r"^#print axioms (\S+)", source.read_text(), re.M))
            reported = dict(re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", process.stdout))
            ensure(expected and set(reported) == expected, (expected-set(reported),process.stdout))
            for name, ax in reported.items():
                ensure(set(ax.split(", ")) <= {"propext","Classical.choice","Quot.sound"}, (name,ax))
            print(f"Checked {len(reported)} theorem dependencies on standard axioms only.")
    # An optional read-only overlay for Mathlib packages with a partial build cache.
    missing={}
    def visit(path):
        for d in re.findall(r"^(?:public\s+)?(?:meta\s+)?import\s+(Mathlib\.[\w.]+)",path.read_text(),re.M):
            rel=Path(*d.split(".")).with_suffix(".lean")
            if not (base/rel).with_suffix(".olean").exists() and rel not in missing:
                visit(math/rel)
                missing[rel]=True
    for n in SUITE:
        visit(ym/f"Gauge/{n}.lean")
    if missing:
        tree={q for rel in missing for q in rel.parents}
        for sub in sorted(tree):
            dest=temp/sub
            dest.mkdir(exist_ok=True,parents=True)
            if (base/sub).is_dir():
                for p in (base/sub).iterdir():
                    link=dest/p.name
                    if sub/p.name not in tree and not link.exists() and not link.is_symlink():
                        link.symlink_to(p)
        for rel in missing:
            build(math,rel)
    for n in SUITE:
        build(ym.parent,f"YM/Gauge/{n}.lean")
    build(HERE,"Cover.lean",True)
    (temp/"Cases.lean").write_text(source_cases(ym))
    build(temp,"Cases.lean",True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ym",type=Path,help="snapshot YM/ directory")
    ap.add_argument("--lean",type=Path,help="existing Lake package with matching dependencies")
    args=ap.parse_args()
    invariant_forms()
    sectors()
    if not args.ym:
        ensure(not args.lean, "--lean requires --ym")
        return
    ym=args.ym.resolve()
    names=verify_pin(ym)
    locations(ym,names)
    if args.lean:
        with tempfile.TemporaryDirectory(prefix=".verify-",dir=HERE) as t:
            local_lean(ym,args.lean.resolve(),Path(t))

if __name__=="__main__":
    main()

