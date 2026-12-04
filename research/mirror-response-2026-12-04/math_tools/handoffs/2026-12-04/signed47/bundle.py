"""Create the portable release, or test it in an empty extraction directory."""
import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

HERE=Path(__file__).resolve().parent
LOCAL=("LICENSE","README.md","design.json","check.py","report.json","replay.py","observe.cpp",
       "anchors.py","bundle.py","frames.npz","legacy-h.npz","source-inputs.npz",
       "wilson-inputs.zip","historical-purity.zip")
NOTES=("oriented-wilson/SIGNED.md","oriented-wilson/README.md","oriented-wilson/denominator-design.json",
       "innovation41/GEOMETRY.md","strip45/README.md")
NAMES=[*("signed47/"+name for name in LOCAL),*NOTES]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build",action="store_true")
    parser.add_argument("--cold",action="store_true")
    args=parser.parse_args()
    archive=HERE/"signed47.zip"
    if args.build:
        with ZipFile(archive,"w") as z:
            for name in sorted(NAMES):
                info=ZipInfo(name,(2026,12,4,0,0,0))
                info.external_attr=0o100644<<16
                z.writestr(info,(HERE.parent/name).read_bytes(),compress_type=ZIP_DEFLATED,compresslevel=6)
    with tempfile.TemporaryDirectory(prefix="signed47-release-") as folder:
        work=Path(folder)
        with ZipFile(archive) as z:
            assert z.namelist()==sorted(NAMES) and z.testzip() is None
            z.extractall(work)
        for name in NAMES:
            assert (work/name).read_bytes()==(HERE.parent/name).read_bytes()
        subprocess.run([sys.executable,"-B","check.py","--purity"],cwd=work/"signed47",
                       stdout=subprocess.DEVNULL,check=True)
        if args.cold:
            subprocess.run([sys.executable,"-B","replay.py","--chain","0","--jobs","1"],
                           cwd=work/"signed47",check=True)
    print(sha256(archive.read_bytes()).hexdigest(),archive.name,archive.stat().st_size)

if __name__=="__main__":
    main()
