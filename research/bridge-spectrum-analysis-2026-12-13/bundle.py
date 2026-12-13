"""Rebuild this package only from a fixed allowlist, using Python 3.11+."""
import hashlib
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parent
FILES = """BARRIER.md
BRIDGE.md
CAPACITY.md
DECIMATE.md
ENVELOPE.md
HARMONIC.md
LICENSE
MATCHING.md
ODD.md
OVERLAP.md
Q8.md
README.md
REPORT.json
SOURCES.md
STAGE.md
Scalars.lean
TANGENT.md
TWOCUT.md
WINDOW.md
archive.py
audit.py
bands.py
barrier.py
boundcore.py
bundle.py
capacity.py
card.json
catalog.json
check.py
decimate.py
envelope.py
example.json
finite.py
gate.py
harmonic.py
lean-toolchain
matching.py
odd.py
overlap.py
pins.json
q8report.py
quaternion.py
requirements.txt
tangent-example.json
tangent.py
window.py
witnesses.json""".splitlines()
TARGET = "wilson-bridge-spectrum-analysis-2026-12-13.zip"


def main():
    if sorted(set(FILES)) != FILES:
        raise ValueError("File list must be sorted and unique")
    payload = {}
    for name in FILES:
        path = ROOT / name
        if name != path.name or path.is_symlink() or not path.is_file():
            raise ValueError(name)
        payload[name] = path.read_bytes()
    for name in ("SHA256SUMS", TARGET):
        if (ROOT / name).is_symlink():
            raise ValueError(name)
    checks = "".join(hashlib.sha256(b).hexdigest()+"  "+s+"\n"
                     for s, b in payload.items()).encode("ascii")
    payload["SHA256SUMS"] = checks
    (ROOT / "SHA256SUMS").write_bytes(checks)
    with zipfile.ZipFile(ROOT / TARGET, "w") as archive:
        for name, b in sorted(payload.items()):
            info = zipfile.ZipInfo(name, (2026,12,13,0,0,0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, b, zipfile.ZIP_DEFLATED, compresslevel=9)
    print(f"{len(payload)} files")
    print(hashlib.sha256((ROOT / TARGET).read_bytes()).hexdigest(), TARGET)


if __name__ == "__main__":
    main()
