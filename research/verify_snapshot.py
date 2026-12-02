"""Verify the tracked research tree and optional GitHub release assets."""
import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def verify(file, entry):
    if not file.is_file() or file.stat().st_size != entry["bytes"]:
        return False
    with file.open("rb") as stream:
        digest = hashlib.sha256()
        while block := stream.read(1024 * 1024):
            digest.update(block)
    return digest.hexdigest() == entry["sha256"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archives", type=Path, help="Directory with downloaded data archives")
    parser.add_argument("--complete", action="store_true", help="Check all individual extracted data files")
    args = parser.parse_args()
    manifest = json.loads((ROOT / "SNAPSHOT-MANIFEST.json").read_text(encoding="utf-8"))
    files = [(ROOT / entry["path"], entry) for entry in manifest["files"]
             if args.complete or entry["carrier"] == "git"]
    if args.archives:
        files.extend((args.archives / entry["name"], entry) for entry in manifest["archives"])
    failures = [str(path) for path, entry in files if not verify(path, entry)]
    if failures:
        parser.exit(1, "SHA-256 mismatch or missing file:\n" + "\n".join(failures) + "\n")
    print(f"{len(files)} files verified")


if __name__ == "__main__":
    main()
