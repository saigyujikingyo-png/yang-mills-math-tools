"""Cross-platform SHA256SUMS verification using only the Python standard library."""
from pathlib import Path
import hashlib


def main():
    root = Path(__file__).resolve().parent
    count = 0
    for line in (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, relative = line.split("  ", 1)
        path = (root / relative).resolve()
        if not path.is_relative_to(root):
            raise ValueError(f"Manifest path leaves packet: {relative}")
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Checksum mismatch: {relative}")
        count += 1
    print(f"Verified {count} SHA-256 entries.")


if __name__ == "__main__":
    main()
