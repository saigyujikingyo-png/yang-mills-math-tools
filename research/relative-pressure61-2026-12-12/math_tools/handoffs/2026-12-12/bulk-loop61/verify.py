"""Run all bulk-loop61 diagnostics from any working directory."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import os
import re
import subprocess
import sys


def local_checks(here):
    tags = Counter()
    count = 0
    for doc in here.glob("*.md"):
        body = doc.read_text(encoding="utf-8")
        for opening, closing in [(r"\[", r"\]"), (r"\(", r"\)")]:
            assert body.count(opening) == body.count(closing), (doc.name, opening)
        for label in re.findall(r"\\tag\{(\d+)\}", body):
            tags[int(label)] += 1
        for target in re.findall(r"\]\(([^)\s]+)\)", body):
            if not target.startswith("https://"):
                assert (here/target.split("#")[0]).is_file(), (doc.name, target)
                count += 1
    assert tags == Counter(range(198, 309)), tags
    print("Consecutive distinct equation tags and relative links", len(tags), count,
          flush=True)


if __name__ == "__main__":
    arg = ArgumentParser()
    arg.add_argument("--source-root", type=Path)
    source_root = arg.parse_args().source_root
    here = Path(__file__).resolve().parent
    local_checks(here)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for script in ["check.py", "block_check.py", "capacity_check.py"]:
        args = [sys.executable, "-B", str(here/script)]
        if script == "check.py" and source_root:
            args.extend(["--source-root", str(source_root.resolve())])
        subprocess.run(args, env=env, check=True)
