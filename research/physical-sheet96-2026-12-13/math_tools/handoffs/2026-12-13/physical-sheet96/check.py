"""Replay all checks owned by physical-sheet96. Does not touch the network."""
from pathlib import Path
import json
import sys
import sheet
import thermal
import binary


def run():
    return dict(sheet=sheet.run(),thermal=thermal.run(),binary=binary.run())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    data=json.dumps(run(),sort_keys=True,indent=2)+"\n"
    fname=Path(__file__).with_name("results.json")
    if sys.argv[1:]==["--write"]:
        fname.write_text(data)
    elif sys.argv[1:]:
        raise SystemExit("python3 -B check.py [--write]")
    if data!=fname.read_text():
        raise AssertionError("Mismatch in 96. Compare the three modules separately.")
    report=json.loads(data)
    print("thermal / 96",report["thermal"],report["sheet"]["small"],report["binary"]["overlap"])
