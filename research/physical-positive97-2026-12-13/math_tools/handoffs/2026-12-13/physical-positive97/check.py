"""Cold replay for physical-positive97. No network and no external data."""
from pathlib import Path
import json
import sys
import common
import posterior
import lock


def run():
    return dict(common=common.run(),posterior=posterior.run(),lock=lock.run())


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
        raise AssertionError("Mismatch in 97. Compare the three modules separately.")
    report=json.loads(data)
    print("positive / 97",report["common"],report["posterior"]["fair_rounds"],
          [x["bound_pico"] for x in report["lock"]["scalar"]])
