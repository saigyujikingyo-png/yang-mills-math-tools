"""Cold replay for physical-orbit98 with no network, local data or GPUs."""
import json
import sys
from pathlib import Path

import orbit
import sectors
import planes


def run():
    return dict(orbit=orbit.run(), sectors=sectors.run(), planes=planes.run())


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("run with assertions on")
    reports=run()
    data=json.dumps(reports,sort_keys=True,indent=2)+"\n"
    output=Path(__file__).with_name("results.json")
    if sys.argv[1:]==["--write"]:
        output.write_text(data)
    elif sys.argv[1:]:
        raise SystemExit("python3 -B check.py [--write]")
    if data != output.read_text():
        raise AssertionError("Unexpected numerical change. Compare individual modules.")
    print("orbit / 98",reports["orbit"]["group_splits"],reports["sectors"]["fusion"],
          reports["planes"])
