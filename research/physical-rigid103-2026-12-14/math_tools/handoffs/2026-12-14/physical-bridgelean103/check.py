"""Run the standalone Lean file. No downloads, generated tables or .olean output."""
import argparse
from fractions import Fraction as Q
import hashlib
from pathlib import Path
import re
from subprocess import run, PIPE, STDOUT

HERE = Path(__file__).resolve().parent
SOURCE = Path("VerifiedCore/Round102Interface.lean")
LEAN = ["lean", "+leanprover/lean4:v4.32.0"]
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
ROOTS = {"Row.compare", "Row.sharp", "chord", "rebate", "jumps", "bounded",
         "log_bound_diverges", "test_upper", "return_raw", "return_phase",
         "hinge_no_gram", "series_gap", "error_series_gap", "upper_series_gap", "log_gap"}


def require(ok, message):
    if not ok:
        raise SystemExit(message)


def run_lean(*args):
    result = run([*LEAN, *args], cwd=HERE, stdout=PIPE, stderr=STDOUT, text=True)
    require(result.returncode == 0, result.stdout)
    return result.stdout.strip()


def audit(full):
    version = run_lean("--version")
    require("version 4.32.0," in version, version)
    print(version)
    blob = (HERE / SOURCE).read_bytes()
    src = blob.decode()
    print(SOURCE, "sha256", hashlib.sha256(blob).hexdigest())
    require(re.findall(r"^import (.*)$", src, re.M) == ["Std"], "unexpected imports")
    require(not re.search(r"\b(sorry|admit|axiom|axioms|native_decide|unsafe)\b",
                          src.replace("#print axioms", "")), "unchecked declaration")
    expected = re.findall(r"^#print axioms (\S+)$", src, re.M)
    declared = re.findall(r"^theorem (\S+)", src, re.M)
    require(ROOTS <= set(expected), "missing main theorem")
    require(len(expected) == len(set(expected)), "duplicate audit")
    require([s.split(".")[-1] for s in expected] == declared, "incomplete audit")
    lines = run_lean("-DwarningAsError=true", str(SOURCE)).splitlines()
    require(len(lines) == len(expected), "\n".join(lines))
    seen = set()
    for name, line in zip(expected, lines):
        pat = r"'Round102\." + re.escape(name)
        m = re.fullmatch(pat + r"' (?:does not depend on any axioms|depends on axioms: \[(.*)\])", line)
        require(m, line)
        if m[1]:
            seen.update(m[1].split(", "))
        if full or name in ROOTS:
            print(line)
    require(seen <= ALLOWED, f"extra axioms {seen - ALLOWED}")
    print("Lean checked", len(lines), "theorems, axiom union", ", ".join(sorted(seen)))


def rational_audit():
    a, b = Q(10, 9), Q(16, 45)
    lam = Q(256, 45)
    require(a*b/(a+b) == Q(80, 297), "Gram coefficient")
    r = Q(6, 5)
    lower = a+b-(a*a+b*b+r*r+2*a*b/16)/(2*r)
    require(lower > Q(271, 1000), "large cost")
    require(Q(23, 16)**8 > 16 and Q(7, 2)*lam < 20, "large threshold")
    require(Q(80, 297)/(lam+10) > Q(11, 1000), "small cost")
    require(Q(80, 297)/(lam+20) > Q(101, 10000), "intermediate cost")
    require(lam*2**16*1000*497 < 200000000000, "jump")
    require((1+Q(27, 1024))**1024 > 200000000001, "exponential threshold")
    print("Exact Gram coefficient", a*b/(a+b), "large-cost lower bound", lower)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="show all Lean axiom reports")
    audit(parser.parse_args().full)
    rational_audit()
