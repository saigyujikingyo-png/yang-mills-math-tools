"""Build the original or follow-up observer without changing either frozen source."""
import argparse
from pathlib import Path
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["paths", "confirm", "fixture"])
    p.add_argument("output", type=Path)
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as work:
        work = Path(work)
        original = HERE/"observe.cpp"
        source = original
        if a.mode != "paths":
            head, sep, tail = original.read_text().partition("int main(int argc,char** argv)")
            if not sep or not tail or not head.endswith("}\n"):
                raise ValueError("Unrecognized frozen path observer")
            (work/"z2-frozen-engine.hpp").write_text(head)
            source = HERE/(a.mode+".cpp")
        subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize","-I",str(work),
                        "-I",str(HERE),str(source),"-o",str(a.output.resolve())],check=True)
