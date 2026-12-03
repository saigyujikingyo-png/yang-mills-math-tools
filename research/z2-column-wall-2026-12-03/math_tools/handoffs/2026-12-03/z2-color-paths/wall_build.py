"""Compile the later wall experiment with exactly the frozen scalar build recipe."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    if len(sys.argv)!=2: raise SystemExit("wall_build.py output_executable")
    with TemporaryDirectory() as td:
        head,marker,_=(HERE/"observe.cpp").read_text().partition("int main(int argc,char** argv)")
        assert marker
        (Path(td)/"z2-frozen-engine.hpp").write_text(head)
        subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                        "-I",td,"-I",str(HERE),str(HERE/"wall.cpp"),"-o",sys.argv[1]],check=True)
