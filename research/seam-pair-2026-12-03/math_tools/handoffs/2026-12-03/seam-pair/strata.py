"""Independent seed range and longer, equal warmups. Integration is unchanged."""
from pathlib import Path
import sys,argparse,subprocess as sp
import generate
def build(exe):
    src=(generate.ep/'event.cpp').read_text()
    assert src.count('7301327431193ULL')==src.count('(i%2?768:512)')==1
    src=src[:src.index('Row read(')]+(generate.p/'pair.inc').read_text()+'\n'+src[src.index('void generate('):]
    src=src.replace('7301327431193ULL','85370349952241ULL').replace('(i%2?768:512)','3072')
    sp.run(['g++','-std=c++17','-O3','-ffp-contract=off','-I',generate.ep,'-x','c++','-','-o',exe],
           input=src.encode(),check=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=2)
    generate.build=build
    sys.stdout.buffer.write(generate.make(ap.parse_args().jobs))
