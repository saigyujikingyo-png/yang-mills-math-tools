"""Regenerate the disjoint second block from the original frozen source."""
import subprocess as sp,io,sys,argparse
import generate
def build(exe):
    code=(generate.p/'event.cpp').read_text()
    assert code.count('7301327431193ULL')==1
    code=code.replace('7301327431193ULL','39246570381389ULL')
    sp.run(['g++','-std=c++17','-O3','-ffp-contract=off','-I',generate.p,'-x','c++','-','-o',exe],
           input=code.encode(),check=True)
if __name__=='__main__':
    opts=argparse.ArgumentParser()
    opts.add_argument('--jobs',type=int,default=2)
    generate.build=build
    sys.stdout.buffer.write(generate.make(opts.parse_args().jobs))
