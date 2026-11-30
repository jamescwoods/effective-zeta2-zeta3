"""Fast exact continued-fraction certificates, for ζ(2), ζ(3), or both."""
import argparse
import os
from ctypes.util import find_library
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[2]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--z',type=int,choices=(2,3))
    parser.add_argument('--top',type=int,default=16777216)
    args=parser.parse_args()
    source=ROOT/'r16/legacy/bridges/zeta_cf.cpp'
    with TemporaryDirectory() as work:
        exe=str(Path(work)/'r17_zeta_cf')
        base=[os.environ.get('CXX','c++'),'-O3','-std=c++17',str(source),'-lgmpxx','-lgmp']
        options=['-lmpfr']
        lib=find_library('mpfr')
        if sys.platform.startswith('linux') and lib and '/' not in lib:options.append('-l:'+lib)
        errors=[]
        for flag in options:
            link=run([*base,flag,'-o',exe],capture_output=True,text=True)
            if link.returncode==0:break
            errors.append(link.stderr)
        else:raise RuntimeError('GMP/MPFR bridge compilation failed\n'+'\n'.join(errors))
        for z in ([args.z] if args.z else [2,3]):
            result=run([exe,str(z),str(args.top)],check=True,capture_output=True,text=True)
            print(result.stdout,end='',flush=True)
            if args.top==16777216:
                expected=f'base {z} zeta up to log2 denominator 16777216, certified slabs 31, minimum doubled size surplus '+str({2:88,3:92}[z])
                assert expected in result.stdout
if __name__=='__main__':main()
