"""Compare full physical integer rows with every Farey-40 p-local residue in refined.tsv."""
from collections import defaultdict
from fractions import Fraction as Q
from math import lcm
from pathlib import Path
import subprocess, sys, tempfile
from whole_rows import exact_row

def run(data_path):
    rows=defaultdict(list)
    for line in Path(data_path).read_text().splitlines():
        j,lower,upper,n,p,e,ra,rb=line.split()
        n,p,e,ra,rb=map(int,(n,p,e,ra,rb))
        assert Q(j)+Q(lower)<Q(n,p)<Q(j)+Q(upper) and p*p>50*n and p<=12*n
        rows[n].append((p,e,ra,rb))
    here=Path(__file__).parent; checked=0
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'exact_rows'
        try:
            subprocess.run(['c++','-std=c++17','-O3',str(here/'whole_rows.cpp'),'-lgmpxx','-lgmp','-o',str(exe)],check=True)
        except (OSError,subprocess.CalledProcessError):
            exe=None
        for n,tests in sorted(rows.items()):
            raw=lcm(*range(1,12*n+1))*lcm(*range(1,13*n+1))
            if exe:
                ni,A,B=map(int,subprocess.check_output([str(exe),str(n),str(n),'raw'],text=True).split())
                assert ni==n
            else:
                a,b=exact_row(n);A=a*raw;assert raw%b.denominator==0;B=b.numerator*(raw//b.denominator)
            for p,e,ra,rb in tests:
                mod=p**(e+1);unit,rem=divmod(raw,p*p);assert rem==0 and unit%p
                unitinv=pow(unit,-1,mod)
                assert A*unitinv%mod==ra and B*unitinv%mod==rb and (ra or rb)
                assert ra%p**e==rb%p**e==0
                checked+=1
    print('Whole-row cross-check of p²A,p²B:',checked,'residue pairs at',len(rows),'distinct indices; max n:',max(rows))
    return checked
if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else Path(__file__).parent.parent/'z2search'/'refined.tsv')
