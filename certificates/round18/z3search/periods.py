"""Check specialization of the symbolic tail across all seed cells and periods 1..8."""
from tempfile import TemporaryDirectory
from pathlib import Path
from fractions import Fraction
from subprocess import run
def check():
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'cost'
        run(['g++','-std=c++17','-O3',str(Path(__file__).with_name('cost.cpp')),'-lgmpxx','-lgmp','-o',exe],check=True)
        data='3 13 15 17 13 13 13 2 3 19 20 2 15\n'
        def costs(args):
            return [list(map(int,line.split())) for line in run([exe,*args],input=data,text=True,capture_output=True,check=True).stdout.splitlines()]
        ref=costs([])
        banked = Path(__file__).resolve().parent.parent / "core/r17_z3_cells.tsv"
        table = []
        for record in banked.read_text().splitlines():
            left, right, head, tail, *other = record.split()
            a, b = Fraction(left), Fraction(right)
            table.append([a.numerator, a.denominator, b.numerator, b.denominator, int(head), int(tail)])
        assert ref == table, "actual chamber generator differs from the sharp prime-join table"
        for N in range(1,9):
            rows=costs([str(N)]);assert len(rows)==len(ref)==490
            diff=[(v,w) for v,w in zip(ref,rows) if v!=w]
            assert not diff,(N,diff[:1])
            print('period',N,': 490 exact weights agree.')
if __name__=='__main__':check()
