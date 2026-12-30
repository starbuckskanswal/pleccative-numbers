"""Recheck the finite calculations and the table in the LaTeX source."""
from pathlib import Path
import subprocess,sys,csv,re
from fractions import Fraction as Q
from count import count,KEYS
base=Path(__file__).resolve().parent

def check():
    for script in ['tree_counts.py','witnesses.py','last_coefficient.py']:
        subprocess.run([sys.executable,'-B',script],cwd=base,check=True)
    tex=(base/'Pleccative_Fibonacci_Bound.tex').read_text(encoding='utf-8')
    with (base/'weights.csv').open(newline='')as f:
        rows=list(csv.DictReader(f))
    lines=[line for line in tex.splitlines()if line.startswith(r'\ttfamily ')]
    assert len(rows)==len(lines)==16
    for line,row in zip(lines,rows):
        assert line==(r'\ttfamily '+row['case']+' & '+row['order'].replace(' ','')+
                      ' & '+row['labels']+' & $'+row['exponents_b_in_power_order'].replace(' ', ',')+r'$\\')
    with (base/'levels.csv').open(newline='')as f:
        table=list(csv.DictReader(f))
    assert tuple(sum(int(row[col]) for row in table) for col in ('polynomials','root_occurrences','distinct_cuts'))==(2136,5812,5808)
    with (base/'critical_values.csv').open(newline='')as f:
        peaks=list(csv.DictReader(f))
    assert len(peaks)==345
    for family in KEYS:
        for d in range(5,9):
            rows=[r for r in peaks if r['family']==KEYS[family]and int(r['added_power'])==d]
            for j,ray in enumerate('ABC'):
                n=[[16,11,19],[32,27,19],[32,53,45],[74,53,87]][d-5][j]
                assert count(family,d,ray,'1e-200')==n
                for rank,row in enumerate(rows,1):
                    change=int(row['peak_ray']!=ray)
                    assert count(family,d,ray,'peak'+str(rank))==n-change
                    n-=2*change
                assert count(family,d,ray,'1e200')==n==int(ray!='A')
    for a,n in [('1',87),('1.411335916499348',87),('peak1',86),('1.411335916499349',85),
                ('2',85),('6.4',83),('50',81)]:
        assert count('S',8,'C',a)==n
    assert count('S',5,'C','29160000')==count('S',5,'C','peak4')==12
    print('Verified the displayed equality table, all 36 families, peak counts and boundary tests.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use normal Python with assertions enabled')
    check()
