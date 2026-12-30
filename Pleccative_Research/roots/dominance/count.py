"""Exact root counts for the 36 fixed families of Proposition 5.
Examples:
    python count.py S 8 C 1
    python count.py S 8 C 2
    python count.py U 5 C 1/100
    python count.py S 8 C peak1
"""
from fractions import Fraction as Q
from pathlib import Path
import csv, argparse
from last_coefficient import EXAMPLES, primitive, candidates, evaluate, minus_remainder, peak_bounds

KEYS={'S':'symmetric','T':'sparse_scale','U':'quartic'}

def compare_near(row,weight):
    """Compare one certified peak with a rational lying inside its enclosure."""
    name=row['family']
    d=int(row['added_power'])
    w=primitive(EXAMPLES[name][:d])
    scale=Q(4000 if name=='sparse_scale' else 1,w[0])
    a,b,s=map(int,(row['radius_lower_numerator'],row['radius_upper_numerator'],
                   row['dyadic_denominator_power']))
    if a==b:
        # A singleton numerator gives an exact dyadic event radius.
        h,_=peak_bounds(w,(a,b),s,scale)
        return int(h>weight)-int(h<weight)
    # Every candidate crossing in the dyadic bracket is at the same radius.
    f=next(p for p in candidates(w) if evaluate(p,a,s)*evaluate(p,b,s)<0)
    # Signed formula immediately to the left of the peak. By continuity it
    # also represents the prefix length at the event radius.
    L=[w[0]]
    ray=0
    for j,y in enumerate(w[1:],1):
        if ray==j%3:
            L.append(y)
        elif evaluate(L+[-y],a,s)>0:
            L.append(-y)
        else:
            L=[-z for z in L]+[y]
            ray=j%3
    h=weight/scale
    polynomial=tuple(z*h.denominator for z in L)+(-h.numerator,)
    u,v=polynomial,f
    while v:
        u,v=v,minus_remainder(u,v)
    if len(u)>1 and evaluate(u,a,s)*evaluate(u,b,s)<0:
        return 0
    # No equality. Refinement must separate the heights.
    sign=evaluate(f,a,s)>0
    while True:
        lo,hi=peak_bounds(w,(a,b),s,scale)
        if hi<weight:return -1
        if lo>weight:return 1
        mid=a+b
        a,b,s=2*a,2*b,s+1
        z=evaluate(f,mid,s)
        if z==0:
            h,_=peak_bounds(w,(mid,mid),s,scale)
            return int(h>weight)-int(h<weight)
        if (z>0)==sign:a=mid
        else:b=mid

def count(family,degree,ray,level):
    if family not in KEYS or degree not in range(5,9) or ray not in ('A','B','C'):
        raise ValueError("Use S, T or U, a degree from 5 through 8, and A, B or C")
    with Path(__file__).with_name('critical_values.csv').open(newline='') as file:
        peaks=[row for row in csv.DictReader(file) if row['family']==KEYS[family]
               and int(row['added_power'])==degree]
    assert len(peaks)=={5:11,6:19,7:32,8:53}[degree]
    rank=None
    if str(level).lower().startswith('peak'):
        rank=int(str(level)[4:])
        if not 1<=rank<=len(peaks):
            raise ValueError(f"The peak number must be between 1 and {len(peaks)}")
    else:
        value=Q(level)
        if value<=0:
            raise ValueError("The coefficient must be positive")
    n=int(ray!='A')
    for i,row in enumerate(peaks,1):
        if row['peak_ray']==ray:
            continue
        if rank is not None:
            cmp=int(i>rank)-int(i<rank)
        elif Q(row['lambda_lower'])>value:
            cmp=1
        elif Q(row['lambda_upper'])<value:
            cmp=-1
        else:
            cmp=compare_near(row,value)
        n+=1+cmp
    return n

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use normal Python with assertions enabled')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('family',choices=list(KEYS),type=str.upper)
    parser.add_argument('degree',choices=range(5,9),type=int)
    parser.add_argument('ray',choices=list('ABC'),type=str.upper)
    parser.add_argument('coefficient',help='positive integer, fraction, decimal or ranked peak such as peak1')
    p=parser.parse_args()
    try:
        result=count(p.family,p.degree,p.ray,p.coefficient)
    except (ValueError,ZeroDivisionError) as error:
        parser.error(str(error))
    print(result,'distinct positive roots')
