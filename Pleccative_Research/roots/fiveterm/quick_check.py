"""Evaluate the actual three-ray expression at all 674 rational endpoints.
This quick check proves lower bounds only. Use independent_count.py for
completeness of the root counts. No project modules needed.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from csv import DictReader

def value(t,terms):
    label=None
    length=Q(0)
    for j,(exponent,weight) in enumerate(terms):
        new=j%3
        size=weight*t**exponent
        if label==new:
            length+=size
        elif length>size:
            length-=size
        elif size>length:
            label,length=new,size-length
        else:
            label,length=None,Q(0)
    assert length>0
    return label

def main():
    if not __debug__:
        raise RuntimeError('Assertions are required')
    data={
       'symmetric':list(enumerate([1,300,18000,216000,486000,216000,18000,300,1])),
       'weak_dominance_fails':list(enumerate([4000,4000,800,41]+
                                    [Q(1,2**(8*(j-2)*(j-3))) for j in range(4,9)])),
       'quartic_extension':list(enumerate([1,10,21,10,1]+
                                    [Q(1,2**e) for e in (16,48,96,160)])),
       'even_seed':list(zip((0,2,4,6,8,1,3,5,7),[1,10,21,10,1]+
                                    [Q(1,2**e) for e in (16,32,48,64)]))
    }
    prev={}
    total=Counter()
    missing={name:Counter() for name in data}
    with Path(__file__).with_name('isolations.csv').open(newline='')as f:
        for r in DictReader(f):
            name=r['example']
            terms=data[name]
            a=Q(int(r['lower_num']),int(r['lower_den']))
            b=Q(int(r['upper_num']),int(r['upper_den']))
            assert prev.get(name,0)<a<b
            x,y=value(a,terms),value(b,terms)
            assert x!=y
            missing[name]['ABC'[3-x-y]]+=1
            prev[name]=b
            total[name]+=1
            assert int(r['index'])==total[name]
    assert total==dict(symmetric=87,weak_dominance_fails=87,quartic_extension=87,even_seed=76)
    for name in data:
        print(name,total[name],'disjoint intervals with different end rays.',
              'Missing rays',dict(missing[name]))
if __name__=='__main__':
    main()
