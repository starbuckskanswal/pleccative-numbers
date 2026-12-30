"""Check flat octic probes and exclude thirteen top ties by simultaneous shuffling."""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod

R="ABC"
W=(401,1632,4477,7534,9490,8255,5374,2186,577)

def probes():
    ts=[40,47,60,85,92,98,102,106,114,115,116,200,300]
    wins=""
    for n in ts:
        t=F(n,100)
        vals=sorted((sum(w*t**i for i,w in enumerate(W) if i%3==k),r) for k,r in enumerate(R))
        a,b=vals[2][0],vals[1][0]
        assert a>b
        wins+=vals[2][1]
        print(str(t),wins[-1],format(float(a-b),".6f"))
    assert wins=="ABACACABABCBC"
    assert [sum(W[j::3]) for j in range(3)]==[13309,13308,13309]

def variations(v):
    return sum(a*b<0 for a,b in zip(v,v[1:]))

def signs(word,ops):
    # Each row describes a difference of two totals, in increasing power order.
    out=[]
    for letter in R:
        a,b=sorted(set(R)-{letter})
        out.append([v for j,r in enumerate(word)
                    if (v:=((r==a)-(r==b))*prod(j-h for h in ops))])
    return out
def initial(rows):
    def key(c):
        wins=0
        for k,r in enumerate(R):
            a,b=sorted(set(R)-{r})
            wins+=(c==(a if rows[k][0]>0 else b))
        return -wins
    assert set(map(key,R))=={0,-1,-2}
    return "".join(sorted(R,key=key))
def events(rows):
    def walk(order,rem,word,top):
        if not any(rem):
            yield (word,top)
        for i in (0,1):
            letter=order[2 if i==0 else 0]
            k=R.index(letter)
            if not rem[k]:continue
            new=rem.copy()
            new[k]-=1
            p=order[:i]+order[i+1]+order[i]+order[i+2:]
            yield from walk(p,new,word+letter,top+(i==0))
    return walk(initial(rows),list(map(variations,rows)),"",0)

def shuffle(old,new,first):
    # Test both possible next events. For each letter, events must alternate.
    @cache
    def f(i,j):
        if (i,j)==(len(old),len(new)):return True
        for side,w,k in ((0,old,i),(1,new,j)):
            if k==len(w):continue
            c=w[k]
            turn=(old[:i].count(c)+new[:j].count(c)+first[R.index(c)])%2
            if side==turn and f(i+(side==0),j+side):return True
        return False
    return f(0,0)

def flat():
    full=["".join(w) for w in product(R,repeat=9) if len(set(w))==3 and
        sum(map(variations,signs(w,())))==15]
    assert len(full)==6 and "ABCABCABC" in full
    old=None
    for ops in ((),(0,),(0,2),(0,2,3)):
        rows=signs("ABCABCABC",ops)
        if old is None:
            cases=[w for w,n in events(rows) if n>=13]
        else:
            first=[int(a[0]*b[0]>0) for a,b in zip(old,rows)]
            assert all(variations(a)-variations(b) in (0,1) for a,b in zip(old,rows))
            cases=[w for w,n in events(rows) if any(shuffle(z,w,first) for z in cases)]
        print("operators",ops,"order",initial(rows),"counts",list(map(variations,rows)),"paths",sorted(cases))
        assert len(cases)==[1,5,1,0][len(ops)]
        old=rows

if __name__=="__main__":
    assert __debug__
    probes()
    flat()
