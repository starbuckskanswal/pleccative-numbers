"""Reproduce the surviving cyclic orders and the 118 excluded orders."""
import csv,io
from functools import reduce
from itertools import permutations
from pathlib import Path
import crossing as ck
import grouped,upper,peaks

def csv_text():
    code='ABCABCABC'
    plan=ck.blocks(code)
    tree=reduce(lambda x,y:(x,y),[1,2,3]*3)
    rows=[w for w,_,ok in upper.expand(tree) if ok]
    W=grouped.matrix(rows)
    groups=grouped.plan(rows,(0,1,2,3))
    local=ck.prepare([(w,J,{0:0,2:4,3:7}[len(J)]) for J,L in groups.items() for w in L])
    old=peaks.csv_text()
    assert old==Path(__file__).with_name('cyclic124.csv').read_text()
    excluded={tuple(map(int,line[:9])) for line in list(csv.reader(io.StringIO(old)))[1:]}
    assert len(excluded)==118
    data=[]
    for p in permutations(range(9)):
        a,b,c,d,e=p[:5]
        if a>b:continue
        order=tuple(p.index(i) for i in range(9))
        v=ck.combined(p,order,plan,code)
        if p in excluded:
            assert a<b<c<min(d,e) and v==118
            excluded.remove(p)
        if v<=120:continue
        first=ck.adjusted(order,local)
        raw=sum(W[i][j] for i,j in zip(order,order[1:]))
        m=min(raw,first,v)
        if m<=120:continue
        assert c>b and (max(d,e)<a or a<min(d,e)<max(d,e)<b)
        assert ck.loss(p)==0 and (m<=121 or c==8)
        s,q=b-a,c-b
        A,B,C=[(x-d)*(x-e) for x in (a,b,c)]
        data.append(p+(raw,first,v,m,s,q,A,B,C,abs(B-A)))
    assert not excluded
    buf=io.StringIO()
    out=csv.writer(buf,lineterminator='\n')
    out.writerow(list('abcdefghi')+['W','local','combined','minimum','s','q','Pa','Pb','Pc','M'])
    out.writerows(sorted(data))
    return buf.getvalue()

if __name__=='__main__':
    print(csv_text(),end='')
