"""Orders at the maximum of the simultaneous-cut estimate.
For the cyclic comb only. No implication that a coefficient list attains this.
"""
import csv,io
from itertools import permutations
from functools import reduce
from collections import Counter
import upper,grouped,joint

def csv_text():
    t=reduce(lambda t,c:(t,c),[1,2,3]*3)
    rows=[w for w,_,ok in upper.expand(t) if ok]
    W=grouped.matrix(rows)
    groups=grouped.plan(rows,(0,1,2,3))
    first=grouped.compile_plan(groups)
    table,n3,pairs=joint.blocks('ABCABCABC')
    data=[]
    scores=Counter()
    for order in permutations(range(9)):
        if order.index(0)>order.index(1):continue
        powers=tuple(order.index(i) for i in range(9))
        a,b,c,d,e=powers[:5]
        G=1+(b<c)
        H=5 if c<b else 4 if c<d else 3
        delta=int(b<c<d and e<c)
        value=joint.score(order,table)+3*(2*G+H-delta)+n3*G
        for w in pairs:
            sign=[w[i] if i>=2 else -1 for i in order]
            new=[w[i]*(-1 if a<j<b else 1) for j,i in enumerate(order) if i>=2]
            value-=int(sign[0]*sign[-1]!=new[0]*new[-1])
        scores[value]+=1
        if value!=124:continue
        raw=sum(W[j][i] for i,j in zip(order,order[1:]))
        pieces=grouped.breakdown(order,first)
        local=sum(b+v-count*(k==3) for k,count,b,v in pieces)
        data.append(powers+(raw,local,value,min(raw,local,value)))
    assert len(data)==118 and max(scores)==124
    buf=io.StringIO()
    out=csv.writer(buf,lineterminator='\n')
    out.writerow(list('abcdefghi')+['W','local','joint','minimum'])
    out.writerows(sorted(data))
    return buf.getvalue()

if __name__=='__main__':
    print(csv_text(),end='')
