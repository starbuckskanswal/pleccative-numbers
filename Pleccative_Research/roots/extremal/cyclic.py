"""List exactly the orders with grouped score 141 on the cyclic comb.
Print CSV to standard output. The first leaf has colour A, the second B.
"""
from itertools import permutations
from functools import reduce
import csv,sys
from grouped import upper, matrix, plan, compile_plan, breakdown

def rows():
    # Tree positions 0 through 8 go from the innermost A to the final C.
    tree=reduce(lambda sub,x:(sub,x),[1,2,3]*3)
    words=[s for s,_,ok in upper.expand(tree) if ok]
    assert len(words)==34
    E=matrix(words)
    tables=compile_plan(plan(words,(0,1,2,3)))
    found=[]
    for order in permutations(range(9)):
        if order[0]>order[-1]:continue
        raw=sum(E[a][b] for a,b in zip(order,order[1:]))
        if raw<=131:continue
        pieces=breakdown(order,tables)
        costs=[f+v for _,_,f,v in pieces]
        total=sum(costs)
        assert total<=141
        if total==141:
            powers=[order.index(k) for k in range(9)]
            found.append(powers+[raw]+costs+[total])
    assert len(found)==26
    return sorted(found)

def csv_text():
    import io
    buf=io.StringIO()
    out=csv.writer(buf,lineterminator='\n')
    out.writerow(['power_at_leaf_'+str(i) for i in range(9)]+
                 ['raw','singletons','pairs','triples','grouped'])
    out.writerows(rows())
    return buf.getvalue()

if __name__=='__main__':
    sys.stdout.write(csv_text())
