"""Regenerate the machine-checkable evidence, then audit it independently."""
from pathlib import Path
import csv
from fractions import Fraction as Q
import json
import argparse

import audit
import crossings
import flat
import search
import degree9

OUT = Path(__file__).resolve().parent/'data'


def save(name, obj):
    (OUT/name).write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')


def table(name,columns,rows):
    with (OUT/name).open('w',newline='',encoding='utf8') as f:
        writer=csv.writer(f)
        writer.writerow(columns.split())
        writer.writerows(rows)


def isolate(weights):
    """Keep all 15 pair equalities, including those below the maximum."""
    from sympy import Poly, Symbol, QQ
    t=Symbol('t')
    parts=[Poly(sum(weights[j]*t**j for j in range(i,9,3)),t,domain=QQ)
           for i in range(3)]
    pairs=[]
    for i,j in [(0,1),(0,2),(1,2)]:
        diff=parts[i]-parts[j]
        for (l,h),mult in diff.intervals(eps=Q(1,10**14),inf=0):
            if h<=0:
                continue
            if l<=0 or mult!=1:
                raise ArithmeticError('nonpositive endpoint or repeated root')
            pairs.append((Q(l),Q(h),i,j))
    pairs.sort()
    if len(pairs)!=15 or any(p[1]>=q[0] for p,q in zip(pairs,pairs[1:])):
        raise ArithmeticError('inconclusive isolation')
    rows=[]
    for l,h,i,j in pairs:
        vals=flat.totals(weights,(l+h)/2)
        k=3-i-j
        # Other pair differences have no roots throughout this interval.
        if min(vals[i],vals[j])>vals[k]:
            kind='top'
        elif max(vals[i],vals[j])<vals[k]:
            kind='lower'
        else:
            raise ArithmeticError("indeterminate pair sign")
        rows.append(('ABC'[i]+'ABC'[j],kind,l,h,format(float((l+h)/2),'.11f')))
    return rows


def octic():
    d=json.loads((OUT/'octic.json').read_text())
    audit.audit_example(d)
    found=search.reconstruct()
    if found['weights']!=d['weights']:
        raise ArithmeticError('reconstruction mismatch')
    save('reconstruction.json',found)
    w=d['weights']
    probes=flat.witnesses(w,d['probes'])
    table('probes.csv','radius winner lead A B C',probes)
    roots=isolate(w)
    table('crossings.csv','pair kind lo hi decimal',roots)
    top=[r for r in roots if r[1]=='top']
    reference=flat.sturm_roots(w,digits=13)
    if len(top)!=len(reference) or len(top)!=12:
        raise ArithmeticError('root count mismatch')
    for index,((p,kind,l,h,_),(a,b,key)) in enumerate(zip(top,reference)):
        if p!=key or l>b or a>h or not (probes[index][0]<l<=h<probes[index+1][0]):
            raise ArithmeticError('certificate interval mismatch')
    print('Exact reconstruction, 13 probes, 15 pair crossings and 12 top roots verified.')


def profiles():
    rows=[]
    survivors=[]
    for d in range(8,19):
        records=crossings.scan(d)
        save(f'orders_{d}.json',records)
        stats=crossings.summary(d,records)
        for row in records:
            if 'exclusion' not in row:
                survivors.append([d,row['colours'],row['events'],row['winners'],row['roots']])
        lower=flat.lower(d)
        if d in (8,9):
            lower=12+(d==9)
        else:
            weights,points=flat.example(d)
            if len(flat.witnesses(weights,points))!=lower+1:
                raise ArithmeticError("failed lower certificate")
        rows.append([d,stats['initial'],stats['excluded'],stats['survivors'],lower,stats['upper']])
    table('bounds.csv','degree initial excluded survivors lower upper',rows)
    table('survivors.csv','degree colours events winners roots',survivors)
    return rows


def nonic():
    example=json.loads((OUT/'octic.json').read_text())
    p=[Q(u) for u in example['weights']]
    probes=[Q(t) for t in example['probes']]
    poly,xs=flat.join((p,probes),flat.EXAMPLES[1])
    rows=flat.witnesses(poly,xs)
    if len(rows)!=14:
        raise ArithmeticError('gluing failed')
    save('nonic_lower.json',dict(colours="ABCABCABCA",
         weights=list(map(str,poly)),probes=list(map(str,xs)),
         winners=''.join(r[1] for r in rows)))
    print("Degree 9 lower certificate has 13 strict changes.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--skip-grid',action='store_true',help='leave the separate degree-nine search untouched')
    a=p.parse_args()
    OUT.mkdir(exist_ok=True)
    octic()
    profiles()
    nonic()
    audit.run()
    if not a.skip_grid:
        grid=degree9.sweep()
        (OUT/'nonic_grid.json').write_text(json.dumps(grid,indent=2)+'\n',encoding='utf8')
        print('Finite nonic grid:',grid['tested'],'trials,',len(grid['solutions']),'hits.')


if __name__=='__main__':
    main()
