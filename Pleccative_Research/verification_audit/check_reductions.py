"""Rebuild the deterministic inputs in Tables 44-46 and 53, no project imports.
Run with a path to Pleccative_Research. Fails on the uncorrected Table 53.
"""
from pathlib import Path
from random import Random
from statistics import median,mean
from sys import argv
import re
if not __debug__:raise RuntimeError("Enable assertions.")
root=Path(argv[1])
tex=next((root/"manuscript").glob("*Integrated.tex")).read_text(encoding='utf-8')
tables=['']+re.findall(r'\\begin\{table\}(.*?)\\end\{table\}',tex,re.S)
def entries(j):
    for line in tables[j].splitlines():
        if '&' in line and '\\' in line:
            yield [v.strip() for v in line.split(r'\\')[0].split('&')]
def word(n,limit,seed,runs=False):
    g=Random(seed)
    return [((3*i)//n if runs else g.randrange(3),g.randint(1,limit)) for i in range(n)]
def pos(s,a):return (s,a) if a else (0,0)
def add(p,q):
    a,b=p;x,y=q
    if a==x:return (a,b+y)
    if b>y:return (a,b-y)
    if b<y:return (x,y-b)
    return 0,0
def left(seq):
    p=(0,0)
    for q in seq:p=add(p,q)
    return p
def tree(seq):
    while len(seq)>1:
        nxt=[add(a,b) for a,b in zip(seq[::2],seq[1::2])]
        if len(seq)%2:nxt.append(seq[-1])
        seq=nxt
    return seq[0]
def chunk(seq,p):
    size=(len(seq)+p-1)//p
    return left(left(seq[i:i+size]) for i in range(0,len(seq),size))
def distance(a,b):return abs(a[1]-b[1]) if a[0]==b[0] else a[1]+b[1]
def show(x):
    s,n=x
    return '+|-'[s]+str(n) if n else '0'
def val(s):return s.split(r'\textsuperscript')[0].replace('$','').replace(r'\pl','|').strip()
def rules(seq):
    totals=[0]*3
    for c,z in seq:totals[c]+=z
    q=sorted(range(3),key=lambda x:(-totals[x],x))
    b=totals[q[0]]-totals[q[1]]
    m=totals[q[2]]
    t=list(enumerate(totals))
    return totals,dict(A=left(seq),B=chunk(seq,4),b=chunk(seq,8),C=tree(seq),
        D=pos(q[0],b),E=left(t),F=pos(q[0],abs(b-m%2)),T=pos(q[0],max(b-m,0)),
        S=left([t[j] for j in reversed(q)]))
def trials():
    pairs=['CA','BA','Bb','DA','DC','TD','ED','FD','EC']
    rows44=list(entries(44))[1:]
    rows45=list(entries(45))[-7:]
    rows46=list(entries(46))[-9:]
    for scenario in (0,1):
        scores=[[] for _ in pairs]
        for seed in range(2026,2126):
            seq=word(10000,9,seed,scenario)
            tot,k=rules(seq)
            if seed==2026:
                assert '('+','.join(map(str,tot))+')' in tex
                assert [show(chunk(seq,p)) for p in (1,2,3,4,5,8,16)]==list(map(val,rows44[scenario][1:]))
                for j,key in enumerate('ABCESFD'):
                    x,d=rows45[j][1+scenario*2:3+scenario*2]
                    assert (show(k[key]),distance(k[key],k['D']))==(val(x),int(re.sub('[^0-9]','',d))),(j,key)
            for score,(a,b) in zip(scores,pairs):score.append(distance(k[a],k[b]))
        for i,score in enumerate(scores):
            r=[str(sum(x>0 for x in score)),f'{mean(score):.1f}',f'{median(score):.1f}',str(max(score))]
            assert rows46[i][1+4*scenario:5+4*scenario]==r,(scenario,i,r,rows46[i])
    print('Tables 44-46, all 14 partition outputs, 14 strategy outputs with distances and 18 summaries of 100 trials agree.')
def million():
    t,k=rules(word(10**6,255,2026))
    print('Million-step ray totals',t,'first cancellation',t[1]-t[0])
    print('Result',show(k['E']),'distance from left',distance(k['E'],k['A']))
    rows=list(entries(53))[-6:]
    errors=[]
    for z,backend in enumerate(['python','numpy']):
        log=(root/'arithmetic/logs'/f'track2_{backend}_backend.log').read_text(encoding='utf-8')
        obs=log.split('n = 1,000,000',1)[1].splitlines()[2:8]
        assert len(rows)==len(obs)==6
        for i,(r,key,line) in enumerate(zip(rows,'ACBCDE',obs)):
            time,_,_,answer,dist=line.split()[-5:]
            assert show(k[key])==answer and distance(k[key],k['A'])==int(dist)
            if r[2+z]!=time or val(r[4])!=answer:
                errors.append((backend,r[0],val(r[4]),answer,r[2+z],time))
            if z==0:print(r[0],answer,'distance',dist,'CPU times',*r[2:4])
    print('Table 53 differences (backend, rule, printed value, computed value, printed time, logged time)',errors)
    if errors:raise SystemExit('Table 53 mismatch')
    print('All six result cells and 12 CPU statistics agree with both logs and recalculated outputs.')
trials()
million()
