"""Positive-ray flat roots, with exact decisions and separated examples.

A coefficient list gives positive integer weights in ascending degree.
Colour i % 3 is used in the extremal examples.  To change colours, supply
them explicitly to totals() or sturm_roots().  SymPy is only used by the
separate Sturm check.  The lower certificates use integers and fractions.
"""
from fractions import Fraction as Q

# Ascent in powers. Each list of witnesses consists of strictly positive radii.
EXAMPLES = {
    8: ([401,1632,4477,7534,9490,8255,5374,2186,577],
        ['0.40','0.47','0.60','0.85','0.92','0.98','1.02','1.06','1.14','1.15','1.16','2','3']),
    1: ([1,1], ['0.5','2']),
    2: ([1,2,1], ['0.25','1','3']),
    3: ([20,39,39,20], ['0.5','0.8','1','1.25','2']),
    5: ([10000,18000,18400,10000,2500,407],
        ['0.5','0.9','1.14','1.4','2','3.5','3.8','5']),
    6: ([100000,290000,580029,670019,580029,290000,100000],
        ['0.5','0.7','0.95','0.985','0.995','1.005','1.015','1.05','1.4','2'])
}

def totals(weights, t, colours=None):
    if colours is None:
        colours = [i % 3 for i in range(len(weights))]
    if len(weights) != len(colours) or any(c not in range(3) for c in colours):
        raise ValueError('expected a colour 0,1,2 for each exponent')
    t = Q(t)
    out = [Q(0)]*3
    p = 1
    for w,c in zip(weights, colours):
        if w < 0:
            raise ValueError('weights must be nonnegative')
        out[c] += w*p
        p *= t
    return tuple(out)

def witnesses(weights, probes, colours=None):
    rows = []
    last = None
    for x in probes:
        t = Q(x)
        v = totals(weights, t, colours)
        a,b,_ = sorted(range(3),key=v.__getitem__,reverse=True)
        if t<=0 or v[a]<=v[b] or (last is not None and (last[0]>=t or last[1]==a)):
            raise ValueError('invalid winner certificate at '+str(t))
        rows.append((t,'ABC'[a],v[a]-v[b],*v))
        last = (t,a)
    return rows

def upper(d):
    """Proved universal positive-radius bound. Sharp for d <= 8."""
    if type(d) is not int or d<0:
        raise ValueError('expected nonnegative degree')
    if d < 4:
        return [0,1,2,4][d]
    if d in (8,9):
        return 2*d-4
    if 10<=d<=18:
        return 2*d-5
    return 2*d-3-int(d>=7 and d%3==1)

def packing(d):
    """Unbounded knapsack on degree. A block earns the certified gap count."""
    if type(d) is not int or d<0:
        raise ValueError('expected nonnegative degree')
    best=[(0,0)]
    for n in range(1,d+1):
        best.append(max((best[n-k][0]+len(points)-1,k)
                        for k,(_,points) in EXAMPLES.items() if k<=n))
    blocks=[]
    n=d
    while n:
        k=best[n][1]
        blocks.append(k)
        n-=k
    return best[d][0],blocks

def lower(d):
    return packing(d)[0]

def join(left, right):
    """Glue two cyclic-colour certificates at one exponent by scale separation."""
    p,xs = left
    q,ys = right
    d = len(p)-1
    # Rescale to a shared leading/constant weight 1.
    p = [Q(v)/p[-1] for v in p]
    q = [Q(v)/q[0] for v in q]
    xs,ys = list(map(Q,xs)), list(map(Q,ys))
    if not (witnesses(p,xs)[-1][1]=='ABC'[d%3] and witnesses(q,ys)[0][1]=='A'):
        raise ValueError('gluing needs the terminal and initial winners')
    scale = 2
    while True:
        w = p+[q[i]/scale**i for i in range(1,len(q))]
        if xs[-1]<scale*ys[0]:
            ok = True
            for rows,shift,factor in [(witnesses(p,xs),0,1),(witnesses(q,ys),d,scale)]:
                for y,label,*_ in rows:
                    v = totals(w,factor*y)
                    j = ('ABC'.index(label)+shift)%3
                    ok &= v[j] > max(v[(j+1)%3],v[(j+2)%3])
            if ok:
                probes = xs+[scale*y for y in ys[1:]]
                witnesses(w,probes)
                return w,probes
        scale *= 2

def example(d):
    if type(d) is not int or d<1:
        raise ValueError('expected positive degree')
    _,blocks=packing(d)
    w,xs = EXAMPLES[blocks[0]]
    result = (list(map(Q,w)),list(map(Q,xs)))
    for k in blocks[1:]:
        result = join(result,EXAMPLES[k])
    return result

def sturm_roots(weights, colours=None, digits=12):
    """Return all distinct positive top ties as exact rational isolating intervals.

    Square-free isolation of the union of pairwise zeros separates candidates.
    A gcd tests equality at the algebraic radius. The sign of each other
    difference is constant across that isolating interval.
    """
    from sympy import Poly, Symbol, QQ
    t = Symbol('t')
    if not weights or not any(weights) or any(w<0 for w in weights):
        raise ValueError('nonzero polynomial with nonnegative magnitudes required')
    if colours is None:
        colours = [i%3 for i in range(len(weights))]
    totals(weights,1,colours)
    p = [Poly(sum(Q(w)*t**i for i,(w,c) in enumerate(zip(weights,colours)) if c==j),
              t,domain=QQ) for j in range(3)]
    diffs = {(a,b):p[a]-p[b] for a,b in [(0,1),(0,2),(1,2)]}
    u = Poly(1,t,domain=QQ)
    for v in diffs.values():
        if v:
            u *= v
    u = u.sqf_part()
    if u.eval(0)==0:
        u = u.exquo(Poly(t,t,domain=QQ))
    ans = []
    for (l,h),mult in u.intervals(eps=Q(1,10**digits),inf=0):
        if h<=0:
            continue
        winners = {0,1,2}
        for (a,b),v in diffs.items():
            if not v:
                continue
            common = v.gcd(u)
            tied = (common.eval(l)==0 if l==h else
                    common.count_roots(l,h)-int(common.eval(l)==0)-int(common.eval(h)==0)>0)
            if not tied:
                test = v.eval((l+h)/2)
                if not test:
                    raise ArithmeticError('unresolved sign')
                winners.discard(a if test<0 else b)
        if len(winners)>1:
            ans.append((Q(l),Q(h),''.join('ABC'[j] for j in sorted(winners))))
    return ans

if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser(description='Check a flat polynomial example')
    p.add_argument('degree', type=int, choices=range(1,19))
    p.add_argument('--isolate',action='store_true')
    a=p.parse_args()
    w,xs=example(a.degree)
    print('Weights (ascending)', *w)
    print('radius, winner, exact lead')
    for t,c,gap,*_ in witnesses(w,xs):
        print(t,c,gap)
    print('Guaranteed',len(xs)-1,'Upper bound',upper(a.degree))
    if a.isolate:
        for l,h,tie in sturm_roots(w):
            print(tie,l,h,float((l+h)/2))
