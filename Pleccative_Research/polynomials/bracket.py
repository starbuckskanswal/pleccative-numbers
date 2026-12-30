"""Count all roots of radius > 2 on a chosen ray for the Round 8 family.

A tree has integer leaves (exponents) and binary tuple nodes.  Coefficients
are indexed in ASCENDING powers, with magnitudes 1 except 2 at d-1.
The proof is in the accompanying paper. All counts are exact integers.
"""
from fractions import Fraction as Q
from math import comb

def comb_tree(d):
    node=(d,d-1)
    for j in range(d-2,-1,-1):
        node=(node,j)
    return node

def extremal(d, rays=3):
    if type(d)!=int or d<2 or type(rays)!=int or rays<2:
        raise ValueError('expected degree and number of rays >= 2')
    # Positive input. Digits immediately after the head cycle backwards.
    return tuple((j-d+1)%rays for j in range(d-1))+(rays-1,0)

def fib(n):
    a,b=0,1
    for _ in range(n):
        a,b=b,a+b
    return a

def update(v,j):
    return tuple(0 if i==j else u+v[j] for i,u in enumerate(v))

def count(signs, tree=None, ray=0, rays=3):
    """Any permutation and any fixed bracketing. Linear in nodes for fixed s.

    At the join of powers d,d-1 record the first lower digit if already
    included. Outside that join only record maxima of the reverse walk act.
    """
    d=len(signs)-1
    if type(rays)!=int or rays<2 or d<2:
        raise ValueError('degree and number of rays must be >= 2')
    if any(type(j)!=int or not 0<=j<rays for j in (*signs,ray)):
        raise ValueError('bad ray index')
    tags=tuple((v+j*ray)%rays for j,v in enumerate(signs))
    a,b=tags[d],tags[d-1]
    tree=comb_tree(d) if tree is None else tree
    work=[(tree,False)]
    vals=[]
    seen=set()
    steps=[]
    side=None
    while work:
        t,ready=work.pop()
        if type(t)==int:
            if not 0<=t<=d or t in seen:
                raise ValueError('invalid or repeated exponent')
            seen.add(t)
            vals.append((t,int(t>=d-1),t==d-2))
        elif type(t)!=tuple or len(t)!=2:
            raise ValueError('expected a binary node')
        elif not ready:
            work.extend([(t,True),(t[1],False),(t[0],False)])
        else:
            v,u=vals.pop(),vals.pop()
            if u[0]<v[0]:
                u,v=v,u
            if u[1]==2:
                steps.append(v[0])
            elif u[1]==v[1]==1:
                if u[2]:
                    side='A'
                if v[2]:
                    side='B'
            vals.append((u[0],u[1]+v[1],u[2] or v[2]))
    if len(seen)!=d+1:
        raise ValueError('the tree must use every exponent once')
    if a==b:
        return 0
    if (side=='A' and tags[d-2]==a) or (side=='B' and tags[d-2]!=b):
        return 0
    if not steps:
        return 1
    record=-1
    v=None
    for k in reversed(steps):
        if k>record:
            key=tags[k]
            if v is None:
                v=tuple(int(i!=key) for i in range(rays))
            else:
                v=update(v,key)
            record=k
    return v[a] if side is None else v[a]+v[b]

def candidates(d):
    """All signed tail candidates, leading sign positive. For small checks."""
    from itertools import product
    for tail in product((-1,1),repeat=d-2):
        yield (1,)+tail

def bracket_value(t,signs,tree,ray=0,rays=3):
    """Direct integer evaluation at rational radius, scaled by denominator^d."""
    d=len(signs)-1
    a,b=Q(t).as_integer_ratio()
    if a<0:
        raise ValueError('radius must be nonnegative')
    work=[(tree,False)]
    stack=[]
    while work:
        node,done=work.pop()
        if isinstance(node,int):
            stack.append(((signs[node]+node*ray)%rays,(1+(node==d-1))*a**node*b**(d-node)))
        elif not done:
            work.extend([(node,True),(node[1],False),(node[0],False)])
        else:
            (i,u),(j,v)=stack.pop(),stack.pop()
            if u<v:
                i,u,j,v=j,v,i,u
            stack.append((i,u+v if i==j else u-v))
    i,u=stack[0]
    return (i if u else 0,Q(u,b**d))

def residual(t,word):
    """Sign of t^d - 2 t^(d-1) - sum word[i] t^(d-2-i)."""
    a,b=t.as_integer_ratio()
    val=a-2*b
    power=b
    for sign in word:
        power*=b
        val=val*a-sign*power
    return val

def isolate(word,bits=60):
    lo,hi=Q(2),Q(3)
    for _ in range(bits):
        t=(lo+hi)/2
        if residual(t,word)>0:
            hi=t
        else:
            lo=t
    if not residual(lo,word)<0<residual(hi,word):
        raise ArithmeticError('interval failed')
    return lo,hi

def comb_words(signs,ray=0,rays=3):
    """Yield signed tail words of every outer root for a descending comb.

    Expansion is output-sensitive only in small examples. Use count() for
    large d. Keep sign orientation local during each inverse step.
    """
    d=len(signs)-1
    tags=[(c+j*ray)%rays for j,c in enumerate(signs)]
    if tags[-1]==tags[-2]:
        return
    todo=[(1,i,(1,)) for i in range(rays) if i!=tags[0]]
    while todo:
        j,i,w=todo.pop()
        if j==d-1:
            if i==tags[d]:
                yield w
        elif i==tags[j]:
            flipped=(1,)+tuple(-x for x in w)
            todo.extend((j+1,s,flipped) for s in range(rays) if s!=i)
        else:
            todo.append((j+1,i,(1,)+w))

def comb_roots(d,bits=60):
    """Rational brackets, increasing by radius, for the extremal positive comb."""
    if not 2<=d<=22:
        raise ValueError('interval export is limited to degrees 2 through 22')
    signs=extremal(d)
    words=sorted(comb_words(signs))
    if len(words)!=count(signs):
        raise ArithmeticError('branch count failed')
    prev=Q(2)
    for w in words:
        l,h=isolate(w,bits)
        if l<=prev:
            raise ArithmeticError('increase isolation bits')
        prev=h
        yield w,l,h

def trees(seq):
    if len(seq)==1:
        yield seq[0]
    for i in range(1,len(seq)):
        for a in trees(seq[:i]):
            for b in trees(seq[i:]):
                yield (a,b)

def forest(n,k):
    """[z^n] T(z)^k, where T=z+T^2."""
    return Q(k*comb(2*n-k,n),2*n-k) if 1<=k<=n else Q(int(n==k==0))

def moments(d):
    """Probability N>0 and first three raw moments for descending random trees."""
    if type(d)!=int or d<2:
        raise ValueError('expected degree >= 2')
    n=d+1
    total=forest(n,1)
    b0=forest(n-1,2)*Q(2,9)
    out=[b0]*4
    S,S2,Q2,S3,SQ=map(Q,[2,4,2,8,4])
    for m in range(1,d):
        a=forest(n-2,m)
        b=forest(n-1,m+2)
        out[0]+=a*Q(4,9)+b*Q(2,9)
        out[1]+=a*(2*S/9)+b*(4*S/27)
        out[2]+=a*(2*Q2/9)+b*(2*(S2+Q2)/27)
        out[3]+=a*((-S3+3*SQ)/9)+b*((S3+3*SQ)/27)
        S=4*S/3
        S2,Q2=(5*S2+Q2)/3,(2*S2+2*Q2)/3
        S3,SQ=(11*S3+9*SQ)/6,(5*S3+7*SQ)/6
    return tuple(v/total for v in out)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description='Outer roots of the extremal family')
    parser.add_argument('degree',type=int)
    parser.add_argument('--rays',type=int,default=3)
    parser.add_argument('--roots',action='store_true',help='isolate all positive outer roots for s=3, d<=22')
    parser.add_argument('--random',action='store_true',help='three-ray Catalan model, d<=1000')
    a=parser.parse_args()
    if not (2<=a.degree<=5000 and 2<=a.rays<=100):
        parser.error('expected 2<=degree<=5000, 2<=rays<=100')
    if a.roots and (a.rays!=3 or a.degree>22):
        parser.error('--roots requires three rays and degree at most 22')
    if a.random and (a.rays!=3 or a.degree>1000):
        parser.error('--random requires three rays and degree at most 1000')
    print('Roots on the positive ray above 2:',count(extremal(a.degree,a.rays),rays=a.rays))
    if a.roots:
        for w,l,h in comb_roots(a.degree):
            print(''.join('+' if c>0 else '-' for c in w),l,h,float((l+h)/2))
    if a.random:
        print('Random tree and signs, P(N>0), E[N], E[N^2], E[N^3]')
        print(*[float(x) for x in moments(a.degree)])
