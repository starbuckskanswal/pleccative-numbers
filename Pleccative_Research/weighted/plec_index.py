"""An exact static index for left-associated three-ray sums. Python 3.10+.

A, B, C stand for positive, negative and pleccative. A point is (ray, length).
Lengths may be nonnegative integers or fractions.Fraction. The origin is
(None, 0). The endpoints of query(left, right, ...) use Python's half-open
slice convention. A cell budget gives an exact replay fallback.

Run "python plec_index.py" for a worked example.
"""
from bisect import bisect_left, bisect_right
from fractions import Fraction
from math import gcd, lcm

RAYS="ABC"
ZERO=(None,0)

def _point(p):
    r,x=p
    if type(x) not in (int,Fraction) or x<0:
        raise ValueError("Use a nonnegative int or Fraction as the length")
    if r not in ('A','B','C') and not (r is None and x==0):
        raise ValueError("Use A, B or C, or (None, 0) for zero")
    return (r,x) if x else ZERO

def add(a,b):
    """Binary combination of validated points."""
    r,x=a
    s,y=b
    if not x:return b
    if not y:return a
    if r==s:return r,x+y
    if x>y:return r,x-y
    if y>x:return s,y-x
    return ZERO

def replay(word,incoming=ZERO):
    p=_point(incoming)
    for v in word:
        p=add(p,_point(v))
    return p

def grid_bound(word):
    """Sum of ceil(a_i / suffix_gcd_after_i), with last contribution one."""
    g=total=0
    for _,a in reversed(word):
        if not a:continue
        if not g:
            total,g=1,a
        else:
            total+=-((-a)//g)
            g=Fraction(gcd(g.numerator,a.numerator),lcm(g.denominator,a.denominator))
    return total

class CellLimit(Exception):
    """The optional maximum number of stored cells has been reached."""

class _MinTree:
    def __init__(self,h):
        self.n=len(h)
        self.m=1<<(len(h)-1).bit_length()
        self.v=[max(h)]*(2*self.m)
        self.v[self.m:self.m+len(h)]=h
        for j in range(self.m-1,0,-1):
            self.v[j]=min(self.v[2*j],self.v[2*j+1])
    def first(self,left,right,threshold):
        """First position in [left,right] strictly below threshold."""
        def visit(j,l,r):
            if r<=left or l>right or self.v[j]>=threshold:return None
            if l+1==r:return l
            mid=(l+r)//2
            a=visit(j*2,l,mid)
            if a is not None:return a
            return visit(j*2+1,mid,r)
        return visit(1,0,self.m)

class _Forest:
    """Cell parent paths and affine coordinates. Node 0 means no parent."""
    def __init__(self,word,limit):
        n=len(word)
        self.n=n
        self.r=[None]+[s for s,_ in word]
        self.a=[0]+[x for _,x in word]
        self.H={}
        down={}
        for s in RAYS:
            h=[0]
            for r,x in word:h.append(h[-1]+(x if r==s else -x))
            self.H[s]=h
            nxt=[0]*(n+1)
            stack=[]
            for i in range(n,-1,-1):
                while stack and h[stack[-1]]>=h[i]:stack.pop()
                if stack:nxt[i]=stack[-1]
                stack.append(i)
            down[s]=nxt
        self.start=[0]*(n+1)
        self.stop=[0]*(n+1)
        self.time=[n+1]
        self.end=[0]
        self.parent=[0]
        self.sign=[1]
        self.offset=[0]
        def push(i,hi,p,D):
            if limit is not None and len(self.end)>limit:raise CellLimit()
            assert hi>0 and (len(self.end)==self.start[i] or hi>self.end[-1])
            self.end.append(hi)
            self.time.append(i)
            self.parent.append(p)
            self.sign.append(-self.sign[p] if p else 1)
            self.offset.append(self.offset[p]+self.sign[p]*D if p else 0)
        for i in range(n,0,-1):
            self.start[i]=len(self.end)
            r=self.r[i]
            h=self.H[r]
            nxt=down[r]
            j=nxt[i]
            left=0
            cap=self.a[i]
            while j and left<cap:
                D=h[i]-h[j]
                right=min(cap,D)
                assert left<right and D-left<=self.a[j]
                # The parent coordinate y=D-x decreases through [lo,hi].
                lo,hi=D-right,D-left
                begin=self.start[j]
                last=self.stop[j]
                p=begin if lo==0 else bisect_right(self.end,lo,begin,last)
                q=p
                while self.end[q]<hi:q+=1
                for v in range(q,p-1,-1):
                    lower=self.end[v-1] if v>begin else 0
                    push(i,min(right,D-lower),v,D)
                left=right
                j=nxt[j]
            if left<cap:push(i,cap,0,0)
            self.stop[i]=len(self.end)
            assert self.end[-1]==cap
        self.K=len(self.end)-1
        self._paths()
        self.minima={r:_MinTree(h)for r,h in self.H.items()}

    def _paths(self):
        k=self.K
        size=[1]*(k+1)
        heavy=[0]*(k+1)
        for u in range(k,0,-1):
            p=self.parent[u]
            if p:
                size[p]+=size[u]
                if not heavy[p] or size[u]>size[heavy[p]]:
                    heavy[p]=u
        self.pos=[0]*(k+1)
        self.top=[0]*(k+1)
        self.nodes=[]
        self.times=[]
        for u in range(1,k+1):
            if heavy[u]:continue
            first=len(self.nodes)
            while True:
                self.pos[u]=len(self.nodes)
                self.nodes.append(u)
                self.times.append(self.time[u])
                p=self.parent[u]
                if not p or heavy[p]!=u:break
                u=p
            for j in range(first,len(self.nodes)):
                self.top[self.nodes[j]]=u
        assert len(self.nodes)==k

    def last_node(self,u,right):
        while True:
            t=self.top[u]
            if self.time[t]>right:
                j=bisect_right(self.times,right,self.pos[u],self.pos[t]+1)-1
                return self.nodes[j]
            p=self.parent[t]
            if not p or self.time[p]>right:return t
            u=p

    def query(self,left,right,incoming):
        r,x=incoming
        if not x:
            i=left+1
            x=self.a[i]
        else:
            h=self.H[r]
            target=h[left]-x
            i=self.minima[r].first(left+1,right,target)
            if i is None:
                y=h[right]-target
                return (r,y) if y else ZERO
            x=target-h[i]
        u=bisect_left(self.end,x,self.start[i],self.stop[i])
        v=self.last_node(u,right)
        i=self.time[v]
        r=self.r[i]
        h=self.H[r]
        y=self.sign[v]*(self.sign[u]*x+self.offset[u]-self.offset[v])
        y+=h[right]-h[i]
        assert y>=0
        return (r,y) if y else ZERO

class FoldIndex:
    """Static exact index. The budget counts cells, not bytes.

    If a budget is exceeded, partial tables are discarded and the immutable
    word is kept for direct replay. Set fallback=False to raise CellLimit.
    """
    def __init__(self,word,max_cells=1_000_000,fallback=True):
        if max_cells is not None and (type(max_cells)!=int or max_cells<0):
            raise ValueError('max_cells must be a nonnegative integer or None')
        self.boundary=[0]
        items=[]
        for term in word:
            p=_point(term)
            if p[1]:items.append(p)
            self.boundary.append(len(items))
        self.word=tuple(items)
        self._forest=None
        try:
            self._forest=_Forest(self.word,max_cells)
        except CellLimit:
            if not fallback:raise
        self.mode='index' if self._forest is not None else 'replay'
        self.cells=self._forest.K if self._forest is not None else 0

    def query(self,left,right,incoming=ZERO):
        if type(left)!=int or type(right)!=int or not 0<=left<=right<len(self.boundary):
            raise ValueError('Expected 0 <= left <= right <= length')
        p=_point(incoming)
        a,b=self.boundary[left],self.boundary[right]
        if a==b:return p
        if self._forest is not None:return self._forest.query(a,b,p)
        for j in range(a,b):p=add(p,self.word[j])
        return p

class RunIndex:
    """Constant-operation queries from zero when maximal run totals never decrease."""
    def __init__(self,word):
        self.boundary=[0]
        self.mass=[0]
        self.ids=[]
        self.rays=[]
        self.first=[]
        for item in word:
            r,a=_point(item)
            if a:
                if not self.rays or r!=self.rays[-1]:
                    self.rays.append(r)
                    self.first.append(len(self.ids))
                self.ids.append(len(self.rays)-1)
                self.mass.append(self.mass[-1]+a)
            self.boundary.append(len(self.ids))
        self.first.append(len(self.ids))
        self.alt=[0]
        previous=0
        for k,(a,b) in enumerate(zip(self.first,self.first[1:])):
            total=self.mass[b]-self.mass[a]
            if total<previous:
                raise ValueError("Run totals decrease. Use FoldIndex for this word.")
            previous=total
            self.alt.append(self.alt[-1]+(-total if k%2 else total))

    def query(self,left,right):
        if type(left)!=int or type(right)!=int or not 0<=left<=right<len(self.boundary):
            raise ValueError('Expected 0 <= left <= right <= length')
        a,b=self.boundary[left],self.boundary[right]
        if a==b:return ZERO
        i,j=self.ids[a],self.ids[b-1]
        if i==j:return self.rays[i],self.mass[b]-self.mass[a]
        trim=self.mass[a]-self.mass[self.first[i]]
        y=self.alt[j]-self.alt[i]+(trim if i%2 else -trim)
        if j%2==0:y=-y
        assert y>=0
        tail=self.mass[b]-self.mass[self.first[j]]
        return add((self.rays[j-1],y),(self.rays[j],tail))

class BlockIndex:
    """Linear-space alternative for arbitrary input, including incoming states.

    Take the longest block for which all zero-start intervals obey the
    alternating formula. For arbitrary input find one strict loss per block,
    then use that formula. A zero-start query returns immediately if its
    first ray never loses strictly.
    """
    def __init__(self,word):
        self.boundary=[0]
        self.word=[]
        self.M=[0]
        self.Z=[0]
        self.beg=[]
        self.rays=[]
        self.run=[]
        for item in word:
            r,x=_point(item)
            if x:
                if not self.rays or self.rays[-1]!=r:
                    self.beg.append(len(self.word))
                    self.rays.append(r)
                self.word.append((r,x))
                self.run.append(len(self.rays)-1)
                self.M.append(self.M[-1]+x)
                self.Z.append(self.Z[-1]+(x if len(self.rays)%2 else -x))
            self.boundary.append(len(self.word))
        n=len(self.word)
        self.beg.append(n)
        self.H={}
        self.loss=[n+1]*n
        for s in RAYS:
            h=[0]
            for r,x in self.word:h.append(h[-1]+(x if s==r else -x))
            self.H[s]=h
            stack=[n]
            for i in range(n-1,-1,-1):
                while stack and h[stack[-1]]>=h[i]:stack.pop()
                if self.word[i][0]==s and stack:self.loss[i]=stack[-1]
                stack.append(i)
        self.block=[]
        self.blocks=[]
        breaks=[0] if n else []
        low=high=0
        for i in range(len(self.rays)-1):
            end=self.beg[i+1]
            value=self.Z[end]
            low=min(low,value)
            high=max(high,value)
            if i and self.rays[i-1]!=self.rays[i+1]:
                if (i%2 and value>low) or (i%2==0 and value<high):
                    breaks.append(end)
                    low=high=value
        breaks.append(n)
        self.breaks=breaks
        for a,b in zip(breaks,breaks[1:]):
            self.block.extend([len(self.blocks)]*(b-a))
            trees={s:_MinTree(h[a+1:b+1])for s,h in self.H.items()}
            self.blocks.append((a,b,trees))

    def _part(self,a,b,p,base,trees):
        s,x=p
        if x:
            h=self.H[s]
            t=h[a]-x
            j=trees[s].first(a-base,b-1-base,t)
            if j is None:
                y=h[b]-t
                return (s,y) if y else ZERO
            j+=base+1
            y=t-h[j]
            # Effective starting boundary inside step j, with suffix length y.
            z0=self.Z[j]+(y if self.run[j-1]%2 else -y)
        else:
            z0=self.Z[a]
        q=self.run[b-1]
        z=self.Z[b]-z0
        if q%2:z=-z
        if z>0:return self.rays[q],z
        if z<0:return self.rays[q-1],-z
        return ZERO

    def query(self,left,right,incoming=ZERO):
        if type(left)!=int or type(right)!=int or not 0<=left<=right<len(self.boundary):
            raise ValueError('Expected 0 <= left <= right <= length')
        p=_point(incoming)
        a,b=self.boundary[left],self.boundary[right]
        if a==b:return p
        if not p[1] and b<self.loss[a]:
            s=self.word[a][0]
            y=self.H[s][b]-self.H[s][a]
            return (s,y) if y else ZERO
        while a<b:
            base,end,trees=self.blocks[self.block[a]]
            c=min(b,end)
            p=self._part(a,c,p,base,trees)
            a=c
        return p

if __name__=='__main__':
    w=[('A',7),('B',4),('C',8),('A',3),('B',5)]
    idx=FoldIndex(w)
    print('Mode',idx.mode,'cells',idx.cells,'grid bound',grid_bound(w))
    for l,r,p in [(0,5,ZERO),(1,5,('C',Fraction(3,2))),(0,3,('A',2))]:
        y=idx.query(l,r,p)
        assert y==replay(w[l:r],p)
        print(f'[{l},{r}) from {p} gives {y}')
    for i in range(1,len(w)+1):
        f=idx._forest
        print('Boundary',i,'right endpoints',f.end[f.start[i]:f.stop[i]])
