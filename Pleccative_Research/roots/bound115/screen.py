"""Seven exceptional folds. Each array position represents a single fixed power order.
V is variation after the indicated deletions. disc counts the endpoint correction.
The matched-block test uses the smaller discount for the two operator orders.
"""
from itertools import permutations
from functools import reduce, lru_cache
import numpy as np
import collections, sys, csv
from pathlib import Path
tails=((1,-1,-1,1),(1,-1,1,-1),(1,-1,1,1))

@lru_cache(None)
def merge(A,B):
    allowed=set(A).intersection(B)
    ok=False
    for a in A:
        for b in B:
            if a*b<0 and a!=-b:
                allowed.update((a,b))
                ok=True
    return tuple(sorted(allowed)),ok

def signed(t):
    if isinstance(t,int):
        return [((1,),(t,),False)]
    L,R=map(signed,t)
    rows=[]
    for w,A,_ in L:
        for v,B,_ in R:
            for h in (-1,1):
                C,ok=merge(A,tuple(h*u for u in B))
                if C:rows.append((w+tuple(h*u for u in v),C,ok))
    return rows

if not __debug__:raise RuntimeError("Assertions are required")
R=np.array([p for p in permutations(range(9)) if p[0]<p[1]],dtype=np.int8)
assert len(R)==181440
O=np.argsort(R,axis=1).astype(np.int8)
a,b,c,d,e=R[:,:5].T.astype(np.int64)

@lru_cache(None)
def masks(E):
 m=np.ones_like(R)
 for j in E:m*=np.sign(R-R[:,int(j),None])
 i=O[np.take_along_axis(m,O,axis=1)!=0].reshape(len(R),-1)
 return i,np.take_along_axis(m,i,axis=1)
@lru_cache(None)
def V(s,E=''):
 i,x=masks(E)
 h=x*np.array(s,dtype=np.int8)[i]
 return (h[:,1:]!=h[:,:-1]).sum(axis=1,dtype=np.int8)
def minimum(*args):return reduce(np.minimum,args)
G=1+(c>b)
H=np.where(c<b,5,np.where(c<d,4,3))
A=(a-d)*(a-e)
B=(b-d)*(b-e)
C=(c-d)*(c-e)
M=abs(B-A)
s,q=b-a,c-b
bad=(abs(q)*M>s*A)|(abs(q+s)*M>s*B)
idx=q>0
# These exponentiations use arbitrary-precision integers.
u,v=s[idx].astype(object),q[idx].astype(object)
bad[idx]|=np.array(M[idx].astype(object)**u*(u+v)**(u+v)>C[idx].astype(object)**u*u**u*v**v,dtype=bool)
loss=np.where((A<0)|(B<0)|(C<0),4,np.where(bad,2,0))
def hvar(w):
 signs=np.array(w)[np.argsort(R[:,:4],axis=1)]
 return (signs[:,1:]!=signs[:,:-1]).sum(axis=1)
H2=minimum(H,hvar([-1,1,1,-1])+hvar([1,-1,1,-1]))
H2=np.where((c<d)&(d<a),minimum(H2,3),H2)
def extreme(w,E,last):
 i,x=masks(E)
 j=-1 if last else 0
 v=i[:,j]
 y=x[:,j]*np.array(w[:3]+(1,1)+w[5:])[v]
 return y*np.where(v==3,w[3],np.where(v==4,w[4],1))
def pay(L,R,E):
 z=np.zeros(len(a),dtype=int)
 for last,w in enumerate((L,R)):
  prev=extreme(w,'',last)
  for j in range(len(E)):
   new=extreme(w,E[:j+1],last)
   z+=(new!=prev)if last else(new==prev)
   prev=new
 return z
def disc(L,R,E):
 return np.minimum(pay(L,R,E+'01'),pay(L,R,E+'10')) if E=='43' else np.maximum(pay(L,R,E+'01'),pay(L,R,E+'10'))
def simple(x):
 # Continuous pair with a negative sign at either extreme occupied by a or b.
 endpoints=np.array((-1,-1)+x[2:])[O]
 value=4+V(x,'01')
 return value-((value+(endpoints[:,0]!=endpoints[:,-1]))%2)
def local(L,base=False):
 if len(L)==1:return V(L[0])
 x,y=L[:2]
 assert x[:2]==(-1,1) and y[:2]==(1,-1) and x[2:]==y[2:]
 pair=minimum(simple(x),V(x)+V(y),4+V(x,'01')-disc(x,y,''))
 if len(L)==2:return simple(x) if base else pair
 assert len(L)==3
 z=L[2]
 assert y[3]==-1 and z[:4]==(1,-1,1,1) and y[4:]==z[4:]
 value=5+G+V(x,'013')
 if base:return value
 return minimum(pair+V(z),value-disc(x,y[:3]+(np.where(b>c,1,-1),)+y[4:],'3'),V(x)+1+V(y,'3')+G-(extreme(y[:3]+(np.where(b>c,1,-1),)+y[4:],'',1)!=extreme(y,'3',1)))
def separate(L):
 return sum(local([s for s in L if s[4]==i])for i in (1,-1)if any(s[4]==i for s in L))
def inverted(T):return tuple(-x for x in T)
def solve(name):
 tree=reduce(lambda x,y:(x,y),[ord(z)-64 for z in name])
 words=sorted(tuple(v*w[2] for v in w) for w,_,ok in signed(tree) if ok)
 groups=collections.defaultdict(list)
 for w in words:groups[w[5:]].append(w)
 assert sum(map(len,groups.values()))==len(set(words))
 total=np.zeros(len(R),dtype=np.int64)
 joint=total.copy()
 matched=set()
 used=set()
 common={(-1,1,1,-1,1),(1,-1,1,-1,1),(1,-1,1,1,-1)}
 X=name[4]
 assert X in 'BC' and name[:4]=='ABCA'
 extra={(-1,1,1,-1,-1),(1,-1,1,-1,-1)} if X=='B' else {(1,-1,1,1,1)}
 for T,L in groups.items():
  if len(L)<4:continue
  if name=='ABCABACBA':
   assert {w[:5]for w in L}=={(j,-j,1,-1,k)for j in (1,-1)for k in (1,-1)}
   total+=minimum(separate(L),5+H+V(L[0],'014'))
   used.add(T)
   continue
  assert inverted(T) in groups
  other=groups[inverted(T)]
  assert {s[:5]for s in L}==common|extra and {s[:5]for s in other}==common
  assert not used.intersection({T,inverted(T)})
  used.update((T,inverted(T)))
  matched.add(T)
  h,h2=(H,H2)if X=='B' else (2,2)
  x,y,z=(-1,1,1,-1,1)+T,(1,-1,1,-1,1)+T,other[0]
  r=(1,-1)+z[2:]
  Jp,Jm=V(x,'0134'),V(z,'0134')
  ordinary=16+Jp+Jm+2*G+h
  joint+=ordinary

  def mat(w,plus):
   # minus chain has sign -e on I and no additional switches
   l=w[:4]+((np.where((c<a)&(c<d),-1,1)if X=='B' and plus else 1),)+w[5:]
   rr=y[:3]+(np.where(b>c,1,-1),np.where(b>c,-1,1))+w[5:]
   if plus and X=='B':rr=rr[:4]+(np.where((b>c)|(c>d),-1,1),)+rr[5:]
   if plus and X=='C':rr=rr[:4]+(np.where((b>c)&(b<d),-1,1),)+rr[5:]
   base=8+V(w,'0134')-disc(l,rr,'43')
   L=1+V(w,'4')-(extreme(l,'',0)==extreme(w,'4',0)) if plus and X=='B' else V(w)
   right=(1,-1)+w[2:]
   R=2+V(right,'34')-(extreme(rr,'',1)!=extreme(rr,'4',1))-(extreme(rr,'4',1)!=extreme(rr,'43',1))
   return base,L+R
  o,p=mat(x,True)
  u,v=mat(z,False)
  raw=minimum(o,p)+minimum(u,v)+h+2*G
  global_v=o+u+2*G+h
  alt=minimum(separate(L)+separate(other),raw)
  total+=minimum(alt,global_v+h2-h-loss)
 for T,L in groups.items():
  if T not in used:
   assert len(L)<=3
   total+=local(L)
   joint+=local(L,True)
 if name=='ABCABCABC':
  assert set(tails)==matched and len(groups)==10
  for eta in (1,-1):
   U=(1,1,-1,eta)
   assert {s[:5]for s in groups[inverted(U)]}=={(-1,1,1,-1,1),(1,-1,1,-1,1)}
   assert {s[:5]for s in groups[U]}=={(-1,1,1,-1,-1),(1,-1,1,-1,-1),(1,-1,1,1,-1)}
 print(f'{name}: words {len(words)}, peak {max(total)}, above 115 = {sum(total>115)}')
 return total,joint



def run():
 for name in ('ABCABCABA','ABCABACBA','ABCABCACB','ABCABCBAC','ABCACBACB','ABCACBCAB'):
  totals,_=solve(name)
  assert max(totals)<=115
 totals,raw=solve('ABCABCABC')
 return [(tuple(map(int,R[i])),int(totals[i]),int(raw[i]),int(G[i]),int(H[i]),int(H2[i]),int(loss[i]))
          for i in np.flatnonzero(totals>115)]
if __name__=='__main__':print(len(run()),'orders sent to the scalar check')
