"""Exhaustive seven-fold screen and certificate verification, integer data only.
Run python folds.py, or add --generate to discover proof multipliers again.
"""
from itertools import permutations
from functools import reduce, lru_cache
import numpy as np
import collections, sys, csv
from pathlib import Path
from sparse import signed
from caps import audit,tails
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
def low(s,E=''):
 i,x=masks(E)
 return x[:,0]*np.array(s,dtype=np.int8)[i[:,0]]
def gain(s,E):
 prev=low(s)
 v=np.zeros(len(R),dtype=np.int8)
 for i in range(len(E)):
  l=low(s,E[:i+1])
  v+=prev==l
  prev=l
 return v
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
special=(a==6)&(b==7)&(c==8)&(np.minimum(d,e)==1)&(np.maximum(d,e)==2)
assert np.all(loss[special]==0)
H2=np.where(special,1,H2)

def simple(x):
 # Continuous pair with a negative sign at either extreme occupied by a or b.
 endpoints=np.array((-1,-1)+x[2:])[O]
 value=4+V(x,'01')
 return value-((value+(endpoints[:,0]!=endpoints[:,-1]))%2)
def local(L,base=False):
 if len(L)==1:return V(L[0])
 x,y=L[:2]
 assert x[:2]==(-1,1) and y[:2]==(1,-1) and x[2:]==y[2:]
 pair=minimum(simple(x),V(x)+V(y),4+V(x,'01')-np.maximum(gain(x,'01'),gain(x,'10')))
 if len(L)==2:return simple(x) if base else pair
 assert len(L)==3
 z=L[2]
 assert y[3]==-1 and z[:4]==(1,-1,1,1) and y[4:]==z[4:]
 value=5+G+V(x,'013')
 if base:return value
 return minimum(pair+V(z),value-np.maximum(gain(x,'301'),gain(x,'310')),V(x)+1+V(y,'3')+G)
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
  v0=sum(np.maximum(gain(w,'4301'),gain(w,'4310'))for w in (x,z))
  start=ordinary-np.where(a<c,v0,0)
  # On the right, both choices retain e,d first for simultaneous switches.
  Lp=1+V(x,'4') if X=='B' else V(x)
  Lm=V(z)
  Rp=2+V(y,'34')
  Rm=2+V(r,'34')
  half=minimum(8+Jp,Lp+Rp)+minimum(8+Jm,Lm+Rm)+h+2*G
  total+=minimum(separate(L)+separate(other),half,start,ordinary+h2-h-loss)
 for T,L in groups.items():
  if T not in used:
   total+=local(L)
   joint+=local(L,True)
 if name=='ABCABCABC':
  assert set(tails)==matched and len(groups)==10
  for eta in (1,-1):
   U=(1,1,-1,eta)
   assert {s[:5]for s in groups[inverted(U)]}=={(-1,1,1,-1,1),(1,-1,1,-1,1)}
   assert {s[:5]for s in groups[U]}=={(-1,1,1,-1,-1),(1,-1,1,-1,-1),(1,-1,1,1,-1)}
 print(f'{name}: words {len(words)}, peak {max(total)}, above 116: {sum(total>116)}')
 return total,joint,groups

def first_zero(p,groups):
 # Verify both unmatched pair parity conditions, the disjoint supports,
 # and all extra blocks using a negative initial tail.
 k=p.index(0)
 assert k>=5
 o=sorted(range(9),key=p.__getitem__)
 occupied=set()
 for eta in (1,-1):
  u=(1,1,-1,eta)
  t=(1,-1,1,-eta)
  x=groups[inverted(u)][0]
  before=[x[j] if j>=2 else -1 for j in o]
  after=[x[j]*(-1 if p[0]<p[j]<p[1]else 1)for j in o if j>=2]
  assert after[0]*after[-1]==before[0]*before[-1]
  if u[k-5]<0:
   assert t in tails and t[k-5]>0 and t not in occupied
   assert tuple(i+j for i,j in zip(inverted(u),inverted(t)))==(-2,0,0,0)
   occupied.add(t)
 extra={t for t in tails if t[k-5]<0}
 assert not occupied & extra
 return 2+len(extra)

def run():
 for name in ['ABCABCABA','ABCABACBA','ABCABCACB','ABCABCBAC','ABCACBACB','ABCACBCAB']:
  assert max(solve(name)[0])<=116
 val,J,groups=solve('ABCABCABC')
 hard={}
 hist=collections.Counter()
 lines=[]
 for index in np.where(val>116)[0]:
  p=tuple(map(int,R[index]))
  k=''.join(map(str,p))
  aa,bb,cc,dd,ee=p[:5]
  j=int(J[index]);g=int(loss[index]);t=int(val[index])
  base=0
  adj=j
  if dd<aa and ee<aa:
   assert g==0 and j<=122
   assert k[:5] in '56410 56710 67510 67512 67521 67801 67802 67810 67820 78501 78510'.split()
   method='low_d_e'
  elif cc<aa<bb<min(dd,ee):
   assert j<=122
   method='low_c'
  elif aa<bb<cc<min(dd,ee):
   assert j<=124 and g==2
   base=first_zero(p,groups)
   assert j-6-base<=116
   method='high_d_e'
  else:
   assert aa<min(dd,ee)<max(dd,ee)<bb and aa<cc and g==0 and j<=122
   # For D(r)<=0 the cut count, including the possible isolated
   # choice at r and the minus-chain saving, resolves this case.
   if cc<bb:
    assert H2[index]==4 and j==120
    adj=j-3
   else:assert H2[index]==3
   if aa==0:
    # Replace all unmatched bounds by their independent local bounds.
    for eta in (-1,1):
     u=(1,1,-1,eta)
     for w in (u,inverted(u)):
      L=groups[w]
      base+=int(local(L,True)[index]-local(L)[index])
   else:
    assert dd<cc
    base=first_zero(p,groups)
    if k=='478563210':
     # Q_- is unused in the PR deduction with U_- initially negative.
     assert p[8]==0
     L=groups[(1,1,-1,-1)]
     assert local(L,True)[index]-local(L)[index]>=1
     base+=1
   if adj-base<=116:
    method='direct'
   else:
    method='cone'
    hard[k]=(adj,base)
  hist[method]+=1
  lines.append([k,t,j,g,adj,base,method])
 assert hist==dict(cone=105,low_c=17,high_d_e=132,direct=111,low_d_e=34)
 print('Cyclic cases:',dict(hist))
 print(len(hard), 'requiring the cone calculation')
 audit(hard,'--generate'in sys.argv)
 path=Path(__file__).with_name('orders.csv')
 rows=[['powers_abcdefghi','screen','unadjusted_J','loss_per_block','adjusted_J','separate_deduction','test']]+lines
 if '--generate'in sys.argv:
  with path.open('w',newline='')as f:csv.writer(f,lineterminator='\n').writerows(rows)
 with path.open(newline='') as f:assert list(csv.reader(f))==[list(map(str,row))for row in rows]
 print('All seven folds passed the threshold 116.')
if __name__=='__main__':run()
