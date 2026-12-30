import itertools, math, random
from fractions import Fraction
from pleccative_core import *

R = random.Random(3)
def S(*xs): return balance(xs)
L = lambda s: parse_literal(s)

# ---- Table 4.1 (binary) ----
cols = ["0","+1","+3","|1","|3","-1","-3"]; rows = cols[1:]
exp = {"+1":["+1","+2","+4","0","|2","0","-2"],
       "+3":["+3","+4","+6","+2","0","+2","0"],
       "|1":["|1","0","+2","|2","|4","0","-2"],
       "|3":["|3","|2","0","|4","|6","|2","0"],
       "-1":["-1","0","+2","0","|2","-2","-4"],
       "-3":["-3","-2","0","-2","0","-4","-6"]}
ok = all(repr(combine(L(r), L(c))) == e for r in rows for c, e in zip(cols, exp[r]))
print("Table 4.1 reproduced:", ok)

# ---- Table 4.5 ----
t45 = [("+10","-1","|1"),("+10","-2","|5"),("+4","-7","|9"),("+5","-5","|5"),("+10","-2","+3"),("|4","|6","-3"),("+9","-16","|16")]
for a,b,c in t45:
    a_,b_,c_ = L(a),L(b),L(c)
    print("T4.5", a,b,c, "flat",S(a_,b_,c_),"left",combine(combine(a_,b_),c_),"right",combine(a_,combine(b_,c_)))

# ---- Theorem 3.4: bracket gap d <= min and == C for distinct rays; random 3-term all patterns ----
viol = 0; eqC = 0; tot = 0; viol_any = 0
for _ in range(200000):
    xs = [mk(R.randrange(3), R.randint(0,9)) for _ in range(3)]
    flat = balance(xs)
    for perm in itertools.permutations(range(3)):
        a,b,c = (xs[i] for i in perm)
        for nested in (combine(combine(a,b),c),):
            d = distance(nested, flat)
            nz = [x.mag for x in xs if x.mag]
            if d > (min(x.mag for x in xs)):   # general bound incl. zero elements
                viol_any += 1
            rays = {x.ray for x in xs if x.mag}
            if len(rays)==3:
                tot += 1; eqC += (d == min(nz))
print("Thm 3.4 bound d<=min(|x|,|y|,|z|) violations (any 3-tuples incl zeros/2 rays):", viol_any, "| distinct-ray triples: d==C exactly in", eqC, "of", tot)

# ---- Doc 2: Balance(a,b,c)=1/2 Balance(a.b, b.c, a.c) ----
bad = 0
for _ in range(200000):
    a,b,c = (mk(R.randrange(3), R.randint(0,9)) for _ in range(3))
    lhs = balance([a,b,c]); rhs = balance([combine(a,b),combine(b,c),combine(a,c)])
    if not (lhs.mag*2 == rhs.mag and (lhs.mag==0 or lhs.ray==rhs.ray)): bad += 1
print("Balance(a,b,c) = 1/2 Balance(pairwise) failures:", bad)

# ---- Last-word 2/3 and 1/6 ----
N=400000; third=0; eq=0
for _ in range(N):
    X,Y,Z = R.random(),R.random(),R.random()
    third += Z > abs(X-Y)
    eq += Y > X+Z
print("P[third wins]=",third/N,"(2/3)  P[Y>X+Z]=",eq/N,"(1/6)")

# ---- Tug ----
print("Tug ex:", tug([L("+2"),L("-3"),L("|7")]), tug([L("+3"),L("-4"),L("|5")]), tug([L("+4"),L("-4"),L("|5")]))
# Tug in terms of splitting: u,v,w nonneg iff L<=M+S
# ---- Balanced triple invariance ----
bad=0
for _ in range(100000):
    t=[R.randint(0,20) for _ in range(3)]; k=R.randint(0,min(t))
    if balance_from_totals(t)!=balance_from_totals([x-k for x in t]): bad+=1
print("balanced-triple-invariance failures:", bad)
# Distributivity c.Sigma = Sigma(c.x)
bad=0
for _ in range(100000):
    c = mk(R.randrange(3), R.randint(0,6)); xs=[mk(R.randrange(3),R.randint(0,6)) for _ in range(R.randint(1,5))]
    if mul(c, balance(xs)) != balance([mul(c,x) for x in xs]): bad+=1
print("global distributivity of balance failures:", bad)
bad=0
for _ in range(100000):
    c = mk(R.randrange(3), R.randint(0,6)); a,b=(mk(R.randrange(3),R.randint(0,6)) for _ in range(2))
    if mul(c, combine(a,b)) != combine(mul(c,a),mul(c,b)): bad+=1
print("binary distributivity failures:", bad)
# mul assoc, group
bad=0
for _ in range(50000):
    a,b,c=(mk(R.randrange(3),R.randint(1,6)) for _ in range(3))
    if mul(mul(a,b),c)!=mul(a,mul(b,c)): bad+=1
print("mul assoc failures", bad)

# ---- Theorem 9.1 wave: totals and zeros ----
def ck(r,k,terms=40):
    return sum(r**(3*n+k)/math.factorial(3*n+k) for n in range(terms))
def Ewave(r):
    t=[ck(r,0),ck(r,1),ck(r,2)]
    return t, balance_from_totals(t)
for r in (1,2):
    t,v = Ewave(r); print(f"E(|{r}) totals",[round(x,5) for x in t],"->",v if v.mag==0 else f"ray{v.ray} {float(v.mag):.5f}")
z=[2*math.pi*(2*m+1)/(3*math.sqrt(3)) for m in range(4)]
print("zeros r_m:", [round(x,4) for x in z])
for r in z[:3]:
    t,v = Ewave(r); s=sorted(t,reverse=True); print(" gap at r_m:", s[0]-s[1])
sup = max(sorted(Ewave(r/200)[0])[2]-sorted(Ewave(r/200)[0])[1] for r in range(int(200*z[0])+1, int(200*z[1])))
print("sup gap on first non-positive lobe:", sup, " exp(-2pi/(3sqrt3)) =", math.exp(-2*math.pi/(3*math.sqrt(3))))
# closed form check
r=1.0; th=math.sqrt(3)/2*r
print("closed form c0-c1 =", (2/math.sqrt(3))*math.exp(-r/2)*math.sin(math.pi/3-th))
# ---- W values ----
def E_ray(t, x):         # E(u_t x), x>=0 ; return (ray, mag) via totals; ray t shifts totals
    c=[ck(x,0),ck(x,1),ck(x,2)]
    tot=[0,0,0]
    for k in range(3): tot[(k*t)%3 if False else (k*t)%3] += 0  # placeholder
    # (u_t)^k has ray k*t mod 3
    tot=[0,0,0]
    for k in range(3):
        tot[(k*t)%3]+=c[k]
    return balance_from_totals(tot)
def W(a, b_t, n):
    s,r=a; x=n*math.log(r)
    if b_t==0: return Pl((s*n)%3, r**n)
    if x>=0: H=E_ray(b_t,x)
    else:
        H=E_ray((-b_t)%3,-x)
    if H.mag==0: return ZERO
    return Pl((H.ray+s*n)%3, H.mag)
print("W(|3,|3) =", W((1,3),1,3), " doc 0.0629727...")
print("W(+0.5,|1) =", W((0,0.5),1,1), " doc +0.35287...")
print("W(+2,|2) =", W((0,2),1,2), " doc |0.08820...")
print("W(+2,|1)^2 =", float(W((0,2),1,1).mag)**2, " doc 0.12452...")
print("max M on |/- rays:", 0.298436059192275, math.exp(-2*math.pi/(3*math.sqrt(3))))

# ---- Mandelbrot ----
def orbit(a, n=2000):
    z=ZERO; c=Pl(2,a)
    for _ in range(n):
        z=combine(mul(z,z),c)
        if z.mag>1e6: return None
    return z
for a in (0.7,0.8,1.0,1.05,1.100,1.1009,1.1010,1.2,2):
    zz = orbit(a); print("c=-%s"%a, "bounded" if zz is not None else "escapes")
acr = math.sqrt(9+6*math.sqrt(3))/4
print("a_crit formula", acr)
# solve 16 r^4-16 r^3-4 r+1 = 0 for r (fixed pt magnitude) and check a
import numpy as np
roots=[x.real for x in np.roots([16,-16,0,-4,1]) if abs(x.imag)<1e-9 and x.real>0]
for r in roots:
    print("  fixed pt r=",r,"r^2=",r*r,"a=r^2-1/(4r)=",r*r-1/(4*r), " (3+2sqrt3)/4 =",(3+2*math.sqrt(3))/4)
print("check 256a^4-288a^2-27 at a_crit:", 256*acr**4-288*acr**2-27)
