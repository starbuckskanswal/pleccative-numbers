"""Independent numerical model of the Kompleccative cone K (angle 3pi) to test claims of the note."""
import math, random
TAU = 3.0                                    # parameter period: t in R/3Z, angle = pi*t

def norm(t): return t % TAU
def dtheta(t, u):                            # Delta theta / pi, in [0, 1.5]
    d = abs(norm(t) - norm(u)); return min(d, TAU - d)
def signed(t, u):                            # signed shortest offset u - t in (-1.5, 1.5]
    d = (u - t) % TAU
    return d if d <= TAU / 2 else d - TAU

def kcomb(x, y):
    """x (+) y = 2*geodesic midpoint.  x=(r,t); zero is (0,0)."""
    (r, t), (s, u) = x, y
    if r == 0: return y
    if s == 0: return x
    D = dtheta(t, u)
    if D < 1 - 1e-12:                        # develop the sector and add vectors
        ang = math.pi * D
        R = math.sqrt(r*r + s*s + 2*r*s*math.cos(ang))
        if R < 1e-15: return (0.0, 0.0)
        phi = math.atan2(s*math.sin(ang), r + s*math.cos(ang))
        sg = 1 if signed(t, u) > 0 else -1
        return (R, norm(t + sg*phi/math.pi))
    if abs(r - s) < 1e-12: return (0.0, 0.0)  # path through the origin
    return (r - s, norm(t)) if r > s else (s - r, norm(u))

def kmul(x, y):
    (r, t), (s, u) = x, y
    return (0.0, 0.0) if r == 0 or s == 0 else (r*s, norm(t + u))

def dK(x, y):
    (r, t), (s, u) = x, y
    if r == 0 or s == 0: return r + s
    D = dtheta(t, u)
    return math.sqrt(r*r + s*s - 2*r*s*math.cos(math.pi*D)) if D < 1 else r + s

def close(x, y, tol=1e-9):
    if x[0] < tol and y[0] < tol: return True
    return abs(x[0]-y[0]) < tol and dtheta(x[1], y[1]) < tol

def rnd(): return (random.uniform(0.1, 3), random.uniform(0, TAU))
J = (1.0, 0.5); Q = (1.0, 1.0); E = (1.0, 0.0); P = (1.0, 2.0)

def R_brute(x):
    """closest Pleccative by brute-force scan (independent of the note's closed form)"""
    r, t = x
    best = (dK(x, (0.0, 0.0)), (0.0, 0.0))
    for k in range(3):
        for i in range(0, 4001):
            s = r * i / 4000
            if s == 0: continue
            d = dK(x, (s, float(k)))
            if d < best[0] - 1e-12: best = (d, (s, float(k)))
    return best[1]

random.seed(1)
bad = 0
# --- Proposition 7.3: explicit evaluation, vs brute force projection
def cosK(t):
    k = math.floor(norm(t)); u = norm(t) - k
    return (abs(math.cos(math.pi*u)), float((k + (0 if u <= .5 else 1)) % 3)) if True else None
def sinK(t):
    k = math.floor(norm(t)); u = norm(t) - k
    return (math.sin(math.pi*u), float(k % 3))
for _ in range(400):
    t = random.uniform(0, TAU)
    c_b = R_brute((1.0, t)); s_b = R_brute(kmul((1.0, norm(-0.5)), (1.0, t)))
    if not (close(c_b, cosK(t), 2e-3) and close(s_b, sinK(t), 2e-3)): bad += 1
print("Prop 7.3 (explicit Cos/Sin) vs brute-force projection: mismatches", bad, "/ 400")

# --- Thm 5.6: x = R(x) (+) I(x) and magnitude identities
bad = 0
for _ in range(2000):
    x = rnd(); t = x[1]; r = x[0]
    A = (r*cosK(t)[0], cosK(t)[1]); B = (r*sinK(t)[0], sinK(t)[1])
    jB = kmul(J, B)
    if not close(kcomb(A, jB), x, 1e-9) or abs(A[0]**2 + B[0]**2 - r*r) > 1e-9: bad += 1
print("Thm 5.6 / Cor 7.2 (x = R(x) (+) j*S, |x|^2 = |R|^2+|I|^2): failures", bad, "/ 2000")

# --- Thm 7.5 angle addition, with Pleccative (ray, mag) arithmetic on floats
def pmul(a, b): return (0.0, 0.0) if a[0]==0 or b[0]==0 else (a[0]*b[0], (a[1]+b[1]) % 3)
def pcomb(a, b):
    (r, k), (s, n) = a, b
    if r == 0: return b
    if s == 0: return a
    if k == n: return (r+s, k)
    return (r-s, k) if r > s else ((s-r, n) if s > r else (0.0, 0.0))
def pk(x): return (x[0], x[1]) if x[0] > 1e-13 else (0.0, 0.0)
bad = 0
for _ in range(3000):
    t, s = random.uniform(0, TAU), random.uniform(0, TAU)
    Ct, St, Cs, Ss = pk(cosK(t)), pk(sinK(t)), pk(cosK(s)), pk(sinK(s))
    lhsC, lhsS = pk(cosK(t+s)), pk(sinK(t+s))
    rhsC = pcomb(pmul(Ct, Cs), pmul((1.0, 1.0), pmul(St, Ss)))
    rhsS = pcomb(pmul(Ct, Ss), pmul(St, Cs))
    if not (close(lhsC, rhsC, 1e-9) and close(lhsS, rhsS, 1e-9)): bad += 1
print("Thm 7.5 angle addition: failures", bad, "/ 3000")

# --- Thm 6.3 Cartesian multiplication on random valid pairs
bad = 0
for _ in range(3000):
    x, y = rnd(), rnd()
    A = pk((x[0]*cosK(x[1])[0], cosK(x[1])[1])); B = pk((x[0]*sinK(x[1])[0], sinK(x[1])[1]))
    C = pk((y[0]*cosK(y[1])[0], cosK(y[1])[1])); D = pk((y[0]*sinK(y[1])[0], sinK(y[1])[1]))
    prod = kmul(x, y)
    re = pcomb(pmul(A, C), pmul((1.0, 1.0), pmul(B, D)))
    im = pcomb(pmul(A, D), pmul(B, C))
    recon = kcomb(re, kmul(J, im))
    if not close(recon, prod, 1e-8): bad += 1
print("Thm 6.3 (A+jB)(C+jD) = (AC+qBD) + j(AD+BC): failures", bad, "/ 3000")

# --- Prop 2.4 associativity inside a half-plane, failure outside; Prop 3.5 distributivity; Prop 2.2
def in_half(x0, n):
    return [(random.uniform(.1, 3), norm(x0 + random.uniform(0, 1))) for _ in range(n)]
bad = 0
for _ in range(3000):
    x0 = random.uniform(0, TAU); a, b, c = in_half(x0, 3)
    if not close(kcomb(kcomb(a, b), c), kcomb(a, kcomb(b, c)), 1e-9): bad += 1
print("Prop 2.4 associativity in a half-plane: failures", bad, "/ 3000")
nonassoc = 0
for _ in range(3000):
    a, b, c = rnd(), rnd(), rnd()
    if not close(kcomb(kcomb(a, b), c), kcomb(a, kcomb(b, c)), 1e-9): nonassoc += 1
print("generic triples that are NOT associative in K:", nonassoc, "/ 3000")
bad = sum(not close(kmul(a, kcomb(x, y)), kcomb(kmul(a, x), kmul(a, y)), 1e-8) for a, x, y in [(rnd(), rnd(), rnd()) for _ in range(3000)])
print("Prop 3.5 distributivity: failures", bad, "/ 3000")
# Prop 4.8 / mu (+) mu^2 = sqrt(3) j
mu = (1.0, 1/3); mu2 = kmul(mu, mu)
print("mu (+) mu^2 =", kcomb(mu, mu2), " expected", (math.sqrt(3), 0.5))
# Prop 4.8: every point is a combination of two points of M2 u {0}
bad = 0
for _ in range(2000):
    x = rnd(); k = math.floor(norm(x[1]) * 3); v = (1.0, k/3); w = (1.0, ((k+1) % 9)/3 if k+1 < 9 else 0.0)
    # solve x = a v (+) b w in the sector spanned by v,w (angle pi/3) by vector algebra
    th = math.pi*(norm(x[1]) - k/3)             # angle of x from v
    a = x[0]*math.sin(math.pi/3 - th)/math.sin(math.pi/3); b = x[0]*math.sin(th)/math.sin(math.pi/3)
    if a < -1e-12 or b < -1e-12 or not close(kcomb((a, v[1]) if a > 1e-12 else (0.0, 0.0), (b, w[1]) if b > 1e-12 else (0.0, 0.0)), x, 1e-8): bad += 1
print("Prop 4.8 (every point = av (+) bw, v,w adjacent nine-direction rays): failures", bad, "/ 2000")
# Thm 3.3 inversion scaling
bad = 0
for _ in range(2000):
    x, y = rnd(), rnd()
    xi, yi = (1/x[0], norm(-x[1])), (1/y[0], norm(-y[1]))
    if abs(dK(xi, yi) - dK(x, y)/(x[0]*y[0])) > 1e-9: bad += 1
print("Prop 3.3 d(x^-1,y^-1) = d(x,y)/(|x||y|): failures", bad, "/ 2000")
