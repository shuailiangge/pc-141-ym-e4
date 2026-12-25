#!/usr/bin/env python3
"""Finite checks for proof.md (PC-141, YM-E4). Standard library only.
These test identities, constants and Lemma 1 on tiny lattices. They do not verify
hypotheses (H1)-(H6) of Section 5 and are not a proof of the analytic statements."""
import sys, math, random, itertools
from fractions import Fraction as Fr
if not __debug__:
    sys.exit("run without -O: the checks are assertions")
random.seed(141)
def ok(name): print("[PASS]", name)
def must_fail(name, f):
    try: f()
    except AssertionError: print("[PASS-NC]", name, "rejected as expected"); return
    raise SystemExit("negative control accepted: " + name)

# ---------- 1. counts behind Section 5.2: lengths and corner types of rectangles ----------
def counts(R, T):
    path = [(1, 0)]*R + [(0, 1)]*T + [(-1, 0)]*R + [(0, -1)]*T
    n, c = {}, {}
    for k, v in enumerate(path):
        n[v] = n.get(v, 0) + 1
        w = path[(k+1) % len(path)]
        if w != v: c[(v, w)] = c.get((v, w), 0) + 1
    return n, c
ref = counts(1, 1)[1]
for R in range(1, 9):
    for T in range(1, 9):
        n, c = counts(R, T)
        assert c == ref and n == {(1,0):R, (-1,0):R, (0,1):T, (0,-1):T}
ok("Section 5.2: every rectangle has the same four corner types, lengths linear in R,T")

# ---------- 2. chord-arc constant max(2, 1+a/b) ----------
def chord_arc(a, b, m=2):       # sample points at spacing 1/m
    pts = [(i, 0) for i in range(a*m)] + [(a*m, j) for j in range(b*m)] \
        + [(a*m-i, b*m) for i in range(a*m)] + [(0, b*m-j) for j in range(b*m)]
    P = len(pts); best = Fr(2)
    for i in range(P):
        for j in range(i):
            d = min(i-j, P-i+j); e = max(abs(pts[i][0]-pts[j][0]), abs(pts[i][1]-pts[j][1]))
            best = max(best, Fr(d, e))
    return best
for a in range(1, 8):
    for b in range(1, a+1): assert chord_arc(a, b) == max(Fr(2), 1+Fr(a, b))
ok("chord-arc constant of an a x b rectangle is max(2, 1+a/b), sides up to 7")

# ---------- 3. (1.2): affine terms drop out of the one-cell quotient ----------
def mixed(f, i, j): return f(i+1, j+1) + f(i, j) - f(i+1, j) - f(i, j+1)
def affine_invariance(extra=0):
    for _ in range(500):
        tab = {}
        f = lambda i, j: tab.setdefault((i, j), Fr(random.randint(-10**6, 10**6), 997))
        A, B, C = (Fr(random.randint(-10**9, 10**9), 7) for _ in range(3))
        g = lambda i, j: f(i, j) + A*i + B*j + C + extra*i*j
        i, j = random.randint(1, 50), random.randint(1, 50)
        assert mixed(f, i, j) == mixed(g, i, j)
affine_invariance(); ok("(1.2): perimeter and corner terms cancel exactly")
must_fail("an area term i*j", lambda: affine_invariance(Fr(1, 10**6)))

# ---------- 4. Lemma 1 on finite groups, exact integers ----------
class Z2:
    elems = [0, 1]; mul = staticmethod(lambda a, b: a ^ b); inv = staticmethod(lambda a: a)
    chi = staticmethod(lambda a: 1 - 2*a); dim = 1           # sign character
    wt = staticmethod(lambda a: 3 if a == 0 else 1)          # positive-type weight
class S3:
    elems = list(itertools.permutations(range(3)))
    mul = staticmethod(lambda a, b: tuple(a[b[i]] for i in range(3)))
    inv = staticmethod(lambda a: tuple(sorted(range(3), key=lambda i: a[i])))
    chi = staticmethod(lambda a: sum(a[i] == i for i in range(3)) - 1); dim = 2
    # class function with values 6, 2, 1 on the identity, transpositions, 3-cycles
    wt = staticmethod(lambda a: {3: 6, 1: 2, 0: 1}[sum(a[i] == i for i in range(3))])
def positive_type(G):
    # Fourier coefficients of the class function wt against all irreducible characters
    if G is Z2: return [sum(G.wt(a) for a in G.elems), sum(G.wt(a)*G.chi(a) for a in G.elems)]
    sgn = lambda a: 1 if sum(a[i] == i for i in range(3)) != 1 else -1
    return [sum(G.wt(a) for a in G.elems), sum(G.wt(a)*sgn(a) for a in G.elems), sum(G.wt(a)*G.chi(a) for a in G.elems)]
for G in (Z2, S3): assert min(positive_type(G)) > 0
ok("test weights on Z2 and S3 are strictly of positive type")

def brute_2d(G, Ns, Nt):
    """Full enumeration on an Ns x Nt torus. Returns Z*dim*w(i,j) for 1<=i<Ns, 1<=j<Nt, and Z."""
    S = [(x, t) for x in range(Ns) for t in range(Nt)]
    idx = {(x, t, m): k for k, (x, t, m) in enumerate((x, t, m) for (x, t) in S for m in (0, 1))}
    out = {(i, j): 0 for i in range(1, Ns) for j in range(1, Nt)}; Z = 0
    for U in itertools.product(G.elems, repeat=len(idx)):
        lk = lambda x, t, m: U[idx[(x % Ns, t % Nt, m)]]
        wgt = 1
        for x, t in S:
            p = G.mul(G.mul(lk(x,t,0), lk(x+1,t,1)), G.inv(G.mul(lk(x,t,1), lk(x,t+1,0)))); wgt *= G.wt(p)
        Z += wgt
        for (i, j) in out:
            a = b = G.elems[0] if G is Z2 else (0, 1, 2)
            for k in range(i): a = G.mul(a, lk(k, 0, 0))
            for k in range(j): a = G.mul(a, lk(i, k, 1))
            for k in range(j): b = G.mul(b, lk(0, k, 1))
            for k in range(i): b = G.mul(b, lk(k, j, 0))
            out[(i, j)] += wgt*G.chi(G.mul(a, G.inv(b)))
    return out, Z

def matmul(A, B):
    Bt = list(zip(*B)); return [[sum(map(int.__mul__, r, c)) for c in Bt] for r in A]
def transfer(G, verts, links, plaqs, sidepaths, Nt, project_inside=False):
    """Trace formula of Lemma 1, exact. links: (tail, head); plaqs: spatial plaquettes as signed
    link lists. BQ carries a factor |gauges| per step, compensated by m**j."""
    X = list(itertools.product(G.elems, repeat=len(links))); pos = {x: k for k, x in enumerate(X)}
    e = (0 if G is Z2 else (0, 1, 2))
    def hol(x, path):
        h = e
        for (l, s) in path: h = G.mul(h, x[l] if s > 0 else G.inv(x[l]))
        return h
    V = []
    for x in X:
        v = 1
        for p in plaqs: v *= G.wt(hol(x, p))
        V.append(v)
    def ker(x, y):
        v = 1
        for a, b in zip(x, y): v *= G.wt(G.mul(a, G.inv(b)))
        return v
    # B(x,y)=V(x)K(x,y): similar to M K M, same traces with diagonal insertions
    B = [[V[a]*ker(x, y) for y in X] for a, x in enumerate(X)]
    gauges = list(itertools.product(G.elems, repeat=len(verts)))
    perm = [[pos[tuple(G.mul(G.mul(g[t], y[l]), G.inv(g[h])) for l, (t, h) in enumerate(links))] for y in X] for g in gauges]
    BQ = [[sum(row[p[k]] for p in perm) for k in range(len(X))] for row in B]    # times |gauges|
    n = len(X); I = [[int(a == b) for b in range(n)] for a in range(n)]
    first = BQ if project_inside else B; m = 1 if project_inside else len(gauges)
    pB, pQ = [I], [I]
    for _ in range(Nt): pB.append(matmul(pB[-1], first)); pQ.append(matmul(pQ[-1], BQ))
    Z = sum(pQ[Nt][a][a] for a in range(n)); tab = {}
    for i, path in sidepaths.items():
        P = [hol(x, path) for x in X]
        C = [[G.chi(G.mul(a, G.inv(b))) for b in P] for a in P]
        for j in range(0, Nt):
            s = sum(C[a][b]*pB[j][a][b]*pQ[Nt-j][b][a] for a in range(n) for b in range(n))
            tab[(i, j)] = Fr(s*m**j, Z*G.dim)
    return tab, Z
def circle(Ns): return list(range(Ns)), [(x, (x+1) % Ns) for x in range(Ns)]

# 4a. against full enumeration
for G, Ns, Nt in ((Z2, 2, 3), (Z2, 3, 2), (S3, 2, 2)):
    out, Z = brute_2d(G, Ns, Nt); v, l = circle(Ns)
    tab, _ = transfer(G, v, l, [], {i: [(k, 1) for k in range(i)] for i in range(1, Ns)}, Nt)
    for (i, j), val in out.items(): assert tab[(i, j)] == Fr(val, Z*G.dim), (i, j)
ok("Lemma 1 trace formula equals full enumeration: Z2 on 2x3 and 3x2, S3 on 2x2")
def wrong_projection():
    v, l = circle(3); out, Z = brute_2d(Z2, 3, 2)
    tab, _ = transfer(Z2, v, l, [], {1: [(0, 1)], 2: [(0, 1), (1, 1)]}, 2, project_inside=True)
    for (i, j), val in out.items(): assert tab[(i, j)] == Fr(val, Z)
must_fail("projecting onto gauge-invariant states inside the loop", wrong_projection)

# 4b. genuinely three-dimensional: Z2, spatial 2x2 torus (8 links, 256 states), 6 time steps
verts = [(x, y) for x in range(2) for y in range(2)]; vi = {v: k for k, v in enumerate(verts)}
links, li = [], {}
for (x, y) in verts:
    for m, (dx, dy) in enumerate(((1, 0), (0, 1))):
        li[(x, y, m)] = len(links); links.append((vi[(x, y)], vi[((x+dx) % 2, (y+dy) % 2)]))
plaqs = [[(li[(x,y,0)],1), (li[((x+1)%2,y,1)],1), (li[(x,(y+1)%2,0)],-1), (li[(x,y,1)],-1)] for (x, y) in verts]
tab, _ = transfer(Z2, list(range(4)), links, plaqs, {1: [(li[(0,0,0)], 1)]}, 6)
def logconvex(seq): 
    for a, b, c in zip(seq, seq[1:], seq[2:]): assert a > 0 and b > 0 and c > 0 and b*b <= a*c
row = [tab[(1, j)] for j in range(6)]; assert row[0] == 1; logconvex(row)
v, l = circle(3)
tabS, _ = transfer(S3, v, l, [], {1: [(0, 1)], 2: [(0, 1), (1, 1)]}, 5)
for i in (1, 2): r = [tabS[(i, j)] for j in range(5)]; assert r[0] == 1; logconvex(r)
ok("positivity, H(0)=1 and log-convexity, exact: Z2 in 2+1 dimensions and S3 in 1+1")
must_fail("log-convexity after reversing a ratio", lambda: logconvex([row[0], row[1]*2, row[2]]))

# ---------- 5. Lemma 2: explicit constant (2.1), exact ----------
def separately_convex(n):
    fs = []
    for _ in range(3):
        a, b = (Fr(random.randint(-9, 9), 4) for _ in range(2)); fs.append((a, b, Fr(random.randint(-30, 10))))
    c = Fr(random.randint(0, 4), 5); x0, y0 = random.randint(0, n), random.randint(0, n)
    return [[max(a*i + b*j + d for a, b, d in fs) + c*((i-x0)**2 + (j-y0)**2) for j in range(n+1)] for i in range(n+1)]
def lemma2(shrink=Fr(1)):
    for _ in range(300):
        n = 12; h = separately_convex(n)
        M = max(Fr(0), h[0][0], h[0][n], h[n][0], h[n][n])
        assert max(map(max, h)) <= M
        dl = random.randint(1, 6); p = (random.randint(dl, n-dl), random.randint(dl, n-dl))
        m = max(Fr(0), -h[p[0]][p[1]]); k = Fr(n, dl)
        assert min(map(min, h)) >= -shrink*((m+M)*k + M)*k
lemma2(); ok("Lemma 2: corner upper bound and two-step lower bound (2.1)")
def nonconvex():       # a table that is not separately convex may drop to -infinity next to a finite value
    h = [[Fr(0)]*13 for _ in range(13)]; h[7][6] = Fr(-10**9)
    assert min(map(min, h)) >= -((0+0)*Fr(12, 6)+0)*Fr(12, 6)
must_fail("lower-bound propagation without separate convexity", nonconvex)

# ---------- 6. Lemma 3: radius and Cauchy bound (floating point, wide margins) ----------
def cumulants(ws, xs):
    Z = sum(ws); mu = [sum(w*x**k for w, x in zip(ws, xs))/Z for k in range(6)]; k = [0]*6
    for n in range(1, 6): k[n] = mu[n] - sum(math.comb(n-1, j-1)*k[j]*mu[n-j] for j in range(1, n))
    return k
worst = 0
for _ in range(2000):
    xs = [random.uniform(-12, 12) for _ in range(random.randint(2, 6))]; ws = [random.expovariate(1)+1e-9 for _ in xs]
    d = random.uniform(.05, 1); H = lambda x: sum(w*math.exp(t*x) for w, t in zip(ws, xs))
    c = math.sqrt(max(H(-d), H(0), H(d))*min(H(x*d/20) for x in range(-20, 21))); ws = [w/c for w in ws]
    M = max(abs(math.log(H(x*d/20))) for x in range(-20, 21))*1.0001
    r = d*math.exp(-2*M)/4; k = cumulants(ws, xs)
    for m in range(1, 6):
        q = abs(k[m])*r**m/math.factorial(m); worst = max(worst, q); assert q <= 1
    for t in range(12):
        z = r*complex(math.cos(t), math.sin(t)); hz = sum(w*(math.e**(x*z)) for w, x in zip(ws, xs))
        assert abs(hz/H(0) - 1) <= 0.5 + 1e-12
ok(f"Lemma 3: |H/H(0)-1|<=1/2 and |g^(m)|<=m! r^-m, m<=5 (largest ratio {worst:.3f})")

# ---------- 7. Lemma 4 and Lemma 2 on a synthetic family with divergent perimeter ----------
# w = e^{-(c/a)(R+T)-z} * [e^{-RT} + 1/2 e^{-2RT} + eta(a) e^{-3RT}],  eta = 1/log(1/a): separate spectra, slow rate
def logw(R, T, a, bad=False):
    eta = 1/math.log(1/a)
    v = -(0.7/a)*(R+T) - 3*math.log(1/a) + math.log(math.exp(-R*T) + .5*math.exp(-2*R*T) + eta*math.exp(-3*R*T))
    return v + (a*a*(-1)**(round(R/a)+round(T/a)) if bad else 0)
def F(R, T, eta=0.0, h=1e-3):
    g = lambda x, y: math.log(math.exp(-x*y) + .5*math.exp(-2*x*y) + eta*math.exp(-3*x*y))
    return -(g(R+h, T+h) - g(R+h, T-h) - g(R-h, T+h) + g(R-h, T-h))/(4*h*h)
def quotient(a, bad=False):
    i, j = round(1/a), round(1.25/a); f = lambda p, q: logw(p*a, q*a, a, bad)
    return -(f(i+1, j+1) + f(i, j) - f(i+1, j) - f(i, j+1))/a**2
def converges(bad=False):
    errs = [abs(quotient(1/n, bad) - F(1, 1.25)) for n in (10, 40, 160, 640)]
    assert errs[3] < errs[2] < errs[1] < errs[0], errs
    eta = 1/math.log(640); assert abs(quotient(1/640, bad) - F(1, 1.25, eta)) < 0.02
    return errs
e = converges(); ok("one-cell quotient converges despite an O(1/a) perimeter term and an O(1/log) value error: " + ", ".join(f"{x:.4f}" for x in e))
must_fail("value error a^2(-1)^(i+j), which breaks separate spectra", lambda: converges(True))

# ---------- 8. Remark 1: both five-loop conditions are needed ----------
lc = lambda z: abs(z) + math.log1p(math.exp(-2*abs(z))) - math.log(2)
def five(h):       # corners of [-1,1]^2 and p=0: returns (X_K, Y_K) as in (4.1)
    return h(1,1)+h(-1,-1)-h(1,-1)-h(-1,1), h(0,0)-(h(1,-1)+h(-1,1))/2
def mixed_at(h, x, y, e): return (h(x+e,y+e)+h(x-e,y-e)-h(x+e,y-e)-h(x-e,y+e))/(4*e*e)
for L in (2, 5, 20):
    X, Y = five(lambda x, y: L*x*y); assert X == 4*L and Y == L
    h = lambda x, y: lc(L*(x+y)) + lc(L*(x-y)); X, Y = five(h)
    assert abs(X) < 1e-9 and abs(Y + lc(2*L)) < 1e-9
    m = mixed_at(h, .5, -.5, 1e-4/L); assert abs(m - L*L*(1-math.cosh(L)**-2)) < 1e-3*L*L
ok("Remark 1: one condition alone allows mixed derivatives Lambda and about Lambda^2")

# ---------- 9. Theorem 1, illustration on random positive exponential families ----------
def family():
    s = 10**random.uniform(-1, 2.3)
    return [(random.expovariate(1)+1e-12, random.gauss(0, s), random.gauss(0, s)) for _ in range(random.randint(2, 6))]
def mixed_exact(f, x, y):       # covariance of the two exponents under the tilted weights
    e = [math.log(c)+a*x+b*y for c, a, b in f]; m = max(e); p = [math.exp(t-m) for t in e]; Z = sum(p)
    A = sum(q*a for q, (_, a, _) in zip(p, f))/Z; B = sum(q*b for q, (_, _, b) in zip(p, f))/Z
    return sum(q*(a-A)*(b-B) for q, (_, a, b) in zip(p, f))/Z
kept, big, free = 0, 0.0, 0.0
for _ in range(60000):
    f = family()
    def h(x, y):
        e = [math.log(c)+a*x+b*y for c, a, b in f]; m = max(e); return m + math.log(sum(math.exp(t-m) for t in e))
    X, Y = five(h); q = max(abs(mixed_exact(f, x, y)) for x in (-.5, 0, .5) for y in (-.5, 0, .5)); free = max(free, q)
    if X <= 1 and Y >= -1: kept += 1; big = max(big, q)
assert kept > 1000 and big < 50 < free
ok(f"Theorem 1 illustration: {kept} of 60000 random families satisfy X<=1, Y=1; largest mixed derivative {big:.2f}, against {free:.0f} without the conditions")
print("ALL_CHECKS_PASSED")
