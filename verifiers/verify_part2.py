from fractions import Fraction as F
import itertools, math, random, sys

# ---------- exact polynomial arithmetic over Q (dense int lists, Fractions internally) ----------
def ptrim(p):
    p = list(p)
    while p and p[-1] == 0: p.pop()
    return p

def padd(p, q):
    n = max(len(p), len(q)); r = [0]*n
    for i, c in enumerate(p): r[i] += c
    for i, c in enumerate(q): r[i] += c
    return ptrim(r)

def pneg(p): return [-c for c in p]

def psub(p, q): return padd(p, pneg(q))

def pmul(p, q):
    if not p or not q: return []
    r = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                r[i+j] += a*b
    return ptrim(r)

def pderiv(p):
    if len(p) <= 1: return []
    return ptrim([i*p[i] for i in range(1, len(p))])

def pdivmod(p, q):
    p = [F(x) for x in p]; q = [F(x) for x in q]
    assert q, "division by zero poly"
    qn = len(q)-1
    quot = [F(0)]*max(len(p)-qn, 0)
    lcq = q[-1]
    while len(p)-1 >= qn and p:
        shift = len(p)-1-qn
        c = p[-1]/lcq
        quot[shift] = c
        for i in range(qn+1):
            p[shift+i] -= c*q[i]
        p = ptrim([int(0) if x == 0 else x for x in p])
    return ptrim([x for x in quot]), ptrim(p)

def pgcd(p, q):
    p = ptrim(list(p)); q = ptrim(list(q))
    if not p: return norm_int(q)
    if not q: return norm_int(p)
    while q:
        _, r = pdivmod(p, q)
        p, q = q, r
    return norm_int(p)

def norm_int(p):
    p = ptrim(list(p))
    if not p: return []
    lc = p[-1]
    den = lc.denominator if isinstance(lc, F) else 1
    for c in p:
        if isinstance(c, F): den = den*c.denominator//math.gcd(den, c.denominator)
    out = []
    for c in p:
        v = c*den
        assert v.denominator == 1
        out.append(int(v))
    g = 0
    for c in out: g = math.gcd(g, abs(c))
    if g: out = [c//g for c in out]
    if out and out[-1] < 0: out = [-c for c in out]
    return ptrim(out)

def deg(p): return len(ptrim(p))-1

def omega(f):
    f = ptrim(list(f))
    d = deg(f)
    if d <= 0: return 0
    g = pgcd(f, pderiv(f))
    return d - deg(g)

def wronsk3(f1, f2, f3):
    fs = [f1, f2, f3]
    d1 = [pderiv(f) for f in fs]
    d2 = [pderiv(pderiv(f)) for f in fs]
    cols = [fs, d1, d2]   # rows: function, first deriv, second deriv; columns: the 3 polys
    import itertools as _it
    W = []
    for perm in _it.permutations(range(3)):
        sgn = 1 if perm in [(0,1,2),(1,2,0),(2,0,1)] else -1
        term = [sgn]
        for row in range(3):
            term = pmul(term, cols[row][perm[row]])
        W = padd(W, term)
    return W

# ---------- Test 1: Prop 3.4 family ----------
print("== Test 1: Prop 3.4 family (t^m, t^m+1, -2t^m+1, -2) ==")
ok = True
for m in range(1, 7):
    tup = [ [0]*m + [1], [0]*m + [1], [0]*m + [-2] + [1] if False else ptrim([-2] + [0]*(m-1) + [-2]) if False else ptrim([1] + [0]*(m-1) + [-2]), [-2] ]
    # build explicitly
    a1 = ptrim([0]*m + [1])            # t^m
    a2 = padd(a1, [1])                 # t^m + 1
    a3 = padd(pmul([-2], a1), [1])     # -2 t^m + 1
    a4 = [-2]
    tup = [a1, a2, a3, a4]
    assert ptrim(padd(padd(padd(a1,a2),a3),a4)) == []
    for i, j in itertools.combinations(range(4), 2):
        g = pgcd(tup[i], tup[j])
        assert deg(g) <= 0, (m, i, j, g)
    for r in range(1, 4):
        for S in itertools.combinations(range(4), r):
            s = []
            for i in S: s = padd(s, tup[i])
            assert ptrim(s) != [], (m, S)
    for S in itertools.combinations(range(4), 3):
        W = wronsk3(*[tup[i] for i in S])
        assert ptrim(W) == [], (m, S, W)
print("all checks passed for m=1..6: sum=0, pairwise coprime, ND, all 3-subset Wronskians vanish")

# ---------- Test 2: Theorem 7.1 (function-field master bound) on random PC+ND 4-tuples ----------
print("== Test 2: random PC+ND 4-tuples, bound  D_max <= r - #nonconst_rest + d_rest - 1 ==")
random.seed(2026)
def randpoly(dmax, C):
    while True:
        d = random.randint(0, dmax)
        coeffs = [random.randint(-C, C) for _ in range(d+1)]
        if d >= 0 and coeffs[-1] != 0:
            f = ptrim(coeffs)
            if f: return f

viol = 0; checked = 0; trials = 0
maxq = 0.0; best = None
while checked < 400 and trials < 400000:
    trials += 1
    f1 = randpoly(4, 5); f2 = randpoly(4, 5); f3 = randpoly(4, 5)
    f4 = pneg(padd(padd(f1, f2), f3))
    tup = [f1, f2, f3, f4]
    if any(not p for p in tup): continue
    if all(deg(p) == 0 for p in tup): continue
    good = True
    for i, j in itertools.combinations(range(4), 2):
        if deg(pgcd(tup[i], tup[j])) > 0: good = False; break
    if not good: continue
    nd = True
    for r in range(1, 4):
        for S in itertools.combinations(range(4), r):
            s = []
            for i in S: s = padd(s, tup[i])
            if ptrim(s) == []: nd = False
    if not nd: continue
    checked += 1
    ds = sorted(deg(p) for p in tup)
    r = omega(pmul(pmul(pmul(tup[0], tup[1]), tup[2]), tup[3]))
    # pair = two largest degrees; rest = other two
    dmax = ds[3]; drest = ds[1]  # rest max = second smallest
    # careful: sorted ascending d0<=d1<=d2<=d3; pair uses d3,d2; rest = d0,d1; d_rest = d1
    nonconst_rest = sum(1 for p in tup if deg(p) > 0) - 2
    bound = r - max(nonconst_rest, 0) + drest - 1
    if dmax > bound:
        viol += 1
        print("VIOLATION:", [ptrim(p) for p in tup], "dmax", dmax, "r", r, "drest", drest, "bound", bound)
    if r > 0:
        q = dmax / r
        if q > maxq: maxq, best = q, (ds, r)
print(f"checked {checked} tuples ({trials} trials), violations: {viol}, max quality found: {maxq:.3f}, profile {best}")

# ---------- Test 3: integer PC+ND 4-tuples, strata and PR'' profile ----------
print("== Test 3: integer PC+ND 4-tuples, |a_i| <= 60 ==")
B = 60
sieve = list(range(200010))
for i in range(2, len(sieve)):
    if sieve[i] == i:
        for j in range(2*i, len(sieve), i): sieve[j] = i
def rad(m):
    m = abs(m); r = 1
    while m > 1:
        p = sieve[m]; r *= p
        while m % p == 0: m //= p
    return r
def igcd(a, b):
    while b: a, b = b, a % b
    return abs(a)

cnt = 0; exc = 0; maxq = 0; bestq = None
demp_min = None; deмп = []
delta_gt_R = 0; delta_le_R = 0
maxq_deltale = 0
for a1 in range(-B, B+1):
    if a1 == 0: continue
    for a2 in range(a1+1, B+1):
        if a2 == 0: continue
        if igcd(a1, a2) != 1: continue
        for a3 in range(-B, B+1):
            if a3 == 0: continue
            if igcd(a1, a3) != 1 or igcd(a2, a3) != 1: continue
            a4 = -(a1+a2+a3)
            if a4 == 0 or abs(a4) > 4*B: continue
            if igcd(a1, a4) != 1 or igcd(a2, a4) != 1 or igcd(a3, a4) != 1: continue
            tup = (a1, a2, a3, a4)
            nd = True
            for r_ in range(1, 4):
                for S in itertools.combinations(range(4), r_):
                    if sum(tup[i] for i in S) == 0: nd = False
            if not nd: continue
            cnt += 1
            H = max(abs(x) for x in tup)
            R = 1
            for x in tup: R *= rad(x)
            Rl, Hl = math.log(R), math.log(H)
            q = Hl/Rl if R > 1 else float('inf')
            hs = sorted(math.log(abs(x)) for x in tup)
            delta = hs[1] + hs[2]
            # max entry and second max entry (distinct indices)
            idx = sorted(range(4), key=lambda i: -abs(tup[i]))
            s = tup[idx[0]] + tup[idx[1]]
            if s == 0: continue
            if R <= H:
                exc += 1
                d = math.log(rad(s))/Hl if H > 1 else None
                if d is not None:
                    deмп.append(d)
                    if demp_min is None or d < demp_min: demp_min = d
            if delta > Rl: delta_gt_R += 1
            else:
                delta_le_R += 1
                if q > maxq_deltale: maxq_deltale = q
            if q > maxq: maxq, bestq = q, tup
print(f"PC+ND 4-tuples found: {cnt}")
print(f"max quality: {maxq:.4f} at {bestq}")
print(f"strata: Delta > R_log: {delta_gt_R},  Delta <= R_log: {delta_le_R}")
print(f"max quality within Delta<=R stratum: {maxq_deltale:.4f}")
print(f"tuples with R <= H (exceptional regime): {exc}")
if deмп:
    print(f"empirical PR'' exponent  log(rad(a_max+a_second))/log(H):  min {min(deмп):.4f}, median {sorted(deмп)[len(deмп)//2]:.4f}")

# ---------- Test 4: corrected balanced-stratum example (1, 3, M, -M-4) ----------
print("== Test 4: family (1, 3, M, -M-4), M = 1 mod 6 ==")
found = []
for M in range(7, 200000, 6):
    if M % 3 != 1: continue
    tup = (1, 3, M, -M-4)
    H = M+4
    R = 3*rad(M)*rad(M+4)
    Rl, dl = math.log(R), math.log(3)+math.log(M)
    if Rl < dl:   # Delta > R_log
        q = math.log(H)/Rl
        found.append((M, round(q,4), R, rad(M), rad(M+4)))
        if len(found) >= 8: break
print("M with Delta > R_log:", found if found else "none up to 200000")
M = 7
tup = (1, 3, 7, -11)
print("sanity (1,3,7,-11): sum", sum(tup), "pairwise coprime:",
      all(igcd(tup[i],tup[j])==1 for i,j in itertools.combinations(range(4),2)),
      "ND:", all(sum(tup[i] for i in S)!=0 for r_ in range(1,4) for S in itertools.combinations(range(4),r_)),
      "Delta=log21=%.3f  R_log=log231=%.3f" % (math.log(21), math.log(231)))
