import math, itertools, random, time, signal
from array import array
T0 = time.time()
def log(msg):
    print(f"[{time.time()-T0:7.1f}s] {msg}", flush=True)
log("Part XVIII verifier start")

# ======== machinery (verbatim from verify_part15.py) ========
SB = 2000000
sieve = list(range(SB))
for i in range(2, int(SB**0.5)+1):
    if sieve[i] == i:
        for j in range(i*i, SB, i):
            if sieve[j] == j: sieve[j] = i
def rad(m):
    m = abs(m); r = 1
    while m > 1:
        p = sieve[m]; r *= p
        while m % p == 0: m //= p
    return r
def igcd(a, b):
    while b: a, b = b, a % b
    return abs(a)
def mr(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n-1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x == 1 or x == n-1: continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
SMALL_PRIMES = [p for p in range(2, 1000) if sieve[p] == p]
def pfactor_fast(n):
    n = abs(n); fac = {}
    for p in SMALL_PRIMES:
        if p*p > n: break
        while n % p == 0: fac[p] = fac.get(p,0)+1; n //= p
    if n == 1: return fac
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1: continue
        if mr(m): fac[m] = fac.get(m,0)+1; continue
        x0 = 2
        while True:
            c = 1
            while True:
                x = x0; y = x0; d2 = 1
                while d2 == 1:
                    x = (x*x+c) % m
                    y = (y*y+c) % m; y = (y*y+c) % m
                    d2 = math.gcd(abs(x-y), m)
                if d2 != m: break
                c += 1
            stack.append(d2); stack.append(m//d2); break
    return fac
def rad_big(n):
    r = 1
    for p in pfactor_fast(n): r *= p
    return r

SB2 = 10**7 + 2
log("building SPF sieve to 1e7+2 ...")
spf = array('i', range(SB2))
for i in range(2, int(SB2**0.5)+1):
    if spf[i] == i:
        for j in range(i*i, SB2, i):
            if spf[j] == j: spf[j] = i
log("SPF sieve done")
def rad_s(m):
    m = abs(m)
    if m >= SB2: return rad_big(m)
    r = 1
    while m > 1:
        p = spf[m]; r *= p
        while m % p == 0: m //= p
    return r
def prime_factors_small(n):
    fs = set()
    while n > 1:
        p = spf[n]; fs.add(p)
        while n % p == 0: n //= p
    return fs
def RR(v, cache):
    if v in cache: return cache[v]
    r = rad(v) if abs(v) < SB else rad_big(v)
    cache[v] = r
    return r
def is_pp(n):
    b = 2
    while 2**b <= n:
        a = int(round(n ** (1.0/b)))
        for aa in (a-1, a, a+1):
            if aa >= 2 and aa**b == n: return True
        b += 1
    return False
def pc_nd(tup):
    L = len(tup)
    for i in range(L):
        for j in range(i+1, L):
            if igcd(tup[i], tup[j]) != 1: return False, False
    for m in range(1, L):
        for S in itertools.combinations(range(L), m):
            if sum(tup[i] for i in S) == 0: return True, False
    return True, True
def value_set(tup):
    V = set(tup) | set(-t for t in tup)
    for i, j in itertools.combinations(range(len(tup)), 2):
        s = tup[i] + tup[j]
        if s != 0: V.add(s); V.add(-s)
    V.discard(0)
    return V
def lam(t, R, cache):
    x, y, z = t
    g = igcd(igcd(abs(x), abs(y)), abs(z))
    rho = g * RR(abs(x)//g, cache) * RR(abs(y)//g, cache) * RR(abs(z)//g, cache)
    return math.log(rho)/math.log(R)
def full_triples(tup):
    H = max(abs(t) for t in tup)
    merges = []
    for i, j in itertools.combinations(range(len(tup)), 2):
        s = tup[i] + tup[j]
        if s == 0: continue
        rest = (s,) + tuple(tup[m] for m in range(len(tup)) if m not in (i, j))
        mpc, _ = pc_nd(rest)
        if mpc: merges.append(rest)
    V = value_set(tup)
    for rest in merges: V |= value_set(rest)
    out = []
    for x, y in itertools.combinations_with_replacement(sorted(V), 2):
        z = -(x+y)
        if z in V and max(abs(x), abs(y), abs(z)) >= H:
            out.append((x, y, z))
    return out
def unitary_divisors(fac):
    pps = [p**e for p, e in fac.items()]
    divs = [1]
    for pp in pps: divs += [d*pp for d in divs]
    return divs
def partition_reps_n(tup):
    n = len(tup); reps = set()
    for i in range(n):
        rest = [m for m in range(n) if m != i]
        for p1 in itertools.combinations(rest, 2):
            rest2 = [m for m in rest if m not in p1]
            for p2 in itertools.combinations(rest2, 2):
                for sgn in (1, -1):
                    x, y, z = sgn*tup[i], sgn*(tup[p1[0]]+tup[p1[1]]), sgn*(tup[p2[0]]+tup[p2[1]])
                    if 0 in (x, y, z): continue
                    reps.add(tuple(sorted((x, y, z))))
    return reps
def merge_reps(tup):
    n = len(tup); reps = set()
    for i, j in itertools.combinations(range(n), 2):
        for sgn in (1, -1):
            x, y = sgn*tup[i], sgn*tup[j]
            z = -(x+y)
            if z == 0: continue
            reps.add(tuple(sorted((x, y, z))))
    return reps
def squarefree_s(m): return rad_s(m) == abs(m)
def vp(n, p):
    v = 0
    while n % p == 0: n //= p; v += 1
    return v
def audit_tuple(tup):
    ri = partition_reps_n(tup); rm = merge_reps(tup)
    cnt = {'I': 0, 'II': 0, 'III': 0}
    cop = {'I': 0, 'II': 0, 'III': 0}
    hits = {'I': 0, 'II': 0, 'III': 0}
    best3 = 0.0
    for t in full_triples(tup):
        ts = tuple(sorted(t))
        typ = 'I' if ts in ri else ('II' if ts in rm else 'III')
        cnt[typ] += 1
        x, y, z = t
        if igcd(x, y) == 1 and igcd(y, z) == 1:
            cop[typ] += 1
            qT = math.log(max(abs(x), abs(y), abs(z)))/math.log(rad_s(x)*rad_s(y)*rad_s(z))
            if qT > 1: hits[typ] += 1
            if typ == 'III': best3 = max(best3, qT)
    return cnt, cop, hits, best3

# ======== Part XVI additions: Brent factorizer + striped radical ========
class QTimeout(Exception): pass
def _qh(s, f): raise QTimeout()
signal.signal(signal.SIGALRM, _qh)

def brent_factor(n):
    if n % 2 == 0: return 2
    if n % 3 == 0: return 3
    for c in (1, 2, 3, 5, 7, 11, 13):
        x = y = 2; r = 1; q = 1; g = 1; ys = y
        while g == 1:
            x = y
            for _ in range(r): y = (y*y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y*y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += 128
            r <<= 1
        if g != n: return g
        g = 1; y = ys
        while g == 1:
            y = (y*y + c) % n
            g = math.gcd(abs(x - y), n)
        if g != n: return g
    return n
def pfactor2(n):
    n = abs(n); fac = {}
    for p in SMALL_PRIMES:
        if p*p > n: break
        while n % p == 0: fac[p] = fac.get(p,0)+1; n //= p
    if n == 1: return fac
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1: continue
        if mr(m): fac[m] = fac.get(m,0)+1; continue
        d = brent_factor(m)
        if d == m:
            for k2, v2 in pfactor_fast(m).items(): fac[k2] = fac.get(k2,0)+v2
            continue
        stack.append(d); stack.append(m//d)
    return fac
PR10K = [p for p in range(2, 10000) if spf[p] == p]
def radx(n):
    m = abs(n)
    if m < SB2: return rad_s(m)
    r = 1
    for p in PR10K:
        if p*p > m: break
        if m % p == 0:
            r *= p
            while m % p == 0: m //= p
    if m == 1: return r
    if m < SB2:
        while m > 1:
            t = spf[m]; r *= t
            while m % t == 0: m //= t
        return r
    if mr(m): return r * m
    for a in pfactor2(m): r *= a
    return r


# ======== Part XVIII header: title + self-test ========
print("== Part XVIII: tower of transfer constants, n=6 Master Reduction inputs, identity census at n=6, Lambda_M>1 phenomenon ==", flush=True)
log("self-test: radx vs rad_big (60 values in (1e8,1e9))")
random.seed(18)
for _ in range(60):
    n = random.randrange(10**8+3, 10**9, 2)
    assert radx(n) == rad_big(n), n
log("self-test passed")

_cache = {}
def radt(v, cache=_cache):
    v = abs(v)
    r = cache.get(v)
    if r is None:
        r = radx(v); cache[v] = r
    return r
def rad_prod(tup, cache=_cache):
    r = 1
    for t in tup: r *= radt(t, cache)
    return r
def merges_of(tup, need_pc=True):
    out = []
    n = len(tup)
    for i, j in itertools.combinations(range(n), 2):
        s = tup[i] + tup[j]
        if s == 0: continue
        rest = (s,) + tuple(tup[m] for m in range(n) if m not in (i, j))
        if need_pc:
            mpc, mnd = pc_nd(rest)
            if not (mpc and mnd): continue
        out.append(rest)
    return out
def rho3plus(t3, cache=_cache):
    g = igcd(igcd(abs(t3[0]), abs(t3[1])), abs(t3[2]))
    return g * radt(t3[0]//g, cache) * radt(t3[1]//g, cache) * radt(t3[2]//g, cache)
def min_lam(tup, R, cache=_cache):
    ts = full_triples(tup)
    if not ts: return math.inf
    return min(lam(t, R, cache) for t in ts)
def tower4(w, cache=_cache):
    H = max(abs(t) for t in w)
    R = rad_prod(w, cache); logR = math.log(R)
    best = min_lam(w, R, cache)
    for t3 in merges_of(w, need_pc=False):
        if max(abs(t) for t in t3) < H: continue
        R3 = rad_prod(t3, cache)
        branch = math.log(R3)/logR * math.log(rho3plus(t3, cache))/math.log(R3)
        if branch < best: best = branch
    return best
def tower5(u, cache=_cache):
    H = max(abs(t) for t in u)
    R = rad_prod(u, cache); logR = math.log(R)
    best = min_lam(u, R, cache)
    for w in merges_of(u, need_pc=True):
        if max(abs(t) for t in w) < H: continue
        branch = tower4(w, cache) * math.log(rad_prod(w, cache))/logR
        if branch < best: best = branch
    return best
def tower6(a, cache=_cache):
    H = max(abs(t) for t in a)
    R = rad_prod(a, cache); logR = math.log(R)
    best = min_lam(a, R, cache)
    for w in merges_of(a, need_pc=True):
        if max(abs(t) for t in w) < H: continue
        branch = tower5(w, cache) * math.log(rad_prod(w, cache))/logR
        if branch < best: best = branch
    return best

# ======== R1: identity-triple census at n=6 (30 forms) and n=5 (25 forms) ========
print("== R1: unconditionality / identity-triple census (labels over original value sets) ==", flush=True)
def coeff_map(tup):
    n = len(tup); d = {}
    for i, a in enumerate(tup):
        e = [0]*n; e[i] = 1
        e = tuple(e)
        d.setdefault(a, set()).add(e)
        d.setdefault(-a, set()).add(tuple(-x for x in e))
    for i, j in itertools.combinations(range(n), 2):
        s = tup[i] + tup[j]
        if s == 0: continue
        e = [0]*n; e[i] = 1; e[j] = 1
        e = tuple(e)
        d.setdefault(s, set()).add(e)
        d.setdefault(-s, set()).add(tuple(-x for x in e))
    return d
def _norm(c):
    nc = tuple(-x for x in c)
    return c if c > nc else nc
def labels_of(tup):
    d = coeff_map(tup); V = sorted(d)
    labs = set()
    for xi in range(len(V)):
        x = V[xi]
        for yi in range(xi, len(V)):
            y = V[yi]
            z = -(x+y)
            if z < y or z not in d: continue
            for c1 in d[x]:
                for c2 in d[y]:
                    for c3 in d[z]:
                        labs.add(tuple(sorted((_norm(c1), _norm(c2), _norm(c3)))))
    return labs
def id_labels(n):
    ids = set()
    for i, j in itertools.combinations(range(n), 2):
        ei = [0]*n; ei[i] = 1
        ej = [0]*n; ej[j] = 1
        s = tuple(ei[k]+ej[k] for k in range(n))
        ids.add(tuple(sorted((tuple(ei), tuple(ej), s))))
    if n % 2 == 0 and n >= 6:
        idx = list(range(n))
        def rec(rem, cur):
            if not rem:
                ids.add(tuple(sorted(cur))); return
            i = rem[0]
            for j in rem[1:]:
                chi = [0]*n; chi[i] = 1; chi[j] = 1
                rec([k for k in rem if k not in (i, j)], cur+[tuple(chi)])
        rec(idx, [])
    if n == 5:
        for m in range(n):
            rest = [k for k in range(n) if k != m]
            i = rest[0]
            for j in rest[1:]:
                rem2 = [k for k in rest if k not in (i, j)]
                a, b = rem2
                em = [0]*n; em[m] = 1
                cP = [0]*n; cP[i] = 1; cP[j] = 1
                cQ = [0]*n; cQ[a] = 1; cQ[b] = 1
                ids.add(tuple(sorted((tuple(em), tuple(cP), tuple(cQ)))))
    return ids
def rand_odd_tuple(n, lo, hi):
    while True:
        if n % 2 == 1:
            xs = [random.randrange(lo, hi, 2) for _ in range(n-2)] + [random.randrange(lo+1, hi, 2)]
        else:
            xs = [random.randrange(lo, hi, 2) for _ in range(n-1)]
        a = -sum(xs)
        if a == 0 or a % 2 == 0: continue
        tup = tuple(xs+[a])
        pc, nd = pc_nd(tup)
        if pc and nd: return tup

id6 = id_labels(6); id5 = id_labels(5)
assert len(id6) == 30, len(id6)
assert len(id5) == 25, len(id5)
E_K1 = [(297, 5, 88837, 1.0686), (1323, 5, 1750957, 1.0954), (1061, 7, 1128125, 1.0348),
        (1169, 9, 1373125, 1.1456), (1331, 9, 1778125, 1.2569), (151, 19, 153125, 1.0366),
        (2209, 19, 5010005, 1.0075), (2187, 25, 5173597, 1.4305), (41, 27, 533125, 1.0012),
        (389, 43, 3570125, 1.0855), (361, 47, 5010005, 1.0075),
        (11247, 5, 126495637, 1.0189), (19683, 7, 387422893, 1.0295), (28561, 7, 815733125, 1.0157),
        (24865, 9, 618274789, 1.0395), (9971, 29, 100128125, 1.0961), (29791, 37, 889377845, 1.1352),
        (14641, 39, 216672325, 1.0116), (14641, 89, 277101125, 1.0117), (183, 121, 214392373, 1.038),
        (1521, 121, 216672325, 1.0116), (7921, 121, 277101125, 1.0117), (10059, 127, 361328125, 1.022),
        (49, 169, 815733125, 1.0157), (27, 175, 937891357, 1.0432)]
E_K2 = [(281, 37, 5, 9, 1.3339, 1.4183), (951, 25, 109, 3, 1.0696, 1.1230), (5857, 125, 653, 3, 1.1597, 1.1764),
        (94109, 25, 2069, 3, 1.1067, 1.4168), (784575, 151, 8509, 3, 1.0889, 1.3800)]
for p, q, r, q6 in E_K1:
    assert 3+p*p+q**4 == r, (p, q, r)
for p, q, r, k, q6, L6 in E_K2:
    assert 3+p*p+q**4 == r**k, (p, q, r, k)
log("exceptional lists verified (25 k=1 + 5 k>=2)")

fam6 = []
for q in range(3, 45):
    q4 = q**4
    if q4 + 3 > 10**6: break
    for p in range(1, math.isqrt(10**6 - 3 - q4)+1, 2):
        if p % 2 == q % 2: continue
        if igcd(p, q) != 1: continue
        r = 3+p*p+q4
        if igcd(p, r) != 1 or igcd(q, r) != 1: continue
        fam6.append((1, 1, 1, p*p, q4, -r))
fam6 = fam6[::7][:40]
fam5 = []
for q in range(3, 40):
    q4 = q**4
    if q4 + 2 > 10**6: break
    for p in range(1, math.isqrt(10**6 - 2 - q4)+1, 2):
        if p % 2 == q % 2: continue
        if igcd(p, q) != 1: continue
        r = 2+p*p+q4
        if igcd(p, r) != 1 or igcd(q, r) != 1: continue
        fam5.append((1, 1, p*p, q4, -r))
fam5 = fam5[::9][:30]

random.seed(181)
samples6 = [rand_odd_tuple(6, 3, 40) for _ in range(60)] + [rand_odd_tuple(6, 3, 400) for _ in range(40)] \
           + [rand_odd_tuple(6, 3, 3000) for _ in range(30)] + fam6 \
           + [(1, 1, 1, p*p, q**4, -r) for p, q, r, _ in E_K1] \
           + [(1, 1, 1, p*p, q**4, -(r**k)) for p, q, r, k, _, _ in E_K2]
inter = None
for t in samples6:
    L = labels_of(t)
    inter = L if inter is None else (inter & L)
assert inter == id6, ("n=6 label intersection mismatch", len(inter), len(id6), sorted(inter - id6)[:3], sorted(id6 - inter)[:3])
log("R1: n=6 label intersection over %d PC+ND tuples = exactly 30 identity forms (15 A-type + 15 C-type)" % len(samples6))
samples5 = [rand_odd_tuple(5, 3, 40) for _ in range(30)] + [rand_odd_tuple(5, 3, 500) for _ in range(30)] + fam5 \
           + [(1, 1, 485**2, 16**4, -67**3), (1, 1, 20816**2, 119**4, -859**3)]
inter5 = None
for t in samples5:
    L = labels_of(t)
    inter5 = L if inter5 is None else (inter5 & L)
assert inter5 == id5, ("n=5 label intersection mismatch", len(inter5), len(id5))
log("R1: n=5 label intersection over %d PC+ND tuples = exactly 25 identity forms (consistency with Prop 36.1)" % len(samples5))

# ======== R2: the tower on the 30 n=6 exceptionals (WP-15 inputs) ========
print("== R2: full tower Lambda_6 on all 30 n=6 exceptionals (direct vs merge branches) ==", flush=True)
rows = []
for p, q, r, q6r in E_K1:
    a = (1, 1, 1, p*p, q**4, -r)
    pc, nd = pc_nd(a)
    assert pc and nd, a
    R = rad_prod(a)
    q6 = math.log(r)/math.log(R)
    assert R < r and abs(q6 - q6r) < 1e-3, (p, q, q6, q6r)
    Ld = min_lam(a, R)
    Lf = tower6(a)
    nm = len(merges_of(a))
    rows.append((p, q, r, q6, Ld, Lf, nm))
for p, q, r, k, q6r, L6r in E_K2:
    a = (1, 1, 1, p*p, q**4, -(r**k))
    pc, nd = pc_nd(a)
    assert pc and nd, a
    R = rad_prod(a)
    q6 = math.log(r**k)/math.log(R)
    assert abs(q6 - q6r) < 1e-3, (p, q, q6, q6r)
    Ld = min_lam(a, R)
    assert abs(Ld - L6r) < 2e-3, (p, q, Ld, L6r)
    Lf = tower6(a)
    nm = len(merges_of(a))
    rows.append((p, q, r**k, q6, Ld, Lf, nm))
assert len(rows) == 30
telesc = sum(1 for row in rows if abs(row[5] - row[4]) < 1e-9)
deep_dir = sum(1 for row in rows if row[4] > (row[3]+1)/2)
deep_full = sum(1 for row in rows if row[5] > (row[3]+1)/2)
min_marg = min(row[5] - (row[3]+1)/2 for row in rows)
log("R2: 30/30 audited: q6 in [%.4f, %.4f]; Lambda_full = Lambda_direct (tower telescopes) on %d/30; #PC-merges range [%d, %d]"
    % (min(r[3] for r in rows), max(r[3] for r in rows), telesc, min(r[6] for r in rows), max(r[6] for r in rows)))
log("R2: DEEP (direct branch, Manufacture sense) %d/30; DEEP (full tower) %d/30; min margin Lambda_full-(q6+1)/2 = %.4f"
    % (deep_dir, deep_full, min_marg))
for row in rows:
    if abs(row[5] - row[4]) >= 1e-9:
        log("R2: tower strictly below direct at (%d,%d): Lambda_dir=%.4f Lambda_full=%.4f" % (row[0], row[1], row[4], row[5]))
rec58 = [row for row in rows if row[2] == 5**9][0]
log("R2: 5^9 record tuple: q6=%.4f Lambda_dir=%.4f (recorded 1.4183) Lambda_full=%.4f" % (rec58[3], rec58[4], rec58[5]))
assert abs(rec58[4] - 1.4183) < 2e-3
orphan1 = (1, 1, 485**2, 16**4, -67**3); orphan2 = (1, 1, 20816**2, 119**4, -859**3)
L5o1 = tower5(orphan1); L5o2 = tower5(orphan2)
log("R2: n=5 orphan tower regression: Lambda5(67^3)=%.4f (recorded 1.2429), Lambda5(859^3)=%.4f (recorded 1.3364)" % (L5o1, L5o2))
assert abs(L5o1 - 1.2429) < 1e-3 and abs(L5o2 - 1.3364) < 1e-3

# ======== R3: the Lambda_M > 1 phenomenon (D_M < 0) ========
print("== R3: merges with Lambda_M > 1 (rad(s) > rad(a_i)*rad(a_j)) -- the recorded Lambda_M<=1 step is false ==", flush=True)
adv = (1, 5, 1024, 3, -1033)
pc, nd = pc_nd(adv)
assert pc and nd
w = None
for i, j in itertools.combinations(range(5), 2):
    if {adv[i], adv[j]} == {1024, 3}:
        w = (adv[i]+adv[j],) + tuple(adv[m] for m in range(5) if m not in (i, j))
assert w == (1027, 1, 5, -1033), w
mpc, mnd = pc_nd(w)
assert mpc and mnd
assert rad_prod((1027,)) == 1027 and rad_prod((1024,))*rad_prod((3,)) == 6
lamM_adv = math.log(rad_prod(w))/math.log(rad_prod(adv))
log("R3: adversary %s: merge {1024,3} -> (1027, 1, 5, -1033) PC+ND; rad(s)=1027 > rad(a_i)*rad(a_j)=6; Lambda_M = %.4f > 1 (exact: 1027 > 6)"
    % (str(adv), lamM_adv))
assert rad_prod(w) > rad_prod(adv)
def dM_neg_count(coll, tag):
    neg = tot = 0
    for a in coll:
        for i, j in itertools.combinations(range(len(a)), 2):
            s = a[i]+a[j]
            if s == 0: continue
            rest = (s,) + tuple(a[m] for m in range(len(a)) if m not in (i, j))
            mpc, mnd = pc_nd(rest)
            if not mpc: continue
            tot += 1
            if radt(s) > radt(a[i])*radt(a[j]): neg += 1
    log("R3: %s: PC merges = %d, with Lambda_M > 1 (D_M < 0) = %d" % (tag, tot, neg))
    return tot, neg
t6, neg6 = dM_neg_count(samples6, "n=6 sample set")
t5, neg5 = dM_neg_count(samples5, "n=5 sample set")
assert neg6 > 0

# ======== R4: full-tower live off-family + A_6 stratum margins + abc-shadow ========
print("== R4: full tower on generic tuples (merge branch live), stratum margins, abc-shadow ==", flush=True)
random.seed(182)
live = 0
for a in random.sample(samples6[:130], 60):
    Ld = min_lam(a, rad_prod(a))
    Lf = tower6(a)
    if Lf < Ld - 1e-9: live += 1
log("R4: full tower strictly below direct branch on %d/60 generic PC+ND 6-tuples (merge branch live off-family)" % live)
marg = sorted((row[5] - (row[3]+1)/2, row[0], row[1]) for row in rows)
log("R4: A_6 margins (Lambda_full-(q6+1)/2), 5 smallest: " + ", ".join("(%.4f; %d,%d)" % (m, p, q) for m, p, q in marg[:5]))
supdef = 0.0; worst = None
for p, q, r, q6, Ld, Lf, nm in rows:
    d = (q6 - Lf)*math.log(rad_prod((1, 1, 1, p*p, q**4, -r)))
    if d > supdef: supdef, worst = d, (p, q)
log("R4: sup over 30 exceptionals of (q6 - Lambda_full)*log R = %.4f at %s (O(1)-bounded: transfer defect empirically O(1/log R))" % (supdef, str(worst)))
assert supdef < 5

log("ALL DONE")
