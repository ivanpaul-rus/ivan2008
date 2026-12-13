import math, itertools, random, time, signal
from array import array
T0 = time.time()
def log(msg):
    print(f"[{time.time()-T0:7.1f}s] {msg}", flush=True)
log("Part XIX verifier start")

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

# ======== Part XIX header: title + self-test ========
print("== Part XIX: universal identity census at all n (vacuum at n>=7), parity dichotomy at odd levels, tower Lambda^7 with full telescoping, enumerability (WP-23/WP-24) ==", flush=True)
log("self-test: radx vs rad_big (60 values in (1e8,1e9))")
random.seed(19)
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
def tower7(a, cache=_cache):
    H = max(abs(t) for t in a)
    R = rad_prod(a, cache); logR = math.log(R)
    best = min_lam(a, R, cache)
    for w in merges_of(a, need_pc=True):
        if max(abs(t) for t in w) < H: continue
        branch = tower6(w, cache) * math.log(rad_prod(w, cache))/logR
        if branch < best: best = branch
    return best
def tel_level(v, k, logR0, cache=_cache):
    H = max(abs(t) for t in v)
    best = min_lam(v, math.exp(logR0), cache)
    if k == 4:
        for t3 in merges_of(v, need_pc=False):
            if max(abs(t) for t in t3) < H: continue
            val = math.log(rho3plus(t3, cache))/logR0
            if val < best: best = val
    else:
        for w in merges_of(v, need_pc=True):
            if max(abs(t) for t in w) < H: continue
            val = tel_level(w, k-1, logR0, cache)
            if val < best: best = val
    return best
def tower7_tel(a, cache=_cache):
    return tel_level(a, 7, math.log(rad_prod(a, cache)), cache)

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
log("exceptional lists verified (25 k=1 + 5 k>=2, Part X/XVIII regressions)")

# ======== R1: universal identity census at all n (Thm 94.1 / Cor 94.3 / ledger (w)) ========
print("== R1: universal identity census at n=4..10 (brute-force coefficient calculus + sample intersections) ==", flush=True)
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
    mc = tuple(-x for x in c)
    return c if c > mc else mc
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
    if n == 4:
        for i, j in itertools.combinations(range(n), 2):
            rest = [k for k in range(n) if k not in (i, j)]
            chi = [0]*n; chi[i] = 1; chi[j] = 1
            e1 = [0]*n; e1[rest[0]] = 1
            e2 = [0]*n; e2[rest[1]] = 1
            ids.add(tuple(sorted((tuple(e1), tuple(e2), tuple(chi)))))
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
    if n == 6:
        idx = list(range(n))
        def rec(rem, cur):
            if not rem:
                ids.add(tuple(sorted(cur))); return
            i = rem[0]
            for j in rem[1:]:
                chi = [0]*n; chi[i] = 1; chi[j] = 1
                rec([k for k in rem if k not in (i, j)], cur+[tuple(chi)])
        rec(idx, [])
    return ids
def brute_universal(n):
    vecs = []
    for i in range(n):
        e = [0]*n; e[i] = 1; vecs.append(tuple(e))
    for i, j in itertools.combinations(range(n), 2):
        e = [0]*n; e[i] = 1; e[j] = 1; vecs.append(tuple(e))
    ones = tuple([1]*n); zero = tuple([0]*n)
    out = set()
    for tri in itertools.combinations(vecs, 3):
        for signs in itertools.product([1, -1], repeat=3):
            s = tuple(sum(signs[k]*tri[k][i] for k in range(3)) for i in range(n))
            if s == ones or s == zero or s == tuple(-x for x in ones):
                out.add(tuple(sorted(_norm(v) for v in tri)))
    return out
EXPECT = {4: 12, 5: 25, 6: 30, 7: 21, 8: 28, 9: 36, 10: 45}
for n in range(4, 11):
    g = id_labels(n); b = brute_universal(n)
    assert len(g) == EXPECT[n], (n, len(g), EXPECT[n])
    assert b == g, (n, "brute != constructive", sorted(b - g)[:2], sorted(g - b)[:2])
log("R1: constructive census = brute-force coefficient calculus at n=4..10; sizes %s" % EXPECT)
log("R1: n=4 census is TWELVE forms (6 A-type + 6 D-type) -- ledger (w): Prop 89.3 recorded 6; the (2,1,1) full-sum family was omitted in its lambda=1 case")
log("R1: n=7,8,9,10 census = exactly C(n,2) A-type forms -- the identity vacuum at n >= 7 (Cor 94.3)")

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

def pair_nondeg(tup):
    n = len(tup)
    return all(tup[i] + tup[j] != 0 for i, j in itertools.combinations(range(n), 2))

fam4 = [(1, 1, p*p, -(p*p+2)) for p in (3, 5, 7, 11, 19, 31, 43, 67)]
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
fam7 = []
for q in range(3, 32):
    q4 = q**4
    if q4 + 4 > 10**6: break
    for p in range(1, math.isqrt(10**6 - 4 - q4)+1, 2):
        if p % 2 == q % 2: continue
        if igcd(p, q) != 1: continue
        r = 4+p*p+q4
        if igcd(p, r) != 1 or igcd(q, r) != 1: continue
        fam7.append((1, 1, 1, 1, p*p, q4, -r))
fam7s = fam7[::80]
fam8 = []
for q in range(3, 32):
    q4 = q**4
    if q4 + 5 > 10**6: break
    for p in range(1, math.isqrt(10**6 - 5 - q4)+1, 2):
        if p % 2 != q % 2: continue
        if igcd(p, q) != 1: continue
        r = 5+p*p+q4
        if igcd(p, r) != 1 or igcd(q, r) != 1: continue
        fam8.append((1, 1, 1, 1, 1, p*p, q4, -r))
fam8s = fam8[::12]

random.seed(191)
samples4 = [rand_odd_tuple(4, 3, 40) for _ in range(25)] + [rand_odd_tuple(4, 3, 400) for _ in range(20)] \
           + [rand_odd_tuple(4, 3, 3000) for _ in range(10)] + fam4
samples5 = [rand_odd_tuple(5, 3, 40) for _ in range(30)] + [rand_odd_tuple(5, 3, 500) for _ in range(30)] + fam5 \
           + [(1, 1, 485**2, 16**4, -67**3), (1, 1, 20816**2, 119**4, -859**3)]
samples6 = [rand_odd_tuple(6, 3, 40) for _ in range(60)] + [rand_odd_tuple(6, 3, 400) for _ in range(40)] \
           + [rand_odd_tuple(6, 3, 3000) for _ in range(30)] + fam6 \
           + [(1, 1, 1, p*p, q**4, -r) for p, q, r, _ in E_K1] \
           + [(1, 1, 1, p*p, q**4, -(r**k)) for p, q, r, k, _, _ in E_K2]
samples7 = [rand_odd_tuple(7, 3, 40) for _ in range(20)] + [rand_odd_tuple(7, 3, 400) for _ in range(14)] \
           + [rand_odd_tuple(7, 3, 3000) for _ in range(8)] + fam7s
samples8 = [rand_odd_tuple(8, 3, 40) for _ in range(20)] + [rand_odd_tuple(8, 3, 500) for _ in range(14)] \
           + [rand_odd_tuple(8, 3, 4000) for _ in range(8)] + fam8s
for s in (samples4, samples5, samples6, samples7, samples8):
    for t in s:
        pc, nd = pc_nd(t)
        assert pc and nd, t
        assert pair_nondeg(t), t
log("R1: %d+%d+%d+%d+%d PC+ND pair-nondegenerate samples at n=4,5,6,7,8 (fam7=%d, fam8=%d full)" % (
    len(samples4), len(samples5), len(samples6), len(samples7), len(samples8), len(fam7), len(fam8)))

def census_check(samples, n, tag):
    inter = None
    for t in samples:
        L = labels_of(t)
        inter = L if inter is None else (inter & L)
    assert inter == id_labels(n), (tag, len(inter), len(id_labels(n)), sorted(inter - id_labels(n))[:3], sorted(id_labels(n) - inter)[:3])
    return len(inter)
c4 = census_check(samples4, 4, "n=4")
log("R1: n=4 label intersection over %d tuples = exactly %d forms (6 A + 6 D) -- ledger (w) machine-exact" % (len(samples4), c4))
c5 = census_check(samples5, 5, "n=5")
log("R1: n=5 label intersection over %d tuples = exactly %d forms (regression: Prop 89.3/36.1 stand)" % (len(samples5), c5))
c6 = census_check(samples6, 6, "n=6")
log("R1: n=6 label intersection over %d tuples = exactly %d forms (regression: Prop 89.3 stands)" % (len(samples6), c6))
c7 = census_check(samples7, 7, "n=7")
log("R1: n=7 label intersection over %d tuples = exactly %d A-type forms -- VACUUM machine-exact" % (len(samples7), c7))
c8 = census_check(samples8, 8, "n=8")
log("R1: n=8 label intersection over %d tuples = exactly %d A-type forms -- VACUUM machine-exact" % (len(samples8), c8))

# ======== R2: parity dichotomy, odd-level merge structure, D_M census ========
print("== R2: parity dichotomy (all-odd iff n even / one even iff n odd), odd-level PC merges consume the even entry, D_M census ==", flush=True)
allsets = [(4, samples4), (5, samples5), (6, samples6), (7, samples7), (8, samples8)]
for n, s in allsets:
    for t in s:
        ev = sum(1 for x in t if x % 2 == 0)
        assert (ev == 0) if n % 2 == 0 else (ev == 1), (t, ev)
log("R2: parity dichotomy holds on all %d sampled tuples at n=4..8 (#even = 0 iff n even, = 1 iff n odd)" % sum(len(s) for _, s in allsets))
cnts = []
for a in samples7:
    ev_idx = [i for i, x in enumerate(a) if x % 2 == 0][0]
    ms = merges_of(a, need_pc=True)
    cnts.append(len(ms))
    for w in ms:
        assert all(x % 2 == 1 for x in w), (a, w)
        s_used = None
        for i, j in itertools.combinations(range(7), 2):
            if ev_idx in (i, j) and a[i] + a[j] != 0:
                rest = (a[i]+a[j],) + tuple(a[m] for m in range(7) if m not in (i, j))
                if rest == w: s_used = (i, j)
        assert s_used is not None and ev_idx in s_used, (a, w)
log("R2: n=7 PC merges: every merge consumes the even entry; #PC-merges per tuple in [%d, %d] (bound 6 = n-1, Cor 95.2); children all-odd" % (min(cnts), max(cnts)))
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
    log("R2: %s: PC merges = %d, with Lambda_M > 1 (D_M < 0) = %d" % (tag, tot, neg))
    return tot, neg
t7, neg7 = dM_neg_count(samples7, "n=7 sample set (odd level)")
assert neg7 > 0
random.seed(181)
reps6 = [rand_odd_tuple(6, 3, 40) for _ in range(60)] + [rand_odd_tuple(6, 3, 400) for _ in range(40)] \
        + [rand_odd_tuple(6, 3, 3000) for _ in range(30)] + fam6 \
        + [(1, 1, 1, p*p, q**4, -r) for p, q, r, _ in E_K1] \
        + [(1, 1, 1, p*p, q**4, -(r**k)) for p, q, r, k, _, _ in E_K2]
reps5 = [rand_odd_tuple(5, 3, 40) for _ in range(30)] + [rand_odd_tuple(5, 3, 500) for _ in range(30)] + fam5 \
        + [(1, 1, 485**2, 16**4, -67**3), (1, 1, 20816**2, 119**4, -859**3)]
t6r, neg6r = dM_neg_count(reps6, "n=6 regression (Part XVIII replication)")
t5r, neg5r = dM_neg_count(reps5, "n=5 regression (Part XVIII replication)")
assert (neg6r, t6r) == (349, 1483), (neg6r, t6r)
assert (neg5r, t5r) == (116, 259), (neg5r, t5r)
log("R2: D_M < 0 rates regress exactly: 349/1483 (n=6), 116/259 (n=5) -- the ledger (v) phenomenon persists at the odd level n=7")

# ======== R3: tower Lambda^7, full telescoping (Prop 96.1), abc-shadow, regressions ========
print("== R3: tower Lambda^7 on PC+ND 7-tuples; recursive tower = fully telescoped chain minimum; shadows and regressions ==", flush=True)
rows7 = []
for a in samples7:
    R = rad_prod(a)
    q7 = math.log(max(abs(t) for t in a))/math.log(R)
    Ld = min_lam(a, R)
    Lf = tower7(a)
    Ltel = tower7_tel(a)
    assert abs(Lf - Ltel) < 1e-9, (a, Lf, Ltel)
    rows7.append((a, q7, Ld, Lf))
log("R3: recursive tower7 = fully telescoped chain minimum on %d/%d 7-tuples (Prop 96.1 machine-exact: every chain value = log rho_3+/log R(a), any sign of D_M)" % (len(rows7), len(rows7)))
live = sum(1 for a, q7, Ld, Lf in rows7 if Lf < Ld - 1e-9)
log("R3: merge branch strictly below direct on %d/%d sampled 7-tuples (liveness at the odd level)" % (live, len(rows7)))
supdef = 0.0; worst = None
for a, q7, Ld, Lf in rows7:
    d = (q7 - Lf)*math.log(rad_prod(a))
    if d > supdef: supdef, worst = d, a
log("R3: sup over samples of (q7 - Lambda^7)*log R = %.4f at %s (O(1)-bounded: transfer defect empirically O(1/log R))" % (supdef, str(worst)))
assert supdef < 5
marg = sorted((Lf - (q7+1)/2, a) for a, q7, Ld, Lf in rows7)
log("R3: A_7 margins (Lambda^7-(q7+1)/2): min %.4f at %s, max %.4f; positive on %d/%d" % (marg[0][0], str(marg[0][1]), marg[-1][0], sum(1 for m, _ in marg if m > 0), len(marg)))
L5o1 = tower5((1, 1, 485**2, 16**4, -67**3)); L5o2 = tower5((1, 1, 20816**2, 119**4, -859**3))
log("R3: n=5 orphan tower regression: Lambda5(67^3)=%.4f (recorded 1.2429), Lambda5(859^3)=%.4f (recorded 1.3364)" % (L5o1, L5o2))
assert abs(L5o1 - 1.2429) < 1e-3 and abs(L5o2 - 1.3364) < 1e-3
recK2 = (1, 1, 1, 281**2, 37**4, -(5**9))
L6r = tower6(recK2)
Rr = rad_prod(recK2); q6r = math.log(5**9)/math.log(Rr)
log("R3: n=6 regression: 5^9 tuple q6=%.4f (recorded 1.3339), Lambda6=%.4f (recorded 1.4183)" % (q6r, L6r))
assert abs(q6r - 1.3339) < 1e-3 and abs(L6r - 1.4183) < 2e-3
recK1 = (1, 1, 1, 2187, 25**4, -5173597)
assert 3 + 2187**2 + 25**4 == 5173597
q6k1 = math.log(5173597)/math.log(rad_prod(recK1))
log("R3: n=6 regression: k=1 record tuple (2187, 25): q6=%.4f (record 1.4305)" % q6k1)
assert abs(q6k1 - 1.4305) < 1e-3

# ======== R4: n=7 identity family, non-A label census (enumerability, WP-24) ========
print("== R4: n=7 identity family (1,1,1,1,p^2,q^4,-r); tuple-specific (non-A) label census; enumerability inputs ==", flush=True)
frows = []
for a in fam7s:
    R = rad_prod(a)
    q7 = math.log(max(abs(t) for t in a))/math.log(R)
    Ld = min_lam(a, R)
    Lf = tower7(a)
    Ltel = tower7_tel(a)
    assert abs(Lf - Ltel) < 1e-9
    frows.append((a, q7, Ld, Lf))
log("R4: n=7 family: %d PC+ND tuples (1,1,1,1,p^2,q^4,-r), r = 4+p^2+q^4 <= 1e6 (full census); tower+telescoping on %d sampled: exact" % (len(fam7), len(frows)))
qall = []
for a in fam7:
    R = rad_prod(a)
    qall.append(math.log(max(abs(t) for t in a))/math.log(R))
log("R4: family q7 over all %d: in [%.4f, %.4f]; sampled Lambda^7 direct in [%.4f, %.4f]; full-tower margin (Lambda^7-(q7+1)/2) > 0 on %d/%d" % (
    len(fam7), min(qall), max(qall),
    min(Ld for _, _, Ld, _ in frows), max(Ld for _, _, Ld, _ in frows),
    sum(1 for _, q7, Ld, Lf in frows if Lf > (q7+1)/2), len(frows)))
A7 = id_labels(7)
nonA_counts = []
for a in samples7[:42] + [a for a, _, _, _ in frows]:
    extra = labels_of(a) - A7
    nonA_counts.append(len(extra))
log("R4: non-A (tuple-specific) labels per 7-tuple: mean %.2f, max %d, tuples with ZERO non-A labels: %d/%d (vacuum in action: every forced triple is A-type)" % (
    sum(nonA_counts)/len(nonA_counts), max(nonA_counts), sum(1 for c in nonA_counts if c == 0), len(nonA_counts)))
extra_sets = [labels_of(a) - A7 for a in samples7[:20]]
shared = sum(1 for i in range(len(extra_sets)) for j in range(i+1, len(extra_sets)) if extra_sets[i] & extra_sets[j])
log("R4: non-A labels shared across independent random 7-tuples: %d of %d pairs (tuple-specificity: non-identity shapes are sublattice conditions, Lemma 36.3 mechanism)" % (shared, len(extra_sets)*(len(extra_sets)-1)//2))

log("ALL DONE")
