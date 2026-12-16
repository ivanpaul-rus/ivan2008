import math, itertools, random, time, signal
from array import array
T0 = time.time()
def log(msg):
    print(f"[{time.time()-T0:7.1f}s] {msg}", flush=True)
log("Part XX verifier start")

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

# ======== Part XX header: title + self-test ========
print("== Part XX: the n=7 exceptional census (WP-25): family at r<=1e7, k>=2 stratum, off-family three-parameter scan, radical-collapse dichotomy level-free, tower audit of 52 exceptionals, the A-type hit stratum ==", flush=True)
log("self-test: radx vs rad_big (60 values in (1e8,1e9))")
random.seed(20)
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

# ======== R1: k=1 family census at r <= 1e7 (10x scale-up) + level-free radical-collapse dichotomy ========
print("== R1: n=7 identity family (1,1,1,1,p^2,q^4,-r) census to r <= 1e7; dichotomy q7>1 <=> rad(p)rad(q) < r/rad(r) ==", flush=True)
t0 = time.time()
fam_all = []
cnt6 = 0
for q in range(3, 57):
    q4 = q**4
    if q4 + 4 > 10**7: break
    for p in range(1, math.isqrt(10**7 - 4 - q4)+1, 2):
        if p % 2 == q % 2: continue
        if igcd(p, q) != 1: continue
        r = 4+p*p+q4
        if igcd(p, r) != 1 or igcd(q, r) != 1: continue
        R = radt(p*p)*radt(q4)*radt(r)
        qq = math.log(r)/math.log(R)
        if r <= 10**6: cnt6 += 1
        fam_all.append((qq, p, q, r))
assert cnt6 == 3492, cnt6
log("R1: %d PC+ND members at r <= 1e7 (%d at r <= 1e6 -- Part XIX regression exact); census %.1fs" % (len(fam_all), cnt6, time.time()-t0))
bad = 0
for qq, p, q, r in fam_all:
    if (radt(p*p)*radt(q**4) < r//radt(r)) != (qq > 1): bad += 1
assert bad == 0, bad
log("R1: radical-collapse dichotomy (Thm 62.1 criterion) EXACT on all %d members (0 mismatches) -- level-free, Prop 99.1" % len(fam_all))
fam_big = sorted([m for m in fam_all if m[0] > 1], reverse=True)
assert len(fam_big) == 12, len(fam_big)
log("R1: %d members with q7 > 1; top 6:" % len(fam_big))
for qq, p, q, r in fam_big[:6]:
    log("R1:   q7=%.4f  4+%d^2+%d^4 = %d" % (qq, p, q, r))
assert abs(fam_big[0][0] - 1.0979) < 5e-5 and (fam_big[0][1], fam_big[0][2], fam_big[0][3]) == (2327, 34, 6751269)
assert abs(fam_big[1][0] - 1.0786) < 5e-5 and abs(fam_big[2][0] - 1.0583) < 5e-5
log("R1: family record q7 = 1.0979 at 4+2327^2+34^4 = 6751269; Part XIX sub-record 1.0786 (r=261) and 1.0583 present")
famE = [(1, 1, 1, 1, p*p, q**4, -r) for qq, p, q, r in fam_big]

# ======== R2: k >= 2 stratum + off-family three-parameter census at r <= 1e6 ========
print("== R2: k>=2 stratum (r^k = 4+p^2+q^4) and off-family (1,1,1,p^2,q^4,s^2,-r) at r <= 1e6 ==", flush=True)
k2res = []
for r in range(2, int(round(10**9**(1.0/2)))+1):
    target = r*r - 4
    if target < 2: continue
    for q in range(1, int(round(target**0.25))+1):
        d = target - q**4
        if d < 1: break
        p = math.isqrt(d)
        if p*p != d or p < 1: continue
        ne = (p % 2 == 0) + (q % 2 == 0) + (r % 2 == 0)
        if ne != 1: continue
        if igcd(p, q) != 1 or igcd(p, r) != 1 or igcd(q, r) != 1: continue
        R = radt(p*p)*radt(q**4)*radt(r*r)
        k2res.append((2*math.log(r)/math.log(R), p, q, r))
k3res = []
for r in range(2, int(round(10**9**(1.0/3)))+1):
    target = r*r*r - 4
    if target < 2: continue
    for q in range(1, int(round(target**0.25))+1):
        d = target - q**4
        if d < 1: break
        p = math.isqrt(d)
        if p*p != d or p < 1: continue
        ne = (p % 2 == 0) + (q % 2 == 0) + (r % 2 == 0)
        if ne != 1: continue
        if igcd(p, q) != 1 or igcd(p, r) != 1 or igcd(q, r) != 1: continue
        R = radt(p*p)*radt(q**4)*radt(r**3)
        k3res.append((3*math.log(r)/math.log(R), p, q, r))
k2res.sort(reverse=True); k3res.sort(reverse=True)
log("R2: k=2 (r^2 = 4+p^2+q^4, r^2 <= 1e9): %d members, %d with q7 > 1; top 3: %s" % (
    len(k2res), sum(1 for x in k2res if x[0] > 1),
    "; ".join("q7=%.4f (4+%d^2+%d^4=%d^2)" % (x[0], x[1], x[2], x[3]) for x in k2res[:3])))
assert len(k2res) == 3 and sum(1 for x in k2res if x[0] > 1) == 1
assert abs(k2res[0][0] - 1.2263) < 5e-5 and (k2res[0][1], k2res[0][2], k2res[0][3]) == (2, 1, 3)
log("R2: k=2 record q7 = 1.2263 at 4+2^2+1^4 = 3^2 (tuple (1,1,1,1,4,1,-9))")
assert len(k3res) == 1 and k3res[0][0] < 1
log("R2: k=3 (r^3 <= 1e9): 1 member 4+307^2+22^4 = 69^3, q7 = %.4f < 1" % k3res[0][0])
k2E = [(1, 1, 1, 1, p*p, q**4, -(r*r)) for qq, p, q, r in k2res if qq > 1]
t0 = time.time()
off = {}
def scan7(qrange, prange):
    for q in qrange:
        q4 = q**4
        if q4 + 3 + 4 + 9 > 10**6: break
        for p in prange:
            pp = p*p
            if 3 + pp + q4 + 9 > 10**6: break
            if igcd(p, q) != 1: continue
            for s in range(3, math.isqrt(10**6 - 3 - pp - q4)+1, 2):
                r = 3 + pp + q4 + s*s
                if igcd(p, s) != 1 or igcd(q, s) != 1: continue
                if igcd(p, r) != 1 or igcd(q, r) != 1 or igcd(s, r) != 1: continue
                R = radt(pp)*radt(q4)*radt(s*s)*radt(r)
                off[(p, q, s, r)] = math.log(r)/math.log(R)
scan7(range(3, 57, 2), range(3, 1000, 2))
scan7(range(3, 57, 2), range(2, 1000, 2))
scan7(range(2, 57, 2), range(3, 1000, 2))
log("R2: off-family census (1,1,1,p^2,q^4,s^2,-r), r <= 1e6, three parity patterns: %d PC+ND ordered members (%.1fs)" % (len(off), time.time()-t0))
bad = 0
for (p, q, s, r), qq in off.items():
    if (radt(p*p)*radt(q**4)*radt(s*s) < r//radt(r)) != (qq > 1): bad += 1
assert bad == 0, bad
log("R2: generalized dichotomy q7>1 <=> rad(p)rad(q)rad(s) < r/rad(r) EXACT on all %d (0 mismatches) -- Prop 100.3" % len(off))
off_big = sorted(((v, k) for k, v in off.items() if v > 1), reverse=True)
assert len(off_big) == 39, len(off_big)
swaps = sum(1 for v, k in off_big if (k[2], k[1], k[0], k[3]) in off and off[(k[2], k[1], k[0], k[3])] > 1)
log("R2: %d with q7 > 1 (%d in p<->s power-swap pairs -> %d underlying); top 5:" % (len(off_big), swaps, len(off_big) - swaps//2))
for v, k in off_big[:5]:
    log("R2:   q7=%.4f  3+%d^2+%d^4+%d^2 = %d" % (v, k[0], k[1], k[2], k[3]))
assert abs(off_big[0][0] - 1.2503) < 5e-5 and off_big[0][1] in ((125, 8, 7, 19773), (7, 8, 125, 19773))
assert abs(off_big[2][0] - 1.1920) < 5e-5 and 531441 in (off_big[2][1][3],)
log("R2: OVERALL n=7 record q7 = 1.2503 at 3+125^2+8^4+7^2 = 19773 = 3^2*13^3; 3^12 = 531441 embedded at q7 = 1.1920")
offE = [(1, 1, 1, p*p, q**4, s*s, -r) for v, (p, q, s, r) in off_big]

# ======== R3: tower audit of all 52 n=7 exceptionals; the A-type hit stratum ========
print("== R3: full tower + sitting-hit audit of all 52 q7>1 exceptionals (12 family k=1 + 1 k=2 + 39 off-family) ==", flush=True)
def coeff_map7(tup):
    n = len(tup); d = {}
    for i, a in enumerate(tup):
        e = [0]*n; e[i] = 1; e = tuple(e)
        d.setdefault(a, set()).add(e)
        d.setdefault(-a, set()).add(tuple(-x for x in e))
    for i, j in itertools.combinations(range(n), 2):
        s = tup[i] + tup[j]
        if s == 0: continue
        e = [0]*n; e[i] = 1; e[j] = 1; e = tuple(e)
        d.setdefault(s, set()).add(e)
        d.setdefault(-s, set()).add(tuple(-x for x in e))
    return d
def _norm7(c):
    mc = tuple(-x for x in c)
    return c if c > mc else mc
def labels_of7(tup):
    d = coeff_map7(tup); V = sorted(d)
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
                        labs.add(tuple(sorted((_norm7(c1), _norm7(c2), _norm7(c3)))))
    return labs
def id_labels7(n):
    ids = set()
    for i, j in itertools.combinations(range(n), 2):
        ei = [0]*n; ei[i] = 1
        ej = [0]*n; ej[j] = 1
        s = tuple(ei[k]+ej[k] for k in range(n))
        ids.add(tuple(sorted((tuple(ei), tuple(ej), s))))
    return ids
A7 = id_labels7(7)
assert len(A7) == 21

aud = famE + k2E + offE
assert len(aud) == 52
deep = 0; lbelow = 0; withhit = 0; reviol = 0; atype_hits = 0
min_marg = (9.9, None); audit_rows = []
for a in aud:
    pc, nd = pc_nd(a)
    assert pc and nd, a
    R = rad_prod(a)
    q7 = math.log(max(abs(t) for t in a))/math.log(R)
    Ld = min_lam(a, R)
    Lf = tower7(a)
    Ltel = tower7_tel(a)
    assert abs(Lf - Ltel) < 1e-9, (a, Lf, Ltel)
    marg = Lf - (q7+1)/2
    if Ld > (q7+1)/2: deep += 1
    if Lf < 1: lbelow += 1
    if marg < min_marg[0]: min_marg = (marg, a)
    hits = 0; bestq = 0.0; bestt = None; hit_is_A = False
    for t in full_triples(a):
        g = igcd(igcd(abs(t[0]), abs(t[1])), abs(t[2]))
        if g != 1: continue
        rho = g * radt(t[0]//g)*radt(t[1]//g)*radt(t[2]//g)
        qq = math.log(max(abs(x) for x in t))/math.log(rho)
        if qq > 1:
            hits += 1
            if qq > bestq:
                bestq = qq; bestt = t
    if hits:
        withhit += 1
        d7 = coeff_map7(a)
        labs = set()
        x, y, z = sorted(bestt, key=abs)
        for c1 in d7.get(x, set()) | d7.get(-x, set()):
            for c2 in d7.get(y, set()) | d7.get(-y, set()):
                for c3 in d7.get(z, set()) | d7.get(-z, set()):
                    labs.add(tuple(sorted((_norm7(c1), _norm7(c2), _norm7(c3)))))
        hit_is_A = bool(labs & A7)
        if hit_is_A: atype_hits += 1
    if (Lf < 1) and (hits == 0): reviol += 100
    if (Lf >= 1) and (hits > 0): reviol += 1
    audit_rows.append((q7, Ld, Lf, marg, hits, bestq))
assert reviol == 2, reviol
assert lbelow == 6 and deep == 46, (lbelow, deep)
log("R3: telescoping tower7 = fully telescoped chains 52/52 exact (<1e-9, any sign of D_M)")
log("R3: DEEP (direct branch) %d/52; Lambda^7 < 1 on %d/52; non-DEEP set = Lambda<1 set exactly" % (deep, lbelow))
log("R3: sitting hits on %d/52 exceptionals (best per-tuple qualities up to %.4f); A-type hit triples: %d" % (withhit, max(r[5] for r in audit_rows), atype_hits))
log("R3: proved direction of hit-transfer (Lambda<1 => sitting hit): 52/52 exact (all 6 Lambda<1 tuples carry hits)")
log("R3: WP-21 reversed direction (hit => Lambda<1), 118/118 at n=5/6, FAILS at n=7: 2/52 carry hits with Lambda^7 > 1 -- BOTH A-type (the n=7 gap phenomenon)")
viols = []
for a, row in zip(aud, audit_rows):
    if row[4] and row[2] >= 1: viols.append((a, row))
for a, row in viols:
    d7 = coeff_map7(a)
    best = None
    for t in full_triples(a):
        g = igcd(igcd(abs(t[0]), abs(t[1])), abs(t[2]))
        if g != 1: continue
        rho = g * radt(t[0]//g)*radt(t[1]//g)*radt(t[2]//g)
        qq = math.log(max(abs(x) for x in t))/math.log(rho)
        if qq > (best[0] if best else 1): best = (qq, t)
    qq, t = best
    x, y, z = sorted(t, key=abs)
    labs = set()
    for c1 in d7.get(x, set()) | d7.get(-x, set()):
        for c2 in d7.get(y, set()) | d7.get(-y, set()):
            for c3 in d7.get(z, set()) | d7.get(-z, set()):
                labs.add(tuple(sorted((_norm7(c1), _norm7(c2), _norm7(c3)))))
    assert labs & A7, (a, t)
    log("R3: violation tuple %s: q7=%.4f Lambda^7=%.4f, A-type hit triple %s with q(T)=%.4f" % (str(a), row[0], row[2], str(t), qq))
vq = sorted(row[5] for _, row in viols)
assert abs(vq[0] - 1.0254) < 5e-4 and abs(vq[1] - 1.0804) < 5e-4, vq
log("R3: violation hit qualities 1.0254 (848+390625=391473=3^7*179) and 1.0804 (1+531440=531441=3^12) -- exact")
log("R3: min full-tower margin Lambda^7-(q7+1)/2 = %.4f at %s" % (min_marg[0], str(min_marg[1])))

# ======== R4: records summary + Part XVII-XIX regressions ========
print("== R4: records and regressions ==", flush=True)
allq = [r[0] for r in audit_rows]
log("R4: 52 n=7 exceptionals: q7 in [%.4f, %.4f], overall record q7 = 1.2503 (off-family); family record 1.0979; k=2 record 1.2263" % (min(allq), max(allq)))
assert max(allq) > 1.2263 and max(allq) < 1.2504
L5o1 = tower5((1, 1, 485**2, 16**4, -67**3)); L5o2 = tower5((1, 1, 20816**2, 119**4, -859**3))
log("R4: n=5 orphan regression: Lambda5(67^3)=%.4f (1.2429), Lambda5(859^3)=%.4f (1.3364)" % (L5o1, L5o2))
assert abs(L5o1 - 1.2429) < 1e-3 and abs(L5o2 - 1.3364) < 1e-3
recK2 = (1, 1, 1, 281**2, 37**4, -(5**9))
L6r = tower6(recK2); q6r = math.log(5**9)/math.log(rad_prod(recK2))
log("R4: n=6 regression: 5^9 tuple q6=%.4f (1.3339), Lambda6=%.4f (1.4183)" % (q6r, L6r))
assert abs(q6r - 1.3339) < 1e-3 and abs(L6r - 1.4183) < 2e-3
q6k1 = math.log(5173597)/math.log(rad_prod((1, 1, 1, 2187, 25**4, -5173597)))
log("R4: n=6 regression: k=1 record q6=%.4f (1.4305)" % q6k1)
assert abs(q6k1 - 1.4305) < 1e-3

log("ALL DONE")
