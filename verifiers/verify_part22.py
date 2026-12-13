import math, itertools, random, time, signal
from array import array
T0 = time.time()
def log(msg):
    print(f"[{time.time()-T0:7.1f}s] {msg}", flush=True)
log("Part XXII verifier start")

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

SB2 = 3 * 10**7 + 2
log("building SPF sieve to 3e7+2 ...")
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



# ======== Part XXII header: title + self-test ========
print("== Part XXII: WP-27 refinement: the off-family mirror census at r <= 1e7 (10x scale-up), the family at r <= 3e7, the k=2 stratum at r^2 <= 1e10, the extended exceptional set ~E7 with full grade audit, the deep window at scale ==", flush=True)
log("self-test A: rad_s vs rad_big (60 values in (1e8,1e9))")
random.seed(21)
for _ in range(60):
    n = random.randrange(10**8+3, 10**9, 2)
    assert rad_s(n) == rad_big(n), n
log("self-test B: rad_s vs small-sieve rad (60 values in (1e6,2e6))")
for _ in range(60):
    n = random.randrange(10**6+3, 2*10**6, 2)
    assert rad_s(n) == rad(n), n
log("self-tests passed")

# label machinery (verbatim from Part XX R3)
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

def mirror_t(a, t):
    H = max(abs(x) for x in a)
    evs = set(a)
    tl = sorted(t)
    for v in evs:
        if v == -H or v == H: continue
        for T in ((-H, v, H-v), (H, -v, v-H)):
            if sorted(T) == tl: return v
    return None

# ======== R1: off-family mirror census at r <= 1e7: 10x scale-up, integer dichotomy, exceptionals, swap orbits ========
print("== R1: off-family (1,1,1,p^2,q^4,s^2,-r) r <= 1e7: integer dichotomy q7>1 <=> R < r and q(T)>1 <=> rho < r, mirror hits by type/pattern, exceptionals ==", flush=True)
RB = 10**7 + 2
radtab = array('i', [1]) * RB
for n in range(2, RB):
    p = spf[n]; m = n // p
    radtab[n] = radtab[m] if m % p == 0 else radtab[m] * p
log("R1: rad table to 1e7+2 built (DP on SPF)")
t0 = time.time()
n_off = 0; n_off6 = 0; dich_bad = 0; sampled = 0
hit_cnt = {'1': 0, 'p2': 0, 'q4': 0, 's2': 0}
hit_pat = {}
hit_cnt6 = {'1': 0, 'p2': 0, 'q4': 0, 's2': 0}
hit_pat6 = {}
offE = []
offH = []
_smp = [0]
def scan7(qrange, prange, pat):
    global n_off, n_off6, dich_bad, sampled
    rt = radtab; isq = math.isqrt; lg = math.log; gcd = igcd
    for q in qrange:
        q4 = q*q*q*q
        if q4 + 16 > 10**7: break
        base = 3 + q4
        for p in prange:
            pp = p*p
            if base + pp + 9 > 10**7: break
            if gcd(p, q) != 1: continue
            for s in range(3, isq(10**7 - base - pp)+1, 2):
                s2 = s*s
                r = base + pp + s2
                if gcd(p, s) != 1 or gcd(q, s) != 1: continue
                if gcd(p, r) != 1 or gcd(q, r) != 1 or gcd(s, r) != 1: continue
                n_off += 1
                six = r <= 10**6
                if six: n_off6 += 1
                Rr = rt[r]
                R = rt[pp]*rt[q4]*rt[s2]*Rr
                exc = R < r
                if exc:
                    if lg(r)/lg(R) <= 1: dich_bad += 1
                else:
                    _smp[0] += 1
                    if _smp[0] % 97 == 0:
                        sampled += 1
                        if lg(r)/lg(R) > 1: dich_bad += 1
                for tt, tname in ((1, '1'), (pp, 'p2'), (q4, 'q4'), (s2, 's2')):
                    rho = Rr * rt[tt] * rt[r-tt]
                    if rho < r:
                        grade = 'SUB' if rho < R else ('BOUND' if rho == R else 'SUPER')
                        hit_cnt[tname] += 1
                        hit_pat[(pat, tname)] = hit_pat.get((pat, tname), 0) + 1
                        if six:
                            hit_cnt6[tname] += 1
                            hit_pat6[(pat, tname)] = hit_pat6.get((pat, tname), 0) + 1
                        offH.append((lg(r)/lg(rho), p, q, s, r, R, tname, tt, rho, grade))
                if exc:
                    offE.append((p, q, s, r, R, lg(r)/lg(R)))
scan7(range(3, 57, 2), range(3, 3163, 2), 'A')
scan7(range(3, 57, 2), range(2, 3163, 2), 'B')
scan7(range(2, 57, 2), range(3, 3163, 2), 'C')
assert n_off6 == 2817661, n_off6
assert dich_bad == 0 and sampled > 1000, (dich_bad, sampled)
log("R1: %d PC+ND ordered members (%d at r <= 1e6 -- Part XXI regression exact); integer dichotomy exact, float cross-check on all exceptionals/hits + %d sampled members: 0 mismatches (%.1fs)" % (n_off, n_off6, sampled, time.time()-t0))
assert hit_cnt6 == {'1': 145, 'p2': 1, 'q4': 35, 's2': 0}, hit_cnt6
assert hit_pat6 == {('B', '1'): 119, ('B', 'p2'): 1, ('B', 'q4'): 25, ('C', '1'): 26, ('C', 'q4'): 10}, hit_pat6
log("R1: mirror hits by type: t=1: %d, t=p^2: %d, t=q^4: %d, t=s^2: %d (at r <= 1e6: 145/1/35/0 -- Part XXI exact)" % (
    hit_cnt['1'], hit_cnt['p2'], hit_cnt['q4'], hit_cnt['s2']))
log("R1: hits by (pattern, type) at r <= 1e7: %s" % ", ".join("%s/%s: %d" % (k[0], k[1], v) for k, v in sorted(hit_pat.items())))
assert hit_pat.get(('A', 'p2'), 0) == hit_pat.get(('A', 's2'), 0)
assert hit_pat.get(('C', 'p2'), 0) == hit_pat.get(('C', 's2'), 0)
log("R1: pattern-aware power-swap symmetry EXACT at r <= 1e7 (A: p2=%d vs s2=%d; C: p2=%d vs s2=%d)" % (
    hit_pat.get(('A', 'p2'), 0), hit_pat.get(('A', 's2'), 0), hit_pat.get(('C', 'p2'), 0), hit_pat.get(('C', 's2'), 0)))
off_sup = [h for h in offH if h[9] in ('SUPER', 'BOUND')]
sup_m = set((h[1], h[2], h[3], h[4]) for h in off_sup)
exc_m = set((e[0], e[1], e[2], e[3]) for e in offE)
assert sup_m <= exc_m, sup_m - exc_m
log("R1: %d mirror hits on %d members; sub-radical %d, boundary %d, SUPER-radical %d on %d of the %d q7>1 members" % (
    len(offH), len(set((h[1], h[2], h[3], h[4]) for h in offH)),
    sum(1 for h in offH if h[9] == 'SUB'), sum(1 for h in offH if h[9] == 'BOUND'),
    sum(1 for h in offH if h[9] == 'SUPER'), len(sup_m), len(offE)))
for h in sorted(offH, reverse=True)[:8]:
    log("R1:   q(T)=%.4f  %s-type (t=%d)  rho=%d  %s  at 3+%d^2+%d^4+%d^2=%d (R=%d)" % (h[0], h[6], h[7], h[8], h[9], h[1], h[2], h[3], h[4], h[5]))
offE_sorted = sorted(offE, key=lambda e: -e[5])
for e in offE_sorted[:6]:
    log("R1:   q7=%.4f  at 3+%d^2+%d^4+%d^2=%d (R=%d)" % (e[5], e[0], e[1], e[2], e[3], e[4]))
from collections import Counter
orb = Counter((e[1], e[3], tuple(sorted((e[0], e[2])))) for e in offE)
orb6 = Counter((e[1], e[3], tuple(sorted((e[0], e[2])))) for e in offE if e[3] <= 10**6)
assert orb6[(8, 19773, (7, 125))] == 2
log("R1: exceptionals in swap orbits: %d members in %d orbits (at r <= 1e6: %d members in %d orbits -- Part XX: 39/29)" % (
    len(offE), len(orb), sum(orb6.values()), len(orb6)))
exc6 = set((e[0], e[1], e[2], e[3]) for e in offE if e[3] <= 10**6)
assert len(exc6) == 39, len(exc6)
h6 = [h for h in offH if (h[1], h[2], h[3], h[4]) in exc6]
g6 = sum(1 for h in h6 if h[9] == 'SUB'); s6 = sum(1 for h in h6 if h[9] == 'SUPER'); b6 = sum(1 for h in h6 if h[9] == 'BOUND')
assert (g6, b6, s6) == (5, 0, 3) and len(h6) == 8 and len(set((h[1], h[2], h[3], h[4]) for h in h6)) == 7, (g6, b6, s6, len(h6))
log("R1: grade regression on the 39 exceptional members at r <= 1e6: 8 hits on 7 members, SUB 5, BOUND 0, SUPER 3 -- Part XXI exact")
from collections import Counter as _C
rcnt = _C(e[3] for e in offE)
log("R1: exceptionals sharing a height: max %d members on one r (%d distinct heights for 130 members)" % (
    max(rcnt.values()), len(rcnt)))
assert abs(max(e[5] for e in offE if e[3] <= 10**6) - 1.2503) < 5e-5
log("R1: off-family record at r <= 1e6 regression q7 = 1.2503: OK; overall off-family record at r <= 1e7: q7 = %.4f" % offE_sorted[0][5])

# ======== R2: family mirror census at r <= 3e7: silence test at the 3x horizon ========
print("== R2: family (1,1,1,1,p^2,q^4,-r) r <= 3e7: mirror-silence test, dichotomy, exceptionals ==", flush=True)
t0 = time.time()
FB = 3 * 10**7
fam_rows = []
cnt6 = 0; cnt7 = 0; fbad = 0
fam_hits = []
n_fam = 0
for q in range(3, 75):
    q4 = q**4
    if q4 + 4 > FB: break
    for p in range(1, math.isqrt(FB - 4 - q4)+1, 2):
        if p % 2 == q % 2: continue
        if igcd(p, q) != 1: continue
        r = 4+p*p+q4
        if igcd(p, r) != 1 or igcd(q, r) != 1: continue
        n_fam += 1
        rr = rad_s(r)
        R = rad_s(p*p)*rad_s(q4)*rr
        if r <= 10**6: cnt6 += 1
        if r <= 10**7: cnt7 += 1
        exc = R < r
        qq = math.log(r)/math.log(R) if exc else 0.0
        for tt, tname in ((1, '1'), (p*p, 'p2'), (q4, 'q4')):
            g = igcd(igcd(r, tt), r-tt)
            if g != 1: fbad += 1; continue
            rho = rr*rad_s(tt)*rad_s(r-tt)
            if rho < r:
                grade = 'SUB' if rho < R else ('BOUND' if rho == R else 'SUPER')
                fam_hits.append((math.log(r)/math.log(rho), p, q, r, R, tname, tt, rho, grade))
            elif math.log(r)/math.log(rho) > 1: fbad += 1
        if exc:
            fam_rows.append((qq, p, q, r, R))
assert cnt6 == 3492 and cnt7 == 20653, (cnt6, cnt7)
assert fbad == 0, fbad
log("R2: %d PC+ND members at r <= 3e7 (20653 at r <= 1e7, 3492 at r <= 1e6 -- Part XX exact); g == 1 on all mirror triples; float/integer dichotomy consistent (%.1fs)" % (
    n_fam, time.time()-t0))
log("R2: mirror hits at r <= 3e7: %d (sub-radical %d, boundary %d, SUPER-radical %d)" % (
    len(fam_hits), sum(1 for h in fam_hits if h[8] == 'SUB'),
    sum(1 for h in fam_hits if h[8] == 'BOUND'), sum(1 for h in fam_hits if h[8] == 'SUPER')))
for h in sorted(fam_hits, reverse=True)[:5]:
    log("R2:   q(T)=%.4f  %s-type (t=%d)  rho=%d  %s  at 4+%d^2+%d^4=%d (R=%d)" % (h[0], h[5], h[6], h[7], h[8], h[1], h[2], h[3], h[4]))
fam_q1_at7 = [row for row in fam_rows if row[3] <= 10**7]
assert abs(max(row[0] for row in fam_q1_at7) - 1.0979) < 5e-5
fam_top = max(fam_rows)
log("R2: family record at r <= 1e7 regression q7 = 1.0979: OK")
log("R2: family exceptionals: %d at r <= 3e7 (%d at r <= 1e7 -- Part XX: 12); top q7 = %.4f at 4+%d^2+%d^4=%d (R=%d)" % (
    len(fam_rows), len(fam_q1_at7), fam_top[0], fam_top[1], fam_top[2], fam_top[3], fam_top[4]))

# ======== R3: the k=2 stratum at r^2 <= 1e10 ========
print("== R3: k=2 stratum (1,1,1,1,p^2,q^4,-r^2) with r^2 <= 1e10: full solve, qualities, exceptionals ==", flush=True)
t0 = time.time()
K2B = 10**10
k2res = []
for q in range(1, int(round((K2B - 4)**(0.25)))+1):
    q4 = q**4
    for r in range(q*q + 1, math.isqrt(K2B)+1):
        d = r*r - q4 - 4
        if d < 1: continue
        p = math.isqrt(d)
        if p*p != d or p < 1: continue
        ne = (p % 2 == 0) + (q % 2 == 0) + (r % 2 == 0)
        if ne != 1: continue
        if igcd(p, q) != 1 or igcd(p, r) != 1 or igcd(q, r) != 1: continue
        R = rad_s(p*p)*rad_s(q4)*rad_s(r*r)
        k2res.append((2*math.log(r)/math.log(R), p, q, r))
k2res.sort(reverse=True)
log("R3: %d k=2 members at r^2 <= 1e10 (%.1fs); top: %s" % (len(k2res), time.time()-t0,
    "; ".join("q7=%.4f at 4+%d^2+%d^4=%d^2" % (t[0], t[1], t[2], t[3]) for t in k2res[:6])))
assert any(abs(t[0] - 1.2263) < 5e-5 and (t[1], t[2], t[3]) == (2, 1, 3) for t in k2res)
assert any((t[1], t[2], t[3]) == (86, 7, 99) for t in k2res)
assert any((t[1], t[2], t[3]) == (238, 11, 267) for t in k2res)
log("R3: Part XX k=2 regressions exact: (2,1,3) q7=1.2263 record, (86,7,99), (238,11,267)")
k2E = [(1, 1, 1, 1, p*p, q**4, -(r*r)) for qq, p, q, r in k2res if qq > 1]
assert len(k2E) == 3, len(k2E)
for t in k2E:
    log("R3: k=2 exceptional: %s (q7=%.4f)" % (str(t), 2*math.log(-t[6])/math.log(rad_prod(t))))
log("R3: k=2 exceptionals (q7 > 1): %d" % len(k2E))

# ======== R4: the extended exceptional set ~E7: full tower + hit-grade audit, gap window, deep window ========
print("== R4: ~E7 = family(3e7) + k2(1e10) + off-family(1e7): PC+ND, telescoping 1e-9, DEEP, sitting hits graded, A-type certified, gap and deep windows ==", flush=True)
famE = [(1, 1, 1, 1, p*p, q**4, -r) for qq, p, q, r, R in fam_rows if qq > 1]
offE7 = [(1, 1, 1, p*p, q**4, s*s, -r) for p, q, s, r, R, qq in offE]
aud = famE + k2E + offE7
log("R4: |~E7| = %d = %d family + %d k=2 + %d off-family" % (len(aud), len(famE), len(k2E), len(offE7)))
t0 = time.time()
lbelow = deep = withhit = reviol = 0
sup_hit_cnt = 0; sup_tuples = 0; nonA_hits = 0; nonmirror_A = 0; bound_tuples = 0
bound_hit_cnt = 0; sub_hit_cnt = 0
win_viol = 0; deepwin_hits = 0; gap_attain = 0; gap_tot = 0
bestq_all = 0.0; bestq_row = None
gap_rows = []; sup_nondeep = []; rows_all = []
for a in aud:
    pc, nd = pc_nd(a)
    assert pc and nd, a
    H = max(abs(t) for t in a)
    R = rad_prod(a)
    q7 = math.log(H)/math.log(R)
    Ld = min_lam(a, R)
    Lf = tower7(a)
    Ltel = tower7_tel(a)
    assert abs(Lf - Ltel) < 1e-9, (a, Lf, Ltel)
    isdeep = Ld > (q7+1)/2
    if isdeep: deep += 1
    if Lf < 1: lbelow += 1
    rows_all.append((a, q7, Ld, Lf, isdeep))
    d7 = coeff_map7(a)
    hits = []
    for t in full_triples(a):
        g = igcd(igcd(abs(t[0]), abs(t[1])), abs(t[2]))
        if g != 1: continue
        rho = rad_s(t[0]) * rad_s(t[1]) * rad_s(t[2])
        qq = math.log(H)/math.log(rho)
        if qq > 1:
            x, y, z = sorted(t, key=abs)
            labs = set()
            for c1 in d7.get(x, set()) | d7.get(-x, set()):
                for c2 in d7.get(y, set()) | d7.get(-y, set()):
                    for c3 in d7.get(z, set()) | d7.get(-z, set()):
                        labs.add(tuple(sorted((_norm7(c1), _norm7(c2), _norm7(c3)))))
            atype = bool(labs & A7)
            mv = mirror_t(a, t)
            if atype and mv is None: nonmirror_A += 1
            if mv is not None:
                assert atype, (a, t)
                assert rad_s(H)*rad_s(mv)*rad_s(H-mv) == rho, (a, t)
            grade = 'SUB' if rho < R else ('BOUND' if rho == R else 'SUPER')
            if grade == 'SUB': sub_hit_cnt += 1
            elif grade == 'BOUND': bound_hit_cnt += 1
            else: sup_hit_cnt += 1
            if grade == 'SUPER':
                if isdeep:
                    if rho*rho > H*R: deepwin_hits += 1
                    else: win_viol += 1
                else:
                    sup_nondeep.append((a, t, rho, R, H))
            hits.append((qq, rho, t, atype, mv, grade))
    if hits:
        withhit += 1
        if Lf >= 1:
            reviol += 1
            gap_tot += 1
            bh = max(hits)
            lam_bh = math.log(bh[1])/math.log(R)
            if abs(Lf - lam_bh) < 1e-9: gap_attain += 1
            gap_rows.append((a, q7, Ld, Lf, bh))
        if any(h[5] == 'SUPER' for h in hits): sup_tuples += 1
        if any(h[5] == 'BOUND' for h in hits): bound_tuples += 1
        if any(not h[3] for h in hits): nonA_hits += sum(1 for h in hits if not h[3])
        bh = max(hits)
        if bh[0] > bestq_all:
            bestq_all = bh[0]; bestq_row = (a, q7, Lf, bh)
log("R4: %d tuples audited (%.1fs): DEEP %d, Lambda^7<1 %d, hit-carrying %d; tower telescoping exact on all (<1e-9)" % (
    len(aud), time.time()-t0, deep, lbelow, withhit))
sub1_rows = [r for r in rows_all if r[3] < 1]
nd_rows = [r for r in rows_all if not r[4]]
nd_in_sub1 = sum(1 for nd in nd_rows if any(nd[0] == s[0] for s in sub1_rows))
log("R4: Lambda^7<1 tuples: %d; non-DEEP tuples: %d; non-DEEP contained in Lambda^7<1 set: %d/%d; DEEP with Lambda^7<1 (merge-rescued): %d" % (
    len(sub1_rows), len(nd_rows), nd_in_sub1, len(nd_rows), len(sub1_rows) - nd_in_sub1))
for r in sub1_rows:
    log("R4:   Lambda^7<1: %s q7=%.4f Lambda_d=%.4f Lambda^7=%.6f %s" % (
        str(r[0]), r[1], r[2], r[3], "DEEP(merge-rescued)" if r[4] else "non-DEEP"))
for r in nd_rows:
    if r[3] >= 1:
        log("R4:   non-DEEP with Lambda^7 >= 1: %s q7=%.4f Lambda_d=%.4f Lambda^7=%.4f" % (str(r[0]), r[1], r[2], r[3]))
log("R4: A-certified non-mirror hits: %d; non-A hits: %d" % (nonmirror_A, nonA_hits))
log("R4: hit grades: SUB %d, BOUND %d (on %d tuples), SUPER %d (on %d tuples); SUPER on non-DEEP tuples: %d" % (
    sub_hit_cnt, bound_hit_cnt, bound_tuples, sup_hit_cnt, sup_tuples, len(sup_nondeep)))
assert nonA_hits == 0 and nonmirror_A == 0, (nonA_hits, nonmirror_A)
assert win_viol == 0, win_viol
log("R4: deep window VERIFIED on every super-radical hit of every DEEP tuple: %d/%d hits with rho > sqrt(HR), 0 violations (Cor 104.5 at scale)" % (deepwin_hits, deepwin_hits))
log("R4: gap tuples (hits with Lambda^7 >= 1): %d; tower attained AT best mirror hit on %d/%d" % (gap_tot, gap_attain, gap_tot))
for a, q7, Ld, Lf, bh in gap_rows[:12]:
    log("R4:   GAP %s: q7=%.4f Lambda^7=%.6f; best hit %s rho=%d q(T)=%.4f (%s, mirror t=%s)" % (
        str(a), q7, Lf, str(bh[2]), bh[1], bh[0], bh[5], str(bh[4])))
for a, t, rho, R, H in sup_nondeep[:6]:
    log("R4:   SUPER on non-DEEP tuple %s: hit %s rho=%d R=%d H=%d" % (str(a), str(t), rho, R, H))
log("R4: best per-tuple hit quality on ~E7 = %.4f at %s (Lambda^7=%.4f, grade %s)" % (
    bestq_all, str(bestq_row[0]), bestq_row[2], bestq_row[3][5]))

# ======== R4b: sub-1 tower branches on ~E7: the attaining triple, its gcd, sitting-vs-collapse depth, height test ========
print("== R4b: sub-1 tower branches (Lambda^7 < 1): the attaining triple, its gcd, sitting-vs-collapse classification, and the height test H > g*rho' ==", flush=True)
def tel_track(v, k, logR0, d0):
    H = max(abs(t) for t in v)
    R0 = math.exp(logR0)
    ts = full_triples(v)
    best = (min(lam(t, R0, _cache) for t in ts), min(ts, key=lambda t: lam(t, R0, _cache)), d0) if ts else (math.inf, None, d0)
    if k == 4:
        for t3 in merges_of(v, need_pc=False):
            if max(abs(t) for t in t3) < H: continue
            val = math.log(rho3plus(t3))/logR0
            if val < best[0]: best = (val, t3, d0+1)
    else:
        for w in merges_of(v, need_pc=True):
            if max(abs(t) for t in w) < H: continue
            val, tr, dd = tel_track(w, k-1, logR0, d0+1)
            if val < best[0]: best = (val, tr, dd)
    return best
nsub1 = 0; nsit = 0; ncoll = 0
for a, q7, Ld, Lf, isdeep in rows_all:
    if Lf >= 1: continue
    nsub1 += 1
    H = max(abs(t) for t in a); R = rad_prod(a)
    val, tr, dd = tel_track(a, 7, math.log(R), 0)
    assert abs(val - Lf) < 1e-9, (a, val, Lf)
    g = igcd(igcd(abs(tr[0]), abs(tr[1])), abs(tr[2]))
    rho = g * rad_s(abs(tr[0])//g) * rad_s(abs(tr[1])//g) * rad_s(abs(tr[2])//g)
    sitting = tr in full_triples(a)
    if not isdeep:
        assert sitting, (a, tr)
        assert sorted((abs(tr[0]), abs(tr[1]), abs(tr[2]))) == [1, H-1, H], (a, tr)
        nsit += 1
    else:
        assert not sitting, (a, tr)
        ncoll += 1
    assert g == 1, (a, tr, g)
    assert H > g*rho, (a, tr, g, rho, H)
    log("R4b: %s: Lambda^7=%.6f attained at %s triple %s: g=%d, rho'=%d, R=%d, H=%d; lambda=%.6f < 1; H > rho': %s (genuine hit); q(T)=%.4f" % (
        str(a), Lf, "SITTING" if sitting else "COLLAPSE(depth-%d merge)" % dd, str(tr), g, rho, R, H,
        math.log(rho)/math.log(R), "PASS" if H > g*rho else "FAIL", math.log(H)/math.log(rho)))
for a, q7, Ld, Lf, isdeep in rows_all:
    if isdeep and Lf < 1:
        assert sorted((abs(t) for t in tel_track(a, 7, math.log(rad_prod(a)), 0)[1])) == [3, 1195058, 1195061], a
a0 = (1, 1, 1, 4096, 1185921, 5041, -1195061)
assert 3 not in value_set(a0) and -3 not in value_set(a0)
assert not pc_nd((2, 1, 4096, 1185921, 5041, -1195061))[0] and igcd(2, 4096) == 2
w9137 = (9137, 1, 1, 1185921, -1195061)
assert pc_nd(w9137)[0] and any(sorted(t) == [-1195061, 3, 1195058] for t in full_triples(w9137))
assert pc_nd((1195058, 1, 1, -1195061))[0] and -3 in value_set((1195058, 1, 1, -1195061)) and 1195058 - 1195061 == -3
log("R4b: ALL %d sub-1 tower branches on ~E7 realized by genuine g=1 abc hits: %d SITTING (non-DEEP, mirror form (-H,1,H-1)) + %d COLLAPSE (DEEP merge-rescued: 3 + 2*773^2 = 7^2*29^3, rho'=941514 < R=951258); the collapse value 3 = 1+1+1 is a three-entry sum, absent from the sitting closure V_1 (the {1,1}->2 merge is PC-blocked at level 7: gcd(2,4096)=2, asserted) and delivered one level down by the PC chain {4096,5041}->9137, {1185921,9137}->1195058 with pairwise 1195058-1195061 = -3 (asserted) -- the tower form of Prop 102.3 is repaired at collapse depth (Ledger (z)), not falsified" % (nsub1, nsit, ncoll))

# ======== R5: records and regressions ========
print("== R5: records and regressions ==", flush=True)
allq = [math.log(max(abs(t) for t in a))/math.log(rad_prod(a)) for a in aud]
log("R5: ~E7 q7 in [%.4f, %.4f]; off-family record %.4f; family record %.4f; k=2 record %.4f" % (
    min(allq), max(allq), max(e[5] for e in offE), max(row[0] for row in fam_rows), max(t[0] for t in k2res)))
off_top = sorted(offH, reverse=True)[0]
sup_top = sorted([h for h in offH if h[9] == 'SUPER'], reverse=True)[0] if any(h[9] == 'SUPER' for h in offH) else None
log("R5: mirror records: family %s; off-family q(T)=%.4f (%s-type at 3+%d^2+%d^4+%d^2=%d, %s)" % (
    "SILENT at r <= 3e7 (0 hits)" if not fam_hits else "q(T)=%.4f" % max(h[0] for h in fam_hits),
    off_top[0], off_top[6], off_top[1], off_top[2], off_top[3], off_top[4], off_top[9]))
if sup_top is not None:
    log("R5: best SUPER-radical mirror hit: q(T)=%.4f (rho=%d, t=%d) at 3+%d^2+%d^4+%d^2=%d (R=%d) -- vs sub-radical record 1.2353" % (
        sup_top[0], sup_top[8], sup_top[7], sup_top[1], sup_top[2], sup_top[3], sup_top[4], sup_top[5]))
assert any(abs(h[0] - 1.2353) < 5e-5 for h in offH if h[4] <= 10**6)
log("R5: Part XXI mirror record regression q(T) = 1.2353 at 3+2^2+5^4+77^2 = 6561: OK")
L5o1 = tower5((1, 1, 485**2, 16**4, -67**3)); L5o2 = tower5((1, 1, 20816**2, 119**4, -859**3))
log("R5: n=5 orphan regression: Lambda5(67^3)=%.4f (1.2429), Lambda5(859^3)=%.4f (1.3364)" % (L5o1, L5o2))
assert abs(L5o1 - 1.2429) < 1e-3 and abs(L5o2 - 1.3364) < 1e-3
recK2 = (1, 1, 1, 281**2, 37**4, -(5**9))
L6r = tower6(recK2); q6r = math.log(5**9)/math.log(rad_prod(recK2))
log("R5: n=6 regression: 5^9 tuple q6=%.4f (1.3339), Lambda6=%.4f (1.4183)" % (q6r, L6r))
assert abs(q6r - 1.3339) < 1e-3 and abs(L6r - 1.4183) < 2e-3
q6k1 = math.log(5173597)/math.log(rad_prod((1, 1, 1, 2187, 25**4, -5173597)))
log("R5: n=6 regression: k=1 record q6=%.4f (1.4305)" % q6k1)
assert abs(q6k1 - 1.4305) < 1e-3

log("ALL DONE")
