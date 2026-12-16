import math, itertools, random, time, signal
from array import array
T0 = time.time()
def log(msg):
    print(f"[{time.time()-T0:7.1f}s] {msg}", flush=True)
log("Part XXV verifier start")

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

SB2 = 10**8 + 2
log("building SPF sieve to 1e8+2 ...")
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


# ======== Part XXV header: title + self-test ========
print("== Part XXV: WP-30: the next horizon push (off-family r <= 1e8, family r <= 1e9, k=2 r^2 <= 1e13), DARK-tuple structure theory, the pattern-A g-structure census, the g-block hunt at depth 3 ==", flush=True)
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

# ======== R1: off-family mirror census at r <= 1e8: the 2x horizon push ========
print("== R1: off-family (1,1,1,p^2,q^4,s^2,-r) r <= 1e8: integer dichotomy, mirror hits by type/pattern, exceptionals, coincidence census ==", flush=True)
OFFB = 10**8
RB = OFFB + 2
radtab = array('i', [1]) * RB
for n in range(2, RB):
    p = spf[n]; m = n // p
    radtab[n] = radtab[m] if m % p == 0 else radtab[m] * p
log("R1: rad table to 1e8+2 built (DP on SPF)")
t0 = time.time()
n_off = 0; n_off6 = 0; n_off7 = 0; n_off20 = 0; n_off50 = 0; dich_bad = 0; sampled = 0
hit_cnt = {'1': 0, 'p2': 0, 'q4': 0, 's2': 0}
hit_pat = {}
hit_cnt20 = {'1': 0, 'p2': 0, 'q4': 0, 's2': 0}
hit_pat20 = {}
hit_cnt50 = {'1': 0, 'p2': 0, 'q4': 0, 's2': 0}
hit_pat50 = {}
hit_cnt7 = {'1': 0, 'p2': 0, 'q4': 0, 's2': 0}
hit_pat7 = {}
hit_cnt6 = {'1': 0, 'p2': 0, 'q4': 0, 's2': 0}
hit_pat6 = {}
offE = []
offH = []
_smp = [0]
def scan7(qrange, prange, pat):
    global n_off, n_off6, n_off7, n_off20, n_off50, dich_bad, sampled
    rt = radtab; isq = math.isqrt; lg = math.log; gcd = igcd
    for q in qrange:
        q4 = q*q*q*q
        if q4 + 16 > OFFB: break
        base = 3 + q4
        for p in prange:
            pp = p*p
            if base + pp + 9 > OFFB: break
            if gcd(p, q) != 1: continue
            for s in range(3, isq(OFFB - base - pp)+1, 2):
                s2 = s*s
                r = base + pp + s2
                if gcd(p, s) != 1 or gcd(q, s) != 1: continue
                if gcd(p, r) != 1 or gcd(q, r) != 1 or gcd(s, r) != 1: continue
                n_off += 1
                six = r <= 10**6
                seven = r <= 10**7
                twenty = r <= 2 * 10**7
                fifty = r <= 5 * 10**7
                if six: n_off6 += 1
                if seven: n_off7 += 1
                if twenty: n_off20 += 1
                if fifty: n_off50 += 1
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
                        if twenty:
                            hit_cnt20[tname] += 1
                            hit_pat20[(pat, tname)] = hit_pat20.get((pat, tname), 0) + 1
                        if fifty:
                            hit_cnt50[tname] += 1
                            hit_pat50[(pat, tname)] = hit_pat50.get((pat, tname), 0) + 1
                        if seven:
                            hit_cnt7[tname] += 1
                            hit_pat7[(pat, tname)] = hit_pat7.get((pat, tname), 0) + 1
                        if six:
                            hit_cnt6[tname] += 1
                            hit_pat6[(pat, tname)] = hit_pat6.get((pat, tname), 0) + 1
                        offH.append((lg(r)/lg(rho), p, q, s, r, R, tname, tt, rho, grade))
                if exc:
                    offE.append((p, q, s, r, R, lg(r)/lg(R)))
scan7(range(3, 99, 2), range(3, math.isqrt(OFFB)+2, 2), 'A')
scan7(range(3, 99, 2), range(2, math.isqrt(OFFB)+2, 2), 'B')
scan7(range(2, 99, 2), range(3, math.isqrt(OFFB)+2, 2), 'C')
assert n_off6 == 2817661, n_off6
assert n_off7 == 52101019, n_off7
assert n_off20 == 124563019, n_off20
assert n_off50 == 395379683, n_off50
assert n_off == 943467414, n_off
assert dich_bad == 0 and sampled > 1000, (dich_bad, sampled)
log("R1: %d PC+ND ordered members (%d at r <= 1e6, %d at r <= 1e7, %d at r <= 2e7, %d at r <= 5e7 -- Parts XXII/XXIII/XXIV regression exact); integer dichotomy exact, float cross-check on all exceptionals/hits + %d sampled members: 0 mismatches (%.1fs)" % (n_off, n_off6, n_off7, n_off20, n_off50, sampled, time.time()-t0))
assert hit_cnt6 == {'1': 145, 'p2': 1, 'q4': 35, 's2': 0}, hit_cnt6
assert hit_pat6 == {('B', '1'): 119, ('B', 'p2'): 1, ('B', 'q4'): 25, ('C', '1'): 26, ('C', 'q4'): 10}, hit_pat6
assert hit_cnt7 == {'1': 412, 'p2': 10, 'q4': 69, 's2': 1}, hit_cnt7
assert hit_pat7 == {('A', '1'): 16, ('A', 'p2'): 1, ('A', 's2'): 1, ('B', '1'): 350, ('B', 'p2'): 9, ('B', 'q4'): 49, ('C', '1'): 46, ('C', 'q4'): 20}, hit_pat7
assert hit_cnt20 == {'1': 574, 'p2': 11, 'q4': 83, 's2': 1}, hit_cnt20
assert hit_pat20 == {('A', '1'): 16, ('A', 'p2'): 1, ('A', 'q4'): 4, ('A', 's2'): 1, ('B', '1'): 494, ('B', 'p2'): 10, ('B', 'q4'): 57, ('C', '1'): 64, ('C', 'q4'): 22}, hit_pat20
log("R1: mirror hits by type: t=1: %d, t=p^2: %d, t=q^4: %d, t=s^2: %d (at r <= 5e7: 938/13/118/2 -- Part XXIV exact)" % (
    hit_cnt['1'], hit_cnt['p2'], hit_cnt['q4'], hit_cnt['s2']))
log("R1: hits by (pattern, type) at r <= 1e8: %s" % ", ".join("%s/%s: %d" % (k[0], k[1], v) for k, v in sorted(hit_pat.items())))
assert hit_cnt == {'1': 1214, 'p2': 14, 'q4': 155, 's2': 4}, hit_cnt
assert hit_pat == {('A', '1'): 80, ('A', 'p2'): 2, ('A', 'q4'): 10, ('A', 's2'): 2, ('B', '1'): 902, ('B', 'p2'): 12, ('B', 'q4'): 117, ('B', 's2'): 2, ('C', '1'): 232, ('C', 'q4'): 28}, hit_pat
assert hit_cnt50 == {'1': 938, 'p2': 13, 'q4': 118, 's2': 2}, hit_cnt50
assert hit_pat50 == {('A', '1'): 80, ('A', 'p2'): 2, ('A', 'q4'): 6, ('A', 's2'): 2, ('B', '1'): 706, ('B', 'p2'): 11, ('B', 'q4'): 88, ('C', '1'): 152, ('C', 'q4'): 24}, hit_pat50
log("R1: hits by (pattern, type) at r <= 5e7: %s" % ", ".join("%s/%s: %d" % (k[0], k[1], v) for k, v in sorted(hit_pat50.items())))
assert hit_pat.get(('A', 'p2'), 0) == hit_pat.get(('A', 's2'), 0)
assert hit_pat.get(('C', 'p2'), 0) == hit_pat.get(('C', 's2'), 0)
log("R1: pattern-aware power-swap symmetry EXACT at r <= 1e8 (A: p2=%d vs s2=%d; C: p2=%d vs s2=%d)" % (
    hit_pat.get(('A', 'p2'), 0), hit_pat.get(('A', 's2'), 0), hit_pat.get(('C', 'p2'), 0), hit_pat.get(('C', 's2'), 0)))
off_sup = [h for h in offH if h[9] in ('SUPER', 'BOUND')]
sup_m = set((h[1], h[2], h[3], h[4]) for h in off_sup)
exc_m = set((e[0], e[1], e[2], e[3]) for e in offE)
assert sup_m <= exc_m, sup_m - exc_m
log("R1: %d mirror hits on %d members; sub-radical %d, boundary %d, SUPER-radical %d on %d of the %d q7>1 members" % (
    len(offH), len(set((h[1], h[2], h[3], h[4]) for h in offH)),
    sum(1 for h in offH if h[9] == 'SUB'), sum(1 for h in offH if h[9] == 'BOUND'),
    sum(1 for h in offH if h[9] == 'SUPER'), len(sup_m), len(offE)))
assert len(offH) == 1387 and len(set((h[1], h[2], h[3], h[4]) for h in offH)) == 1372, len(offH)
_h96 = [h for h in offH if h[4] == 96059601]
assert len(_h96) == 15 and all(h[6] == '1' and abs(h[0] - 1.3439) < 5e-5 and h[8] == 870870 and h[9] == 'SUB' for h in _h96), _h96
log("R1: NEW sub-record mirror hit q(T) = 1.3439 (t=1, rho=870870, SUB) at ALL 15 ordered members of 96059601 = 99^4 = 3^8*11^4 -- the first 15-fold additive-coincidence height (Part XXIII census: max multiplicity was 4 at 21141)")
for h in sorted(offH, reverse=True)[:8]:
    log("R1:   q(T)=%.4f  %s-type (t=%d)  rho=%d  %s  at 3+%d^2+%d^4+%d^2=%d (R=%d)" % (h[0], h[6], h[7], h[8], h[9], h[1], h[2], h[3], h[4], h[5]))
offE_sorted = sorted(offE, key=lambda e: -e[5])
for e in offE_sorted[:8]:
    log("R1:   q7=%.4f  at 3+%d^2+%d^4+%d^2=%d (R=%d)" % (e[5], e[0], e[1], e[2], e[3], e[4]))
from collections import Counter
orb = Counter((e[1], e[3], tuple(sorted((e[0], e[2])))) for e in offE)
orb20 = Counter((e[1], e[3], tuple(sorted((e[0], e[2])))) for e in offE if e[3] <= 2*10**7)
assert orb20[(8, 19773, (7, 125))] == 2
orb50 = Counter((e[1], e[3], tuple(sorted((e[0], e[2])))) for e in offE if e[3] <= 5*10**7)
assert (sum(orb50.values()), len(orb50)) == (270, 196), (sum(orb50.values()), len(orb50))
assert (len(offE), len(orb)) == (336, 246), (len(offE), len(orb))
log("R1: exceptionals in swap orbits: %d members in %d orbits (at r <= 5e7: %d members in %d orbits -- Part XXIV: 270/196)" % (
    len(offE), len(orb), sum(orb50.values()), len(orb50)))
exc20 = set((e[0], e[1], e[2], e[3]) for e in offE if e[3] <= 2*10**7)
assert len(exc20) == 169, len(exc20)
h20 = [h for h in offH if h[4] <= 2*10**7]
log("R1: hits at r <= 2e7 regression: %d hits on %d members -- Part XXIII: 669 on 660" % (len(h20), len(set((h[1], h[2], h[3], h[4]) for h in h20))))
_h50 = [h for h in offH if h[4] <= 5*10**7]
assert len(_h50) == 1071 and len(set((h[1], h[2], h[3], h[4]) for h in _h50)) == 1056, len(_h50)
assert len(h20) == 669 and len(set((h[1], h[2], h[3], h[4]) for h in h20)) == 660, (len(h20), len(set((h[1], h[2], h[3], h[4]) for h in h20)))
h7 = [h for h in offH if h[4] <= 10**7]
g7c = sum(1 for h in h7 if h[9] == 'SUB'); s7c = sum(1 for h in h7 if h[9] == 'SUPER'); b7c = sum(1 for h in h7 if h[9] == 'BOUND')
assert (g7c, b7c, s7c) == (487, 0, 5) and len(h7) == 492 and len(set((h[1], h[2], h[3], h[4]) for h in h7)) == 483, (g7c, b7c, s7c, len(h7))
log("R1: grade regression at r <= 1e7: 492 hits on 483 members, SUB 487, BOUND 0, SUPER 5 on 4 members -- Part XXII exact")
assert abs(max(e[5] for e in offE if e[3] <= 10**7) - 1.3004) < 5e-5
assert abs(offE_sorted[0][5] - 1.4334) < 5e-5 and offE_sorted[0][3] == 47474973, offE_sorted[0]
assert abs(max(e[5] for e in offE if e[3] <= 5*10**7) - 1.4334) < 5e-5
_hm = [h for h in offH if h[4] == 43046721]
assert len(_hm) == 13 and sum(1 for h in _hm if h[6] == 'q4' and abs(h[0] - 1.3418) < 5e-5) == 2 and sum(1 for h in _hm if h[6] == '1' and abs(h[0] - 1.1556) < 5e-5) == 11, _hm
log("R1: off-family record at r <= 5e7 regression q7 = 1.4334: OK; overall off-family record at r <= 1e8: q7 = %.4f" % offE_sorted[0][5])
rcnt = Counter(e[3] for e in offE)
rcnt20 = Counter(e[3] for e in offE if e[3] <= 2*10**7)
rcnt50 = Counter(e[3] for e in offE if e[3] <= 5*10**7)
multi = {r: c for r, c in rcnt.items() if c >= 2}
rot_m = 0; add_m = 0
for r, c in multi.items():
    ms = [e for e in offE if e[3] == r]
    sigs = set(tuple(sorted((e[0]*e[0], e[1]**4, e[2]*e[2]))) for e in ms)
    if len(sigs) == 1: rot_m += 1
    else: add_m += 1
multi20 = {r: c for r, c in rcnt20.items() if c >= 2}
multi50 = {r: c for r, c in rcnt50.items() if c >= 2}
assert (len(multi50), sum(multi50.values())) == (73, 217), (len(multi50), sum(multi50.values()))
assert (len(multi), sum(multi.values()), rot_m, add_m) == (91, 264, 74, 17), (len(multi), sum(multi.values()), rot_m, add_m)
log("R1: exceptional heights carried by >=2 members: %d heights (%d members) at r <= 1e8 -- rotations %d, additive coincidences %d (at r <= 5e7: %d heights, %d members -- Part XXIV: 73/217)" % (
    len(multi), sum(multi.values()), rot_m, add_m, len(multi50), sum(multi50.values())))
assert (len(multi20), sum(multi20.values())) == (51, 133), (len(multi20), sum(multi20.values()))
assert (len(multi50), sum(multi50.values())) == (73, 217), (len(multi50), sum(multi50.values()))
for r in sorted(multi)[:8]:
    ms = [e for e in offE if e[3] == r]
    log("R1:   r=%d: %d members: %s" % (r, len(ms), "; ".join("3+%d^2+%d^4+%d^2 (R=%d)" % (e[0], e[1], e[2], e[4]) for e in ms)))

# ======== R2: family mirror census at r <= 1e9: the silence endpoint ========
print("== R2: family (1,1,1,1,p^2,q^4,-r) r <= 1e9: mirror-silence test, dichotomy, exceptionals ==", flush=True)
t0 = time.time()
FB = 10**9
fam_rows = []
cnt6 = 0; cnt7 = 0; cnt3 = 0; cnt8 = 0; cnt9 = 0; cnt3e8 = 0; fbad = 0
fam_hits = []
fam_hits8 = []
fam_hits9 = []
n_fam = 0
for q in range(3, 180):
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
        if r <= 3*10**7: cnt3 += 1
        if r <= 10**8: cnt8 += 1
        if r <= 10**9: cnt9 += 1
        if r <= 3*10**8: cnt3e8 += 1
        exc = R < r
        qq = math.log(r)/math.log(R) if exc else 0.0
        for tt, tname in ((1, '1'), (p*p, 'p2'), (q4, 'q4')):
            g = igcd(igcd(r, tt), r-tt)
            if g != 1: fbad += 1; continue
            rho = rr*rad_s(tt)*rad_s(r-tt)
            if rho < r:
                grade = 'SUB' if rho < R else ('BOUND' if rho == R else 'SUPER')
                rec = (math.log(r)/math.log(rho), p, q, r, R, tname, tt, rho, grade)
                fam_hits.append(rec)
                if r <= 10**8: fam_hits8.append(rec)
                if r <= 3*10**8: fam_hits9.append(rec)
            elif math.log(r)/math.log(rho) > 1: fbad += 1
        if exc:
            fam_rows.append((qq, p, q, r, R))
assert cnt8 == 118965, cnt8
assert cnt3e8 == 272119, cnt3e8
assert cnt9 == 675835, cnt9
assert cnt3e8 == 272119, cnt3e8
assert cnt6 == 3492 and cnt7 == 20653 and cnt3 == 47632, (cnt6, cnt7, cnt3)
assert fbad == 0, fbad
log("R2: %d PC+ND members at r <= 1e9 (%d at r <= 3e8 -- Part XXIV: 272119 exact; %d at r <= 1e8 -- Part XXIII: 118965 exact; 47632 at r <= 3e7, 20653 at r <= 1e7, 3492 at r <= 1e6 -- Parts XXII/XXIII regression exact); g == 1 on all mirror triples; (%.1fs)" % (n_fam, cnt3e8, cnt8, time.time()-t0))
fam_hits3 = [h for h in fam_hits if h[3] <= 3*10**7]
assert len(fam_hits3) == 0, len(fam_hits3)
log("R2: mirror hits at r <= 1e9: %d (at r <= 3e8: %d -- Part XXIV regression exact; at r <= 3e7: 0 -- Part XXII silence regression exact); sub-radical %d, boundary %d, SUPER-radical %d" % (
    len(fam_hits), len(fam_hits9), sum(1 for h in fam_hits if h[8] == 'SUB'),
    sum(1 for h in fam_hits if h[8] == 'BOUND'), sum(1 for h in fam_hits if h[8] == 'SUPER')))
assert len(fam_hits) == 3, fam_hits
assert sum(1 for h in fam_hits if h[8] == 'SUB') == 1 and sum(1 for h in fam_hits if h[8] == 'SUPER') == 2, fam_hits
assert len(fam_hits9) == 2 and all(h[8] == 'SUPER' for h in fam_hits9), fam_hits9
for h in sorted(fam_hits, reverse=True)[:8]:
    log("R2:   q(T)=%.4f  %s-type  rho=%d  %s  at 4+%d^2+%d^4=%d (R=%d)" % (h[0], h[5], h[7], h[8], h[1], h[2], h[3], h[4]))
assert len(fam_hits8) == 1 and fam_hits8[0][8] == 'SUPER' and abs(fam_hits8[0][0] - 1.0094) < 5e-5, fam_hits8
assert abs(fam_hits8[0][3] - 92236821) < 1, fam_hits8
assert len(fam_hits9) == 2 and any(abs(h[0] - 1.0117) < 5e-5 and abs(h[3] - 157351941) < 1 for h in fam_hits9), fam_hits9
_fh124 = [h for h in fam_hits if abs(h[0] - 1.0124) < 5e-5]
assert len(_fh124) == 1 and abs(_fh124[0][3] - 533794941) < 1 and _fh124[0][8] == 'SUB', _fh124
log("R2: NEW (third) family mirror-silence breach: q(T)=1.0124, q4-type, rho'=417370530, SUB-radical, at 4+11^2+152^4 = 533794941 -- gap tuple G7")
assert sum(1 for row in fam_rows if row[3] <= 3*10**8) == 43
assert len(fam_rows) == 56, len(fam_rows)
log("R2: Part XXIII regression exact: exactly 1 family mirror hit at r <= 1e8 (the G5 breach, q(T)=1.0094 SUPER at 92236821)")
assert abs(max(row[0] for row in fam_rows if row[3] <= 10**7) - 1.0979) < 5e-5
assert abs(max(row[0] for row in fam_rows if row[3] <= 3*10**7) - 1.1682) < 5e-5
_fmr = max(fam_rows, key=lambda row: row[0])
log("R2: family record regressions exact: 1.0979 at r <= 1e7, 1.1682 at r <= 3e7; family exceptionals: %d at r <= 1e9 (%d at r <= 3e8 -- Part XXIV: 43; %d at r <= 1e8 -- Part XXIII: 29); top q7 = %.4f at 4+%d^2+%d^4=%d (R=%d)" % (
    len(fam_rows), sum(1 for row in fam_rows if row[3] <= 3*10**8), sum(1 for row in fam_rows if row[3] <= 10**8), _fmr[0], _fmr[1], _fmr[2], _fmr[3], _fmr[4]))

# ======== R3: the k=2 stratum at r^2 <= 1e13 ========
print("== R3: k=2 (1,1,1,1,p^2,q^4,-r^2), 4+p^2+q^4=r^2, r^2 <= 1e13 ==", flush=True)
t0 = time.time()
K2B = 10**13
k2res = []; k2E = []
n_k2 = 0; n_k2_10 = 0; n_k2_11 = 0; n_k2_12 = 0
for r in range(3, math.isqrt(K2B)+1):
    r2 = r*r
    base = r2 - 4
    q = 1
    while True:
        q4 = q**4
        if q4 > base: break
        rem = base - q4
        p = math.isqrt(rem)
        if p*p == rem and p >= 1:
            if igcd(p, q) == 1 and igcd(p, r) == 1 and igcd(q, r) == 1:
                a = (1, 1, 1, 1, p*p, q4, -r2)
                pc, nd = pc_nd(a)
                if pc and nd:
                    n_k2 += 1
                    if r2 <= 10**10: n_k2_10 += 1
                    if r2 <= 10**11: n_k2_11 += 1
                    if r2 <= 10**12: n_k2_12 += 1
                    R = rad_s(p)*rad_s(q)*rad_s(r)
                    qq7 = math.log(r2)/math.log(R) if R > 1 else 0.0
                    k2res.append((p, q, r, qq7))
                    if R < r2: k2E.append(a)
        q += 1
assert n_k2 == 1041, n_k2
assert n_k2_10 == 133 and n_k2_11 == 256, (n_k2_10, n_k2_11)
assert n_k2_12 == 523, n_k2_12
log("R3: %d k=2 members at r^2 <= 1e13 (%d at r^2 <= 1e12, %d at r^2 <= 1e11, %d at r^2 <= 1e10 -- Parts XXII/XXIII/XXIV regression exact) (%.1fs)" % (n_k2, n_k2_12, n_k2_11, n_k2_10, time.time()-t0))
top = sorted(k2res, key=lambda t: -t[3])[:8]
log("R3: top: %s" % "; ".join("q7=%.4f at 4+%d^2+%d^4=%d^2" % (t[3], t[0], t[1], t[2]) for t in top))
k2_top = sorted(k2res, key=lambda t: -t[3])
assert abs(max(t[3] for t in k2res if t[2]**2 <= 10**12) - 1.2263) < 5e-5
assert (k2_top[0][0], k2_top[0][1], k2_top[0][2]) == (2, 1, 3) and abs(k2_top[0][3] - 1.2263) < 5e-5
log("R3: k=2 record at r^2 <= 1e12 regression q7 = 1.2263 (2,1,3): OK; overall k=2 record at r^2 <= 1e13 still q7 = %.4f at (2,1,3) -- UNREACHED" % k2_top[0][3])
assert any((t[0], t[1], t[2]) == (24482, 323, 107163) and abs(t[3] - 1.2238) < 5e-5 for t in k2res)
assert any((t[0], t[1], t[2]) == (14282, 13, 14283) and abs(t[3] - 1.1691) < 5e-5 for t in k2res)
assert any((t[0], t[1], t[2]) == (1922, 43, 2667) and abs(t[3] - 1.0000) < 5e-5 for t in k2res)
log("R3: Part XXII/XXIII k=2 regressions exact: (2,1,3) q7=1.2263 record, (24482,323,107163) q7=1.2238, (14282,13,14283) q7=1.1691, (1922,43,2667) q7=1.0000")
k2E11 = [a for a in k2E if max(abs(t) for t in a) <= 10**11]
k2E12_cnt = sum(1 for a in k2E if max(abs(t) for t in a) <= 10**12)
assert k2E12_cnt == 9, k2E12_cnt
assert len(k2E11) == 6, len(k2E11)
assert len(k2E) == 11, len(k2E)
assert all(any(sorted(a) == sorted(b) for b in k2E) for a in [(1,1,1,1,133369579204,22898045041,-156267624249),(1,1,1,1,236023015684,41371966801,-277394982489),(1,1,1,1,364770097444,12897917761,-377668015209)])
assert all(any(sorted(a) == sorted(b) for b in k2E) for a in [(1,1,1,1,4,1,-9),(1,1,1,1,203975524,28561,-204004089),(1,1,1,1,3694084,3418801,-7112889),(1,1,1,1,599368324,10884540241,-11483908569),(1,1,1,1,19137402244,3262808641,-22400210889),(1,1,1,1,32919747844,13841287201,-46761035049)])
log("R3: k=2 exceptionals (q7 > 1): %d (at r^2 <= 1e12: %d -- Part XXIV: 9; at r^2 <= 1e11: 6 -- Part XXIII exact)" % (len(k2E), k2E12_cnt))
for a in k2E[:10]:
    log("R3:   %s (q7=%.4f)" % (str(a), math.log(max(abs(t) for t in a))/math.log(rad_prod(a))))
# ======== R4: the refreshed extended exceptional set ~E8: full tower + hit-grade audit + DARK structure + pattern-A g-census ========
print("== R4: ~E8 = family(1e9) + k2(1e13) + off-family(1e8): PC+ND, telescoping, DEEP, sitting hits graded, A-type certified, gap and deep windows, DARK structure, pattern-A g-structure ==", flush=True)
assert sum(1 for row in fam_rows if row[3] <= 10**7) == 12 and sum(1 for row in fam_rows if row[3] <= 3*10**7) == 20
assert sum(1 for row in fam_rows if row[3] <= 10**8) == 29
assert len(set((e[0], e[1], e[2], e[3]) for e in offE if e[3] <= 10**7)) == 130
famE = [(1, 1, 1, 1, p*p, q**4, -r) for qq, p, q, r, R in fam_rows if qq > 1]
offE7 = [(1, 1, 1, p*p, q**4, s*s, -r) for p, q, s, r, R, qq in offE]
aud = famE + k2E + offE7
log("R4: |~E8| = %d = %d family + %d k=2 + %d off-family" % (len(aud), len(famE), len(k2E), len(offE7)))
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
XXIV_aud = (322, 301, 18, 17)
assert (len(aud), deep, lbelow, withhit) == (403, 382, 18, 17), (len(aud), deep, lbelow, withhit)
log("R4: Part XXIV regression embedded: 403 = 322 + 13 family + 2 k=2 + 66 off-family; DEEP 382, Lambda^7<1 18 (15 non-DEEP + 3 merge-rescued), hit-carrying 17 -- all XXIV sub-censuses stable")
sub1_rows = [r for r in rows_all if r[3] < 1]
nd_rows = [r for r in rows_all if not r[4]]
nd_in_sub1 = sum(1 for nd in nd_rows if any(nd[0] == s[0] for s in sub1_rows))
log("R4: Lambda^7<1 tuples: %d; non-DEEP tuples: %d; non-DEEP contained in Lambda^7<1 set: %d/%d; DEEP with Lambda^7<1 (merge-rescued): %d" % (
    len(sub1_rows), len(nd_rows), nd_in_sub1, len(nd_rows), len(sub1_rows) - nd_in_sub1))
XXIV_sub1 = (18, 21, 15, 3)
assert (len(sub1_rows), len(nd_rows), nd_in_sub1, len(sub1_rows) - nd_in_sub1) == (18, 21, 15, 3), (len(sub1_rows), len(nd_rows), nd_in_sub1)
for r in sub1_rows:
    log("R4:   Lambda^7<1: %s q7=%.4f Lambda_d=%.4f Lambda^7=%.6f %s" % (
        str(r[0]), r[1], r[2], r[3], "DEEP(merge-rescued)" if r[4] else "non-DEEP"))
dark = [r for r in rows_all if not r[4] and r[3] >= 1]
log("R4: non-DEEP tuples with Lambda^7 >= 1 (Depth Dichotomy failures at the new horizon): %d" % len(dark))
XXIV_dark = 6
assert len(dark) == 6, len(dark)
for r in dark:
    H_d = max(abs(t) for t in r[0])
    log("R4:   DARK-STRUCT %s: H=%d factorization %s" % (str(r[0]), H_d, pfactor_fast(H_d)))
_known_dark = [(1, 1, 1, 28561, 14641, 28654609, -28697814), (1, 1, 1, 28654609, 14641, 28561, -28697814), (1, 1, 1, 14641, 28561, 28654609, -28697814), (1, 1, 1, 28654609, 28561, 14641, -28697814), (1, 1, 1, 361, 28398241, 299209, -28697814), (1, 1, 1, 299209, 28398241, 361, -28697814)]
_missing = [d for d in _known_dark if not any(sorted(d) == sorted(r[0]) for r in dark)]
assert not _missing, _missing
_all_even = all(max(abs(t) for t in r[0]) % 2 == 0 for r in dark)
assert _all_even, _all_even
log("R4: DARK structure: all %d DARK heights even: %s" % (len(dark), _all_even))
for r in dark[:12]:
    log("R4:   DARK %s q7=%.4f Lambda_d=%.4f Lambda^7=%.6f" % (str(r[0]), r[1], r[2], r[3]))
log("R4: A-certified non-mirror hits: %d; non-A hits: %d" % (nonmirror_A, nonA_hits))
log("R4: hit grades: SUB %d, BOUND %d (on %d tuples), SUPER %d (on %d tuples); SUPER on non-DEEP tuples: %d" % (
    sub_hit_cnt, bound_hit_cnt, bound_tuples, sup_hit_cnt, sup_tuples, len(sup_nondeep)))
XXIV_grades = ((66, 6, 42), (1, 6, 0))
assert (sub_hit_cnt, bound_hit_cnt, sup_hit_cnt) == (66, 6, 42) and sup_tuples == 6, (sub_hit_cnt, bound_hit_cnt, sup_hit_cnt, sup_tuples)
assert nonA_hits == 0 and nonmirror_A == 0, (nonA_hits, nonmirror_A)
assert win_viol == 0, win_viol
log("R4: deep window VERIFIED on every super-radical hit of every DEEP tuple: %d/%d hits with rho > sqrt(HR), 0 violations (Cor 104.5 at scale)" % (deepwin_hits, deepwin_hits))
log("R4: gap tuples (hits with Lambda^7 >= 1): %d; tower attained AT best mirror hit on %d/%d" % (gap_tot, gap_attain, gap_tot))
XXIV_gap = (6, 6)
assert (gap_tot, gap_attain) == (6, 6), (gap_tot, gap_attain)
assert reviol == gap_tot, (reviol, gap_tot)
for a, q7, Ld, Lf, bh in gap_rows[:12]:
    log("R4:   GAP %s: q7=%.4f Lambda^7=%.6f; best hit %s rho=%d q(T)=%.4f (%s, mirror t=%s)" % (
        str(a), q7, Lf, str(bh[2]), bh[1], bh[0], bh[5], str(bh[4])))
for a, t, rho, R, H in sup_nondeep[:6]:
    log("R4:   SUPER on non-DEEP tuple %s: hit %s rho=%d R=%d H=%d" % (str(a), str(t), rho, R, H))
log("R4: best per-tuple hit quality on ~E8 = %.4f at %s (Lambda^7=%.4f, grade %s)" % (
    bestq_all, str(bestq_row[0]), bestq_row[2], bestq_row[3][5]))

# pattern-A g-structure census: even-H tuples, sitting lambda at t=1 vs t=2
t0 = time.time()
gev = 0; g21 = 0; g2dom = 0; g1fine = 0; gboth = 0
ge2_dom_examples = []
for a, q7, Ld, Lf, isdeep in rows_all:
    H = max(abs(t) for t in a)
    if H % 2: continue
    gev += 1
    R = rad_prod(a); lgR = math.log(R)
    l1 = math.log(rad_s(H) * rad_s(H-1)) / lgR
    l2 = math.log(2 * rad_s(H//2) * rad_s((H-2)//2)) / lgR
    if l2 < l1: g21 += 1
    if l2 < 1 <= l1:
        g2dom += 1
        if len(ge2_dom_examples) < 8: ge2_dom_examples.append((a, l1, l2))
    elif l1 < 1: g1fine += 1
    elif l1 >= 1 and l2 >= 1: gboth += 1
assert (gev, g21, g2dom, g1fine, gboth) == (68, 62, 4, 0, 64), (gev, g21, g2dom, g1fine, gboth)
log("R4: pattern-A g-structure census: %d even-H tuples; lambda(t=2) < lambda(t=1) on %d; the g-2 DOMINANCE locus lambda(t=2)<1<=lambda(t=1) on %d; t=1 already sub-radical on %d; both blocked on %d (%.1fs)" % (
    gev, g21, g2dom, g1fine, gboth, time.time()-t0))
assert len(ge2_dom_examples) == 4 and all(max(abs(t) for t in a) == 28697814 for a, l1, l2 in ge2_dom_examples), ge2_dom_examples
for a, l1, l2 in ge2_dom_examples:
    log("R4:   g2-DOMINANT %s: lambda(t=1)=%.4f > 1 >= lambda(t=2)=%.4f" % (str(a), l1, l2))
XXIV_bestq = (1.3418, (1, 1, 1, 42954916, 83521, 8281, -43046721))
assert abs(bestq_all - 1.3418) < 5e-5 and bestq_row[0] == (1, 1, 1, 42954916, 83521, 8281, -43046721), (bestq_all, bestq_row[0])

# ======== R4b: sub-1 tower branches: attainment depth (sitting vs collapse-d), hidden-hit census to depth 2, g-block hunt to depth 2 ========
print("== R4b: sub-1 tower branches: attainment depth, hidden-hit census to depth 2, g-block hunt to depth 2 ==", flush=True)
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
dep_dist = {}; gsub1 = 0; gsub1_ge2 = 0; greal = 0; gblocked = 0
ge2_sub = []
nsub1 = 0; nsit = 0; ncoll = 0
for a, q7, Ld, Lf, isdeep in rows_all:
    if Lf >= 1: continue
    nsub1 += 1
    H = max(abs(t) for t in a); R = rad_prod(a)
    val, tr, dd = tel_track(a, 7, math.log(R), 0)
    assert abs(val - Lf) < 1e-9, (a, val, Lf)
    assert dd <= 4, (a, dd)
    g = igcd(igcd(abs(tr[0]), abs(tr[1])), abs(tr[2]))
    rho = g * rad_s(abs(tr[0])//g) * rad_s(abs(tr[1])//g) * rad_s(abs(tr[2])//g)
    M = max(abs(x) for x in tr)//g
    sitting = tr in full_triples(a)
    dep_dist[dd] = dep_dist.get(dd, 0) + 1
    cls = ('g%d-hit' % g) if M > rho else ('g%d-BLOCKED' % g)
    if g == 1: gsub1 += 1
    else:
        gsub1_ge2 += 1
        if M > rho: greal += 1
        else: gblocked += 1
        ge2_sub.append((a, tr, g, rho, M, dd))
    if not isdeep:
        assert sitting, (a, tr)
        xs = sorted((abs(tr[0]), abs(tr[1]), abs(tr[2])))
        assert xs[0] + xs[1] == xs[2] and xs[2] == H, (a, tr)
        nsit += 1
    else:
        assert not sitting, (a, tr)
        ncoll += 1
    log("R4b: %s: Lambda^7=%.6f attained at %s triple %s (depth %d): g=%d, rho'=%d, M'=%d, R=%d, H=%d; %s; q(T)=%.4f" % (
        str(a), Lf, "SITTING" if sitting else "COLLAPSE", str(tr), dd, g, rho, M, R, H,
        cls, math.log(M)/math.log(rho)))
log("R4b: %d sub-1 tower branches: attainment-depth distribution %s (theory bound: depth <= 4 = n-3); g=1 (auto-hit): %d, g>=2 GENUINE g-corrected hits (M'>rho'): %d, g>=2 BLOCKED (M'<=rho'): %d" % (
    nsub1, sorted(dep_dist.items()), gsub1, greal, gblocked))
assert (nsub1, dep_dist == {0: 15, 1: 3}, (gsub1, gsub1_ge2, greal, gblocked), (nsit, ncoll)) == (18, True, (14, 4, 4, 0), (15, 3)), (nsub1, dep_dist, (gsub1, gsub1_ge2, greal, gblocked), (nsit, ncoll))
XXIV_r4b = (18, {0: 15, 1: 3}, (14, 4, 4, 0), (15, 3))
assert nsub1 >= 18 and greal >= 4 and nsit >= 15 and ncoll >= 3, (nsub1, greal, nsit, ncoll)
for a, tr, g, rho, M, dd in ge2_sub[:10]:
    log("R4b:   g>=2 attainment %s: %s g=%d rho'=%d M'=%d depth=%d q(T)=%.4f" % (str(a), str(tr), g, rho, M, dd, math.log(M)/math.log(rho)))
log("R4b: %d SITTING (non-DEEP, mirror form (-H,t,H-t)) + %d COLLAPSE (DEEP merge-rescued)" % (nsit, ncoll))
repair_alt = 0
for a, tr, g, rho, M, dd in ge2_sub:
    H = max(abs(t) for t in a)
    W1r = [w for w in merges_of(a, need_pc=True) if max(abs(t) for t in w) >= H]
    cand = list(full_triples(a)) + [t for w in W1r for t in full_triples(w)]
    for w in W1r:
        for u in merges_of(w, need_pc=True):
            if max(abs(t) for t in u) >= H: cand += full_triples(u)
    alt = []
    for t in cand:
        gg = igcd(igcd(abs(t[0]), abs(t[1])), abs(t[2]))
        if gg != 1: continue
        rr = rad_s(t[0]) * rad_s(t[1]) * rad_s(t[2])
        if math.log(H)/math.log(rr) > 1: alt.append((t, rr))
    repair_alt += len(alt)
    log("R4b: g>=2 attainment repair check %s: %d g=1 q>1 triples in the depth<=2 closure" % (str(a), len(alt)))
    for t, rr in alt[:4]:
        log("R4b:     ALT %s: %s rho=%d q(T)=%.4f" % (str(a), str(t), rr, math.log(H)/math.log(rr)))
assert repair_alt == 0, repair_alt
log("R4b: g>=2 attainment repair check TOTAL: %d g=1 q>1 triples in the depth<=2 closures of all 4 g>=2 attainments -- the g-corrected realization is the only form (Thm 116.2 repair clause stable)" % repair_alt)
XXIV_repair = repair_alt

# hidden-hit census at depth <= 1 (Part XXIII instrument, regression-pinned)
t0 = time.time()
hidden_tuples = 0; hidden_tot = 0
hidden_examples = []
W1_cache = {}
for a, q7, Ld, Lf, isdeep in rows_all:
    H = max(abs(t) for t in a)
    sit = set(tuple(sorted(t)) for t in full_triples(a))
    W1 = [w for w in merges_of(a, need_pc=True) if max(abs(t) for t in w) >= H]
    W1_cache[id(a)] = (H, sit, W1)
    hid = []
    for w in W1:
        for t in full_triples(w):
            if max(abs(x) for x in t) < H: continue
            if tuple(sorted(t)) in sit: continue
            g = igcd(igcd(abs(t[0]), abs(t[1])), abs(t[2]))
            if g != 1: continue
            rho = rad_s(t[0]) * rad_s(t[1]) * rad_s(t[2])
            if math.log(H)/math.log(rho) > 1:
                hid.append((t, rho))
    if hid:
        hidden_tuples += 1
        hidden_tot += len(hid)
        bh = max(hid, key=lambda hr: math.log(H)/math.log(hr[1]))
        if len(hidden_examples) < 8:
            hidden_examples.append((a, bh[0], bh[1]))
log("R4b: hidden-hit census at depth<=1 (g=1, q>1, not sitting): %d hits on %d of %d tuples (%.1fs) -- Part XXIII regression: 36 on 3 of 204" % (
    hidden_tot, hidden_tuples, len(rows_all), time.time()-t0))
XXIV_hidden = (hidden_tot, hidden_tuples)
assert (hidden_tot, hidden_tuples) == (36, 3), (hidden_tot, hidden_tuples)
for a, t, rho in hidden_examples:
    H = max(abs(x) for x in a)
    log("R4b:   HIDDEN(d1) %s: %s rho=%d q(T)=%.4f" % (str(a), str(t), rho, math.log(H)/math.log(rho)))

# NEW: depth-2 extension -- g=1 q>1 triples first appearing two PC-merge levels down
t0 = time.time()
h2_tuples = 0; h2_tot = 0
h2_examples = []
for a, q7, Ld, Lf, isdeep in rows_all:
    H, sit, W1 = W1_cache[id(a)]
    seen1 = set(sit)
    for w in W1:
        for t in full_triples(w):
            seen1.add(tuple(sorted(t)))
    new2 = []
    for w in W1:
        for u in merges_of(w, need_pc=True):
            if max(abs(t) for t in u) < H: continue
            for t in full_triples(u):
                if max(abs(x) for x in t) < H: continue
                key = tuple(sorted(t))
                if key in seen1: continue
                seen1.add(key)
                g = igcd(igcd(abs(t[0]), abs(t[1])), abs(t[2]))
                if g != 1: continue
                rho = rad_s(t[0]) * rad_s(t[1]) * rad_s(t[2])
                if math.log(H)/math.log(rho) > 1:
                    new2.append((t, rho))
    if new2:
        h2_tuples += 1
        h2_tot += len(new2)
        bh = max(new2, key=lambda hr: math.log(H)/math.log(hr[1]))
        if len(h2_examples) < 8:
            h2_examples.append((a, bh[0], bh[1]))
log("R4b: depth-2 hidden-hit census (g=1, q>1, first seen at depth 2): %d hits on %d of %d tuples (%.1fs)" % (
    h2_tot, h2_tuples, len(rows_all), time.time()-t0))
XXIV_h2 = (h2_tot, h2_tuples)
assert (h2_tot, h2_tuples) == (0, 0), (h2_tot, h2_tuples)
for a, t, rho in h2_examples:
    H = max(abs(x) for x in a)
    log("R4b:   HIDDEN(d2) %s: %s rho=%d q(T)=%.4f" % (str(a), str(t), rho, math.log(H)/math.log(rho)))

# g-block hunt at depth <= 1 (regression-pinned) then depth-2 extension
t0 = time.time()
lam1_g1 = 0; lam1_ge2 = 0; lam1_ge2_hit = 0; lam1_ge2_blocked = 0
ge2_examples = []
GB_cache = {}
for a, q7, Ld, Lf, isdeep in rows_all:
    H = max(abs(t) for t in a); R = rad_prod(a); lgR = math.log(R)
    seen = set()
    tri = list(full_triples(a))
    H_, sit_, W1_ = W1_cache[id(a)]
    for w in W1_:
        tri += full_triples(w)
    for t in tri:
        key = tuple(sorted(t))
        if key in seen: continue
        seen.add(key)
        g = igcd(igcd(abs(t[0]), abs(t[1])), abs(t[2]))
        rho = g * rad_s(abs(t[0])//g) * rad_s(abs(t[1])//g) * rad_s(abs(t[2])//g)
        if math.log(rho)/lgR < 1:
            if g == 1: lam1_g1 += 1
            else:
                lam1_ge2 += 1
                M = max(abs(x) for x in t)//g
                if M > rho: lam1_ge2_hit += 1
                else: lam1_ge2_blocked += 1
                if len(ge2_examples) < 6: ge2_examples.append((a, t, g, rho, M))
    GB_cache[id(a)] = (R, lgR, seen)
log("R4b: g-block hunt over the depth<=1 closure of all %d tuples (%.1fs): lambda<1 triples with g=1: %d, with g>=2: %d (of which genuine hits M'>rho': %d, blocked M'<=rho': %d) -- Part XXIII regression: 22/0 of 204" % (
    len(rows_all), time.time()-t0, lam1_g1, lam1_ge2, lam1_ge2_hit, lam1_ge2_blocked))
XXIV_gb1 = (lam1_g1, lam1_ge2, lam1_ge2_hit, lam1_ge2_blocked)
assert (lam1_g1, lam1_ge2, lam1_ge2_hit, lam1_ge2_blocked) == (28, 12, 12, 0), (lam1_g1, lam1_ge2, lam1_ge2_hit, lam1_ge2_blocked)
for a, t, g, rho, M in ge2_examples:
    log("R4b:   g>=2 lambda<1 instance on %s: %s g=%d rho'=%d M'=%d" % (str(a), str(t), g, rho, M))
t0 = time.time()
lam2_g1 = 0; lam2_ge2 = 0; lam2_ge2_hit = 0; lam2_ge2_blocked = 0
ge2_examples2 = []
for a, q7, Ld, Lf, isdeep in rows_all:
    H, sit, W1 = W1_cache[id(a)]
    R, lgR, seen = GB_cache[id(a)]
    for w in W1:
        for u in merges_of(w, need_pc=True):
            if max(abs(t) for t in u) < H: continue
            for t in full_triples(u):
                key = tuple(sorted(t))
                if key in seen: continue
                seen.add(key)
                g = igcd(igcd(abs(t[0]), abs(t[1])), abs(t[2]))
                rho = g * rad_s(abs(t[0])//g) * rad_s(abs(t[1])//g) * rad_s(abs(t[2])//g)
                if math.log(rho)/lgR < 1:
                    if g == 1: lam2_g1 += 1
                    else:
                        lam2_ge2 += 1
                        M = max(abs(x) for x in t)//g
                        if M > rho: lam2_ge2_hit += 1
                        else: lam2_ge2_blocked += 1
                        if len(ge2_examples2) < 6: ge2_examples2.append((a, t, g, rho, M))
log("R4b: g-block hunt NEW at depth 2 (%.1fs): lambda<1 triples with g=1: %d, with g>=2: %d (of which genuine hits M'>rho': %d, blocked M'<=rho': %d)" % (
    time.time()-t0, lam2_g1, lam2_ge2, lam2_ge2_hit, lam2_ge2_blocked))
XXIV_gb2 = (lam2_g1, lam2_ge2, lam2_ge2_hit, lam2_ge2_blocked)
assert (lam2_g1, lam2_ge2, lam2_ge2_hit, lam2_ge2_blocked) == (0, 0, 0, 0), (lam2_g1, lam2_ge2, lam2_ge2_hit, lam2_ge2_blocked)
for a, t, g, rho, M in ge2_examples2:
    log("R4b:   g>=2 lambda<1 NEW at depth 2 on %s: %s g=%d rho'=%d M'=%d" % (str(a), str(t), g, rho, M))

# NEW: depth-3 hidden-hit census -- g=1 q>1 triples first appearing three PC-merge levels down
t0 = time.time()
h3_tuples = 0; h3_tot = 0
h3_examples = []
for a, q7, Ld, Lf, isdeep in rows_all:
    H, sit, W1 = W1_cache[id(a)]
    seen = set(sit)
    W2 = []
    for w in W1:
        for t in full_triples(w):
            seen.add(tuple(sorted(t)))
        for u in merges_of(w, need_pc=True):
            if max(abs(t) for t in u) >= H: W2.append(u)
    for u in W2:
        for t in full_triples(u):
            seen.add(tuple(sorted(t)))
    new3 = []
    for u in W2:
        for v in merges_of(u, need_pc=True):
            if max(abs(t) for t in v) < H: continue
            for t in full_triples(v):
                if max(abs(x) for x in t) < H: continue
                key = tuple(sorted(t))
                if key in seen: continue
                seen.add(key)
                g = igcd(igcd(abs(t[0]), abs(t[1])), abs(t[2]))
                if g != 1: continue
                rho = rad_s(t[0]) * rad_s(t[1]) * rad_s(t[2])
                if math.log(H)/math.log(rho) > 1:
                    new3.append((t, rho))
    if new3:
        h3_tuples += 1
        h3_tot += len(new3)
        bh = max(new3, key=lambda hr: math.log(H)/math.log(hr[1]))
        if len(h3_examples) < 8:
            h3_examples.append((a, bh[0], bh[1]))
log("R4b: depth-3 hidden-hit census (g=1, q>1, first seen at depth 3): %d hits on %d of %d tuples (%.1fs)" % (
    h3_tot, h3_tuples, len(rows_all), time.time()-t0))
assert (h3_tot, h3_tuples) == (0, 0), (h3_tot, h3_tuples)
for a, t, rho in h3_examples:
    H = max(abs(x) for x in a)
    log("R4b:   HIDDEN(d3) %s: %s rho=%d q(T)=%.4f" % (str(a), str(t), rho, math.log(H)/math.log(rho)))

# NEW: depth-3 g-block extension -- lambda<1 triples first appearing three PC-merge levels down
t0 = time.time()
lam3_g1 = 0; lam3_ge2 = 0; lam3_ge2_hit = 0; lam3_ge2_blocked = 0
ge2_examples3 = []
for a, q7, Ld, Lf, isdeep in rows_all:
    H, sit, W1 = W1_cache[id(a)]
    R, lgR, seen = GB_cache[id(a)]
    W2 = []
    for w in W1:
        for u in merges_of(w, need_pc=True):
            if max(abs(t) for t in u) >= H: W2.append(u)
    for u in W2:
        for v in merges_of(u, need_pc=True):
            if max(abs(t) for t in v) < H: continue
            for t in full_triples(v):
                key = tuple(sorted(t))
                if key in seen: continue
                seen.add(key)
                g = igcd(igcd(abs(t[0]), abs(t[1])), abs(t[2]))
                rho = g * rad_s(abs(t[0])//g) * rad_s(abs(t[1])//g) * rad_s(abs(t[2])//g)
                if math.log(rho)/lgR < 1:
                    if g == 1: lam3_g1 += 1
                    else:
                        lam3_ge2 += 1
                        M = max(abs(x) for x in t)//g
                        if M > rho: lam3_ge2_hit += 1
                        else: lam3_ge2_blocked += 1
                        if len(ge2_examples3) < 6: ge2_examples3.append((a, t, g, rho, M))
log("R4b: g-block hunt NEW at depth 3 (%.1fs): lambda<1 triples with g=1: %d, with g>=2: %d (of which genuine hits M'>rho': %d, blocked M'<=rho': %d)" % (
    time.time()-t0, lam3_g1, lam3_ge2, lam3_ge2_hit, lam3_ge2_blocked))
assert (lam3_g1, lam3_ge2, lam3_ge2_hit, lam3_ge2_blocked) == (0, 0, 0, 0), (lam3_g1, lam3_ge2, lam3_ge2_hit, lam3_ge2_blocked)
for a, t, g, rho, M in ge2_examples3:
    log("R4b:   g>=2 lambda<1 NEW at depth 3 on %s: %s g=%d rho'=%d M'=%d" % (str(a), str(t), g, rho, M))

# ======== R5: records and regressions ========
print("== R5: records and regressions ==", flush=True)
allq = [math.log(max(abs(t) for t in a))/math.log(rad_prod(a)) for a in aud]
log("R5: ~E8 q7 in [%.4f, %.4f]; off-family record %.4f; family record %.4f; k=2 record %.4f" % (
    min(allq), max(allq), max(e[5] for e in offE), max(row[0] for row in fam_rows), max(t[3] for t in k2res)))
assert abs(max(e[5] for e in offE if e[3] <= 5*10**7) - 1.4334) < 5e-5
off_top = sorted(offH, reverse=True)[0]
log("R5: mirror records: family %s; off-family q(T)=%.4f (%s-type at 3+%d^2+%d^4+%d^2=%d, %s)" % (
    "SILENT at r <= 3e8 (0 hits)" if not fam_hits else "q(T)=%.4f" % max(h[0] for h in fam_hits),
    off_top[0], off_top[6], off_top[1], off_top[2], off_top[3], off_top[4], off_top[9]))
sup_top = sorted([h for h in offH if h[9] == 'SUPER'], reverse=True)[0] if any(h[9] == 'SUPER' for h in offH) else None
if sup_top:
    log("R5: best SUPER-radical mirror hit: q(T)=%.4f (rho=%d, %s-type) at 3+%d^2+%d^4+%d^2=%d (R=%d)" % (
        sup_top[0], sup_top[8], sup_top[6], sup_top[1], sup_top[2], sup_top[3], sup_top[4], sup_top[5]))
mr6561 = [h for h in offH if abs(h[4] - 6561) < 1 and h[6] == '1']
assert any(abs(h[0] - 1.2353) < 5e-5 for h in mr6561), mr6561
log("R5: Part XXI/XXII/XXIII mirror record regression q(T) = 1.2353 at 3+2^2+5^4+77^2 = 6561: OK")
t512 = [h for h in offH if h[4] == 512001]
assert len(t512) == 2 and all(abs(h[0] - 1.4433) < 5e-5 for h in t512), t512
log("R5: Part XXII/XXIII mirror record regression q(T) = 1.4433 at both 512001 members: OK")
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

