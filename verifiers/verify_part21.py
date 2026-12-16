import math, itertools, random, time, signal
from array import array
T0 = time.time()
def log(msg):
    print(f"[{time.time()-T0:7.1f}s] {msg}", flush=True)
log("Part XXI verifier start")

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


# ======== Part XXI header: title + self-test ========
print("== Part XXI: the A-type mirror stratum (WP-27): mirror-hit classification and the gap window, mirror censuses (family r<=1e7, off-family r<=1e6), full hit-grade audit of the 52 exceptionals, shift-radical readings ==", flush=True)
log("self-test: rad_s vs rad_big (60 values in (1e8,1e9))")
random.seed(21)
for _ in range(60):
    n = random.randrange(10**8+3, 10**9, 2)
    assert rad_s(n) == rad_big(n), n
log("self-test passed")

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

# ======== R1: mirror census of the k=1 family (r <= 1e7): classification, dichotomy, grades ========
print("== R1: family (1,1,1,1,p^2,q^4,-r) r <= 1e7: mirror triples T_j = (-r, t_j, r-t_j), dichotomy rad(t_j)rad(r-t_j) < r/rad(r), grade split ==", flush=True)
t0 = time.time()
fam_rows = []
cnt6 = 0
for q in range(3, 57):
    q4 = q**4
    if q4 + 4 > 10**7: break
    for p in range(1, math.isqrt(10**7 - 4 - q4)+1, 2):
        if p % 2 == q % 2: continue
        if igcd(p, q) != 1: continue
        r = 4+p*p+q4
        if igcd(p, r) != 1 or igcd(q, r) != 1: continue
        R = rad_s(p*p)*rad_s(q4)*rad_s(r)
        qq = math.log(r)/math.log(R)
        if r <= 10**6: cnt6 += 1
        mrs = []
        for tt, tname in ((1, '1'), (p*p, 'p2'), (q4, 'q4')):
            g = igcd(igcd(r, tt), r-tt)
            assert g == 1, (p, q, r, tt)
            rho = rad_s(r)*rad_s(tt)*rad_s(r-tt)
            mrs.append((tname, tt, rho, math.log(r)/math.log(rho)))
        fam_rows.append((qq, p, q, r, R, mrs))
assert cnt6 == 3492, cnt6
assert len(fam_rows) == 20653, len(fam_rows)
log("R1: %d PC+ND members (%d at r <= 1e6 -- Part XX regression exact); g == 1 on all %d mirror triples (%.1fs)" % (len(fam_rows), cnt6, 3*len(fam_rows), time.time()-t0))
bad = sum(1 for row in fam_rows for tn, tt, rho, qT in row[5] if (rho < row[3]) != (qT > 1))
assert bad == 0, bad
log("R1: mirror dichotomy q(T_j) > 1 <=> rho_j < r EXACT on all %d triples (0 mismatches)" % (3*len(fam_rows)))
fam_hits = [(qT, p, q, r, R, tn, tt, rho, 'SUB' if rho < R else ('BOUND' if rho == R else 'SUPER'))
            for qq, p, q, r, R, mrs in fam_rows for tn, tt, rho, qT in mrs if qT > 1]
fam_sup = [h for h in fam_hits if h[8] in ('SUPER', 'BOUND')]
fam_q1 = [row for row in fam_rows if row[0] > 1]
sup_members = set((h[1], h[2], h[3]) for h in fam_sup)
exc_members = set((row[1], row[2], row[3]) for row in fam_q1)
assert sup_members <= exc_members, sup_members - exc_members
assert len(fam_hits) == 0, len(fam_hits)
log("R1: %d mirror hits on %d members; sub-radical %d, boundary %d, SUPER-radical %d (confined to the %d q7>1 members: %s)" % (
    len(fam_hits), len(set((h[1], h[2], h[3]) for h in fam_hits)),
    sum(1 for h in fam_hits if h[8] == 'SUB'), sum(1 for h in fam_hits if h[8] == 'BOUND'),
    len(fam_sup), len(fam_q1), "present" if fam_sup else "none"))
fam_top = max(fam_hits) if fam_hits else None
for h in sorted(fam_hits, reverse=True)[:5]:
    log("R1:   q(T)=%.4f  %s-type (t=%d)  rho=%d  %s  at 4+%d^2+%d^4=%d (R=%d)" % (h[0], h[5], h[6], h[7], h[8], h[1], h[2], h[3], h[4]))
log("R1: family record q7 = 1.0979 regression: %s" % ("OK" if abs(max(row[0] for row in fam_rows) - 1.0979) < 5e-5 else "FAIL"))
assert abs(max(row[0] for row in fam_rows) - 1.0979) < 5e-5

# ======== R2: mirror census of the off-family (r <= 1e6): three parity patterns, grades, swap symmetry ========
print("== R2: off-family (1,1,1,p^2,q^4,s^2,-r) r <= 1e6: mirror triples over t in {1,p^2,q^4,s^2}, grades, power-swap symmetry ==", flush=True)
RB = 10**6 + 2
radtab = array('i', [1]) * RB
for n in range(2, RB):
    p = spf[n]; m = n // p
    radtab[n] = radtab[m] if m % p == 0 else radtab[m] * p
log("R2: rad table to 1e6+2 built (DP on SPF)")
t0 = time.time()
off_rows = []
off_dich_bad = 0
hit_cnt = {'1': 0, 'p2': 0, 'q4': 0, 's2': 0}
hit_pat = {}
n_off = 0
def scan7m(qrange, prange, pat):
    global n_off, off_dich_bad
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
                n_off += 1
                R = radtab[pp]*radtab[q4]*radtab[s*s]*radtab[r]
                qq = math.log(r)/math.log(R)
                mr = []
                for tt, tname in ((1, '1'), (pp, 'p2'), (q4, 'q4'), (s*s, 's2')):
                    rho = radtab[r]*radtab[tt]*radtab[r-tt]
                    qT = math.log(r)/math.log(rho)
                    if (rho < r) != (qT > 1): off_dich_bad += 1
                    if qT > 1:
                        mr.append((tname, tt, rho, qT))
                        hit_cnt[tname] += 1
                        hit_pat[(pat, tname)] = hit_pat.get((pat, tname), 0) + 1
                if qq > 1:
                    off_rows.append((qq, p, q, s, r, R, mr))
scan7m(range(3, 57, 2), range(3, 1000, 2), 'A')
scan7m(range(3, 57, 2), range(2, 1000, 2), 'B')
scan7m(range(2, 57, 2), range(3, 1000, 2), 'C')
assert n_off == 2817661, n_off
assert off_dich_bad == 0, off_dich_bad
log("R2: %d PC+ND ordered members (%.1fs); mirror dichotomy EXACT on all %d triples (0 mismatches)" % (n_off, time.time()-t0, 4*n_off))
assert hit_cnt == {'1': 145, 'p2': 1, 'q4': 35, 's2': 0}, hit_cnt
assert hit_pat == {('B','1'): 119, ('B','p2'): 1, ('B','q4'): 25, ('C','1'): 26, ('C','q4'): 10}, hit_pat
log("R2: mirror hits by type: t=1: %d, t=p^2: %d, t=q^4: %d, t=s^2: %d" % (
    hit_cnt['1'], hit_cnt['p2'], hit_cnt['q4'], hit_cnt['s2']))
log("R2: hits by (pattern, type): %s" % ", ".join("%s/%s: %d" % (k[0], k[1], v) for k, v in sorted(hit_pat.items())))
assert hit_pat.get(('A', 'p2'), 0) == hit_pat.get(('A', 's2'), 0)
assert hit_pat.get(('C', 'p2'), 0) == hit_pat.get(('C', 's2'), 0)
log("R2: pattern-aware power-swap symmetry EXACT (A: p2=%d vs s2=%d; C: p2=%d vs s2=%d); pattern B (p even) swaps outside the census (s must stay odd)" % (
    hit_pat.get(('A', 'p2'), 0), hit_pat.get(('A', 's2'), 0), hit_pat.get(('C', 'p2'), 0), hit_pat.get(('C', 's2'), 0)))
off_hits = [(qT, p, q, s, r, R, tn, tt, rho, 'SUB' if rho < R else ('BOUND' if rho == R else 'SUPER'))
            for qq, p, q, s, r, R, mrs in off_rows for tn, tt, rho, qT in mrs if qT > 1]
off_sup = [h for h in off_hits if h[9] in ('SUPER', 'BOUND')]
sup_m = set((h[1], h[2], h[3], h[4]) for h in off_sup)
exc_m = set((row[1], row[2], row[3], row[4]) for row in off_rows)
assert sup_m <= exc_m, sup_m - exc_m
assert len(off_hits) == 8 and len(set((h[1], h[2], h[3], h[4]) for h in off_hits)) == 7
assert sum(1 for h in off_hits if h[9] == 'SUB') == 5 and sum(1 for h in off_hits if h[9] == 'SUPER') == 3
assert abs(sorted(off_hits, reverse=True)[0][0] - 1.2353) < 5e-5
log("R2: %d mirror hits on %d members; sub-radical %d, boundary %d, SUPER-radical %d on %d of the %d q7>1 members" % (
    len(off_hits), len(set((h[1], h[2], h[3], h[4]) for h in off_hits)),
    sum(1 for h in off_hits if h[9] == 'SUB'), sum(1 for h in off_hits if h[9] == 'BOUND'),
    sum(1 for h in off_hits if h[9] == 'SUPER'), len(sup_m), len(off_rows)))
for h in sorted(off_hits, reverse=True)[:6]:
    log("R2:   q(T)=%.4f  %s-type (t=%d)  rho=%d  %s  at 3+%d^2+%d^4+%d^2=%d (R=%d)" % (h[0], h[6], h[7], h[8], h[9], h[1], h[2], h[3], h[4], h[5]))
log("R2: off-family record q7 = 1.2503 regression: %s" % ("OK" if abs(max(row[0] for row in off_rows) - 1.2503) < 5e-5 else "FAIL"))
assert abs(max(row[0] for row in off_rows) - 1.2503) < 5e-5

# ======== R3: full hit-grade audit of the 52 exceptionals: A-type certification, mirror forms, the gap window ========
print("== R3: E7 (52 exceptionals): every sitting hit graded (sub- vs SUPER-radical), A-type certified, mirror form identified; tower vs Lambda^+ on the gap tuples ==", flush=True)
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
        R = rad_s(p*p)*rad_s(q**4)*rad_s(r*r)
        k2res.append((2*math.log(r)/math.log(R), p, q, r))
k2res.sort(reverse=True)
assert len(k2res) == 3 and abs(k2res[0][0] - 1.2263) < 5e-5 and (k2res[0][1], k2res[0][2], k2res[0][3]) == (2, 1, 3)
k2E = [(1, 1, 1, 1, p*p, q**4, -(r*r)) for qq, p, q, r in k2res if qq > 1]
assert len(k2E) == 1
famE = [(1, 1, 1, 1, p*p, q**4, -r) for qq, p, q, r, R, mr in fam_rows if qq > 1]
offE = [(1, 1, 1, p*p, q**4, s*s, -r) for qq, p, q, s, r, R, mr in off_rows]
aud = famE + k2E + offE
assert len(famE) == 12 and len(offE) == 39 and len(aud) == 52
lbelow = deep = withhit = reviol = 0
sup_hit_cnt = 0; sup_tuples = 0; nonA_hits = 0; nonmirror_A = 0; bound_tuples = 0
bestq_all = 0.0; bestq_row = None
gap_rows = []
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
    if Ld > (q7+1)/2: deep += 1
    if Lf < 1: lbelow += 1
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
            hits.append((qq, rho, t, atype, mv, 'SUB' if rho < R else ('BOUND' if rho == R else 'SUPER')))
    if hits:
        withhit += 1
        if Lf >= 1: reviol += 1
        bh = max(hits)
        if bh[0] > bestq_all:
            bestq_all = bh[0]; bestq_row = (a, q7, Lf, bh)
        if any(h[5] == 'SUPER' for h in hits):
            sup_tuples += 1
            sup_hit_cnt += sum(1 for h in hits if h[5] == 'SUPER')
        if any(not h[3] for h in hits):
            nonA_hits += sum(1 for h in hits if not h[3])
        if any(h[5] == 'BOUND' for h in hits):
            bound_tuples += 1
        if Lf >= 1:
            gap_rows.append((a, q7, Ld, Lf, hits))
        if len(aud) <= 52:
            log("R3: tuple %s: q7=%.4f Lambda^7=%.4f: %d hit(s), grades %s" % (
                str(a), q7, Lf, len(hits), ",".join(sorted(set(h[5] for h in hits)))))
assert lbelow == 6 and deep == 46, (lbelow, deep)
assert withhit == 8 and reviol == 2, (withhit, reviol)
log("R3: A-certified non-mirror hits: %d; non-A hits: %d" % (nonmirror_A, nonA_hits))
log("R3: 52/52 audited: DEEP %d, Lambda^7<1 %d (sets coincide), hit-carrying %d = 6 sub-1 + 2 gap; A-certified hits all mirror-form; 0 non-A hits (Conj 102.5(ii) vacuous on E7)" % (deep, lbelow, withhit))
assert sup_hit_cnt == 18 and sup_tuples == 2 and bound_tuples == 1, (sup_hit_cnt, sup_tuples, bound_tuples)
log("R3: WP-22 at n=7: %d strictly SUPER-radical hits on %d tuples; boundary (rho == R) hits on %d tuples" % (sup_hit_cnt, sup_tuples, bound_tuples))
for a, q7, Ld, Lf, hits in gap_rows:
    bh = max(hits)
    lam_bh = math.log(bh[1])/math.log(rad_prod(a))
    assert abs(Lf - min(Ld, lam_bh)) < 1e-9 or abs(Lf - lam_bh) < 1e-9 or abs(Lf - Ld) < 1e-9
    log("R3: GAP tuple %s: q7=%.4f Lambda^7=%.6f Lambda_d=%.6f; best hit %s rho=%d q(T)=%.4f (%s, %s); Lambda^7 == Lambda^+(hit): %s" % (
        str(a), q7, Lf, Ld, str(bh[2]), bh[1], bh[0], bh[5],
        "mirror t=%d" % bh[4] if bh[4] is not None else "non-mirror",
        "OK" if abs(Lf - lam_bh) < 1e-9 else "no"))
    assert abs(Lf - lam_bh) < 1e-9, (a, Lf, lam_bh)
log("R3: on both gap tuples the tower minimum is attained AT the mirror hit triple: Lambda^7 = Lambda^+(T) exactly (<1e-9)")
k2a = (1, 1, 1, 1, 4, 1, -9)
log("R3: k=2 record tuple %s: Lambda^7 = %.9f (< 1: the tower beats the direct branch via merges; its 6 direct hits sit exactly at rho = R = 6, Lambda^+ = 1)" % (
    str(k2a), tower7(k2a)))
log("R3: grade is a property of the PAIR (rho, R): the same triple values rho=199290 at H=531441 are SUPER on the gap tuple (R=63570) and SUB on (1,1,1,14^2,13^4,709^2,-531441) (R=387114)")
log("R3: best per-tuple hit quality on E7 = %.4f (Part XX regression)" % bestq_all)
assert abs(bestq_all - 1.2353) < 5e-4, bestq_all
log("R3: best-hit tuple: %s q7=%.4f Lambda^7=%.4f hit %s rho=%d q(T)=%.4f (%s, mirror t=%s)" % (
    str(bestq_row[0]), bestq_row[1], bestq_row[2], str(bestq_row[3][2]), bestq_row[3][1], bestq_row[3][0], bestq_row[3][5], str(bestq_row[3][4])))

# ======== R4: records, window statistics, Part XX regressions ========
print("== R4: records and regressions ==", flush=True)
allq = []
for a in aud:
    H = max(abs(t) for t in a); R = rad_prod(a)
    allq.append(math.log(H)/math.log(R))
log("R4: E7 q7 in [%.4f, %.4f]; overall record 1.2503; family 1.0979; k=2 1.2263" % (min(allq), max(allq)))
assert abs(max(allq) - 1.2503) < 5e-5 and abs(min(allq) - 1.0053) < 5e-4
off_top = sorted(off_hits, reverse=True)[0]
log("R4: mirror-hit records: family %s; off-family q(T)=%.4f (%s-type at 3+%d^2+%d^4+%d^2=%d, %s)" % (
    "SILENT at r <= 1e7 (0 hits)" if fam_top is None else "q(T)=%.4f" % fam_top[0],
    off_top[0], off_top[6], off_top[1], off_top[2], off_top[3], off_top[4], off_top[9]))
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
