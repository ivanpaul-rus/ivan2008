import math, itertools, random, time, signal
from array import array
T0 = time.time()
def log(msg):
    print(f"[{time.time()-T0:7.1f}s] {msg}", flush=True)
log("Part XVII verifier start")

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


# ======== Part XVII header: title + extended self-test ========
print("== Part XVII: hit-transfer equivalence, full Lambda-audit, strands at new horizons, k=1 census r<=1e9 ==", flush=True)
log("self-test: radx vs rad_big (150 values in (1e8,1e9))")
random.seed(17)
for _ in range(150):
    n = random.randrange(10**8+3, 10**9, 2)
    assert radx(n) == rad_big(n), n
log("self-test passed")

# ======== R1: k=1 census r <= 1e9 (regressions at 1e7 and 1e8) ========
print("== R1: k=1 census r <= 1e9 (regressions at 1e7, 1e8) ==", flush=True)
LIM = 10**9
_rp_cache = {}; _pp2_cache = {}; _pp1_cache = {}; _q_cache = {}
def radx_p(p):
    v = _rp_cache.get(p)
    if v is None:
        v = radx(p); _rp_cache[p] = v
    return v
def radx_pp2(p):
    v = _pp2_cache.get(p)
    if v is None:
        v = radx(2+p*p); _pp2_cache[p] = v
    return v
def radx_pp1(p):
    v = _pp1_cache.get(p)
    if v is None:
        v = radx(p*p+1); _pp1_cache[p] = v
    return v
def radx_q(q):
    v = _q_cache.get(q)
    if v is None:
        v = radx(q); _q_cache[q] = v
    return v

def census_k1_17(sumconst, plo, qlo, both_odd, tag, n6=False, n5=False):
    sols7 = sols8 = sols9 = 0
    qbig7 = []; qbig8 = []; qbig9 = []
    viol7 = []; viol8 = []; viol9 = []
    samples = []
    sfail = 0; stot = 0; g3pos = g4pos = 0
    stot5 = 0; hitA = hitB = hitE1 = hitE2 = hitC = 0; sit_members = []
    qmax = 2
    while qmax**4 <= LIM: qmax += 1
    q4p2c = {}; q4p1c = {}
    for q in range(qlo, qmax):
        if both_odd and q % 2 == 0: continue
        q4 = q**4
        if q4 + sumconst > LIM: continue
        rq = radx_q(q)
        q4p2 = q4p2c.get(q)
        if q4p2 is None:
            q4p2 = radx(2+q4); q4p2c[q] = q4p2
        q4p1 = None
        pmax = math.isqrt(LIM - sumconst - q4)
        for p in range(plo, pmax+1):
            if both_odd:
                if p % 2 == 0: continue
            elif (p % 2) == (q % 2): continue
            if igcd(p, q) != 1: continue
            r = sumconst + p*p + q4
            if igcd(p, r) != 1 or igcd(q, r) != 1: continue
            if is_pp(r): continue
            rp = radx_p(p); rr = radx(r)
            R = rp*rq*rr
            qflag = R < r
            rm1 = radx(r-1)
            okc = rr*rm1*rm1 >= rp*rq*r
            if r <= 10**7: sols7 += 1
            if r <= 10**8: sols8 += 1
            sols9 += 1
            qn = math.log(r)/math.log(R)
            if qflag:
                rec = (p, q, r, qn)
                if r <= 10**7:
                    qbig7.append(rec)
                    if not okc: viol7.append(rec)
                elif r <= 10**8:
                    qbig8.append(rec)
                    if not okc: viol8.append(rec)
                else:
                    qbig9.append(rec)
                    if not okc: viol9.append(rec)
            elif not okc:
                rec = (p, q, r, qn)
                if r <= 10**7: viol7.append(rec)
                elif r <= 10**8: viol8.append(rec)
                else: viol9.append(rec)
            if sols9 % 300 == 0: samples.append((p, q, r))
            if n5:
                stot5 += 1
                fA = rm1*rr < r
                if r % 2 == 1:
                    fB = 2*radx(r-2)*rr < r
                else:
                    fB = radx((r-2)//2)*radx(r//2) < r//2
                fE1 = rp*q4p2*rr < r
                fE2 = rq*radx_pp2(p)*rr < r
                gc = igcd(p*p+1, q4+1)
                if gc == 1:
                    if q4p1 is None:
                        q4p1 = radx(q4+1); q4p1c[q] = q4p1
                    fC = radx_pp1(p)*q4p1*rr < r
                else:
                    fC = gc*radx((p*p+1)//gc)*radx((q4+1)//gc)*radx(r//gc) < r
                hitA += fA; hitB += fB; hitE1 += fE1; hitE2 += fE2; hitC += fC
                if fA or fB or fE1 or fE2 or fC:
                    sit_members.append((p, q, r, 'A' if fA else ('B' if fB else ('E1' if fE1 else ('E2' if fE2 else 'C')))))
            if n6:
                h = r; stot += 1
                if 2*radx(h-2)*rr < h: sfail += 1
                if 3*radx(p*p+q4)*rr < h: sfail += 1
                g3 = igcd(p*p+2, q4+1)
                g4 = igcd(p*p+1, q4+2)
                if g3 > 1: g3pos += 1
                if g4 > 1: g4pos += 1
                if g3*radx((p*p+2)//g3)*radx((q4+1)//g3)*radx(h//g3) < h: sfail += 1
                if g4*radx((p*p+1)//g4)*radx((q4+2)//g4)*radx(h//g4) < h: sfail += 1
    log(f"{tag} done")
    print(f"{tag}: solutions r<=1e7 = {sols7}, r<=1e8 = {sols8} (Part XVI regression), r<=1e9 = {sols9}")
    print(f"{tag}: q>1: at 1e7 = {len(qbig7)}, (1e7,1e8] = {len(qbig8)}, (1e8,1e9] = {len(qbig9)}")
    print(f"{tag}: criterion violations: 1e7 = {len(viol7)}, (1e7,1e8] = {len(viol8)}, (1e8,1e9] = {len(viol9)}")
    print(f"{tag}: new exceptionals (1e8,1e9]: {[(p,q,r,round(qn,4)) for (p,q,r,qn) in qbig9]}")
    if viol9:
        print(f"{tag}: new violations (1e8,1e9] with q>=1: {sum(1 for (p,q,r,qn) in viol9 if qn >= 1)} (predict 0); "
              f"qn range {round(min(qn for (p,q,r,qn) in viol9),4)}..{round(max(qn for (p,q,r,qn) in viol9),4)}")
    if n6:
        print(f"{tag}: type-III silence checks = {stot} members x 4 inequalities, failures = {sfail} (predict 0)")
        print(f"{tag}: members with g3>1: {g3pos}; with g4>1: {g4pos}")
    if n5:
        print(f"{tag}: sitting silence checks = {stot5} members x 5 inequalities (A,B,E1,E2,C)")
        print(f"{tag}: inequality failures: A(aux)={hitA} B={hitB} E1={hitE1} E2={hitE2} C={hitC}; "
              f"members with >=1 sitting hit: {len(sit_members)}")
        print(f"{tag}: sitting-hit members (first 20): {sit_members[:20]}")
    sf9 = sum(1 for (p,q,r,qn) in qbig9 if squarefree_s(r))
    print(f"{tag}: q>1 members with squarefree r in (1e8,1e9] (Thm 60.1 forbids): {sf9}")
    return samples, qbig7, qbig8, qbig9, viol7, viol8, viol9
sam_ab, qb7_ab, qb8_ab, qb9_ab, v7_ab, v8_ab, v9_ab = census_k1_17(2, 2, 2, False, "n=5 (alpha)+(beta)", n5=True)
sam_g,  qb7_g,  qb8_g,  qb9_g,  v7_g,  v8_g,  v9_g  = census_k1_17(2, 3, 3, True,  "n=5 (gamma1)", n5=True)
sam_6,  qb7_6,  qb8_6,  qb9_6,  v7_6,  v8_6,  v9_6  = census_k1_17(3, 3, 3, True,  "n=6 k=1", n6=True)
assert len(qb7_ab) == 7 and len(qb7_g) == 3 and len(qb7_6) == 11, "Part XIII q>1 regression FAILED"
assert len(qb8_ab) == 8 and len(qb8_g) == 1 and len(qb8_6) == 0, "Part XVI q>1 regression FAILED"
assert len(v7_ab) == 5 and len(v7_g) == 6 and len(v7_6) == 6, "Part XIII violation regression FAILED"
assert len(v8_ab) == 4 and len(v8_g) == 4 and len(v8_6) == 7, "Part XVI violation regression FAILED"
assert any(p == 22 and q == 59 for (p, q, r, qn) in qb8_ab), "(22,59) missing from Part XVI regression"
log("R1 complete")

# ======== R2: full Lambda-audit of the exceptional set (all tuples, all k) ========
print("== R2: full Lambda-audit of ALL exceptionals (DEEP census + Manufacture + WP-21) ==", flush=True)
QG2 = 31623
g2s = []
for q in range(3, QG2+1, 2):
    M = q**4 + 2
    fac = pfactor_fast(M)
    qf = prime_factors_small(q)
    for d in unitary_divisors(fac):
        e = M // d
        if d >= e: continue
        p = (e - d)//2; r = (e + d)//2
        if p < 3: continue
        d2 = d*d
        if any(d2 % t in (2 % t, (t-2) % t) for t in qf): continue
        if igcd(p, q) != 1 or igcd(p, r) != 1 or igcd(q, r) != 1 or 2 + p*p + q**4 != r*r: continue
        if is_pp(r): continue
        tup = (1, 1, p*p, q**4, -(r*r))
        pc, nd = pc_nd(tup)
        if not (pc and nd): continue
        R = radx(p)*radx(q)*radx(r)
        if R < r*r: g2s.append((p, q, r))
print(f"(gamma2) k=2 exceptionals regenerated: {len(g2s)} (Part XV: 50)")
assert len(g2s) == 50

k3n5 = [(485, 16, 67), (20816, 119, 859)]
k2n6 = [(951, 25, 109, 3), (5857, 125, 653, 3), (94109, 25, 2069, 3), (784575, 151, 8509, 3), (281, 37, 5, 9)]
exc = []
for (p, q, r, qn) in qb7_ab + qb8_ab + qb9_ab:
    exc.append(((1, 1, p*p, q**4, -r), f"n5 k=1 a+b 2+{p}^2+{q}^4={r}"))
for (p, q, r, qn) in qb7_g + qb8_g + qb9_g:
    exc.append(((1, 1, p*p, q**4, -r), f"n5 k=1 g1 2+{p}^2+{q}^4={r}"))
for (p, q, r, qn) in qb7_6 + qb8_6 + qb9_6:
    exc.append(((1, 1, 1, p*p, q**4, -r), f"n6 k=1 3+{p}^2+{q}^4={r}"))
for (p, q, r) in g2s:
    exc.append(((1, 1, p*p, q**4, -(r*r)), f"n5 k=2 (g2) 2+{p}^2+{q}^4={r}^2"))
for (p, q, r) in k3n5:
    exc.append(((1, 1, p*p, q**4, -(r**3)), f"n5 k=3 2+{p}^2+{q}^4={r}^3"))
for (p, q, r, k) in k2n6:
    exc.append(((1, 1, 1, p*p, q**4, -(r**k)), f"n6 k={k} 3+{p}^2+{q}^4={r}^{k}"))
print(f"exceptional tuples to audit: {len(exc)}")

def rho_direct(t, c):
    x, y, z = t
    g = igcd(igcd(abs(x), abs(y)), abs(z))
    return g * RR(abs(x)//g, c) * RR(abs(y)//g, c) * RR(abs(z)//g, c)

n_deep = 0; nondeep = []; wp21 = {'both0': 0, 'both1': 0, 'mismatch': 0}
superhits = 0; attain = {}
for i, (tup, fam) in enumerate(exc):
    cnt, cop, hits, best3 = audit_tuple(tup)
    H = max(abs(t) for t in tup)
    cache = {}; R = 1
    for t in tup: R *= RR(t, cache)
    qn = math.log(H)/math.log(R)
    tr = full_triples(tup)
    cache2 = {}
    lams = [(lam(t, R, cache2), t) for t in tr]
    Lmin, tmin = min(lams)
    rmin = rho_direct(tmin, cache2)
    grade = 'sub' if rmin < R else ('super' if rmin < H else 'silent')
    if grade == 'super': superhits += 1
    eps = Lmin - 1
    deep = eps >= (qn-1)/2
    nh = sum(hits.values())
    nhprim = sum(1 for t in tr if rho_direct(t, cache2) < H)
    if deep: n_deep += 1
    else: nondeep.append((fam, round(qn,4), round(Lmin,4), nh))
    key = 'both0' if (Lmin >= 1 and nhprim == 0) else ('both1' if (Lmin < 1 and nhprim > 0) else 'mismatch')
    wp21[key] += 1
    ts = tuple(sorted(tmin))
    attain[ts] = attain.get(ts, 0) + 1
    if i < 6 or not deep or nh > 0 or grade != 'silent':
        print(f"  [{i+1}] {fam}: qn={qn:.4f} Lambda={Lmin:.4f} DEEP={deep} grade={grade} "
              f"hits(pairwise)={nh} hits(prim)={nhprim} minrho<R={'Y' if rmin < R else 'N'}")
print(f"R2: audited {len(exc)} exceptionals: DEEP = {n_deep}, non-DEEP = {len(nondeep)}: {nondeep}")
print(f"R2: WP-21 (Lambda<1 <=> primitive sitting hit): both-silent={wp21['both0']} both-hit={wp21['both1']} mismatches={wp21['mismatch']} (predict 0)")
print(f"R2: super-radical hits (R <= minrho < h): {superhits} (predict 0; WP-22)")
print(f"R2: Lambda-attaining multisets (top 6): {sorted(attain.items(), key=lambda kv: -kv[1])[:6]}")
log("R2 complete")

# ======== R3: strand theory (Thm 74.1) at the Part XVI intermediate horizons ========
print("== R3: strand predictions at Q=316228 and Q=5e5 vs Part XVI census snapshots ==", flush=True)
SNAP = {316228: {1: 105408, 3: 54757, 9: 22849}, 500000: {1: 166666, 3: 86581, 9: 36127}}
strand_ok = True
for Q in (316228, 500000):
    for d0 in (1, 3, 9):
        fac0 = pfactor_fast(d0)
        forbid = set()
        for w in (d0*d0 - 2, d0*d0 + 2):
            forbid |= set(pfactor_fast(w).keys())
        pred = 0; ppex = 0
        for q in range(3, Q+1, 2):
            M = q**4 + 2
            if d0*d0 >= M: continue
            if any(q % t == 0 for t in forbid): continue
            if any(vp(M, p) != e for p, e in fac0.items()): continue
            if (M//d0 - d0)//2 < 3: continue
            r = (M + d0*d0)//(2*d0)
            if is_pp(r): ppex += 1; continue
            pred += 1
        act = SNAP[Q][d0]
        ok = (pred == act)
        strand_ok &= ok
        print(f"  Q={Q} d={d0}: predicted {pred} (is_pp excluded {ppex}) vs census {act} : {'MATCH' if ok else 'MISMATCH'}")
print(f"strand theory at intermediate horizons: {'ALL MATCH (6/6)' if strand_ok else 'FAILURE'}")
print("-- forward predictions at Q=1e6 (strands not yet census-tracked) --")
for d0 in (11, 19, 27, 33):
    fac0 = pfactor_fast(d0)
    forbid = set()
    for w in (d0*d0 - 2, d0*d0 + 2):
        forbid |= set(pfactor_fast(w).keys())
    pred = 0
    for q in range(3, 10**6+1, 2):
        M = q**4 + 2
        if d0*d0 >= M: continue
        if any(q % t == 0 for t in forbid): continue
        if any(vp(M, p) != e for p, e in fac0.items()): continue
        if (M//d0 - d0)//2 < 3: continue
        pred += 1
    print(f"  Q=1e6 d={d0}: predicted {pred}")
log("R3 complete")

# ======== R4: closed-form transfer constants vs brute (Thm 84.1 verification) ========
print("== R4: closed-form rho' formulas vs direct computation on family samples ==", flush=True)
def rho_formulas_n5(p, q, h):
    rq = radx(q); rp = radx(p); rr = radx(h)
    out = {}
    out['A'] = radx(h-1)*rr
    if h % 2 == 1: out['B'] = 2*radx(h-2)*rr
    else: out['B'] = 2*radx((h-2)//2)*radx(h//2)
    out['E1'] = rp*radx(q**4+2)*rr
    out['E2'] = rq*radx(p*p+2)*rr
    gc = igcd(p*p+1, q**4+1)
    out['C'] = gc*radx((p*p+1)//gc)*radx((q**4+1)//gc)*radx(h//gc)
    return out
def rho_formulas_n6(p, q, h):
    rq = radx(q); rp = radx(p); rr = radx(h)
    out = {}
    out['M1'] = radx(h-1)*rr
    out['M2'] = rp*radx(q**4+3)*rr
    out['M3'] = rq*radx(p*p+3)*rr
    out['M4'] = 2*radx(h-2)*rr
    out['M5'] = 3*radx(p*p+q**4)*rr
    g3 = igcd(p*p+2, q**4+1)
    out['M6'] = g3*radx((p*p+2)//g3)*radx((q**4+1)//g3)*radx(h//g3)
    g4 = igcd(p*p+1, q**4+2)
    out['M7'] = g4*radx((p*p+1)//g4)*radx((q**4+2)//g4)*radx(h//g4)
    return out
cf_fail = 0; cf_n = 0; superrad = 0
def check_formulas(tup, forms, tag):
    global cf_fail, cf_n, superrad
    cf_n += 1
    H = max(abs(t) for t in tup)
    cache = {}; R = 1
    for t in tup: R *= RR(t, cache)
    tr = full_triples(tup)
    cache2 = {}
    lam_brute = min(lam(t, R, cache2) for t in tr)
    lam_form = min(math.log(v)/math.log(R) for v in forms.values())
    if abs(lam_brute - lam_form) > 1e-9 + 1e-12*abs(lam_form):
        cf_fail += 1
        print(f"  LAMBDA FAIL {tag}: brute={lam_brute:.6f} form={lam_form:.6f}")
    m = min(forms.values())
    if R <= m < H: superrad += 1
n5s = sam_ab[::max(1, len(sam_ab)//500)] + sam_g[::max(1, len(sam_g)//500)]
e2check_fail = 0
for (p, q, r) in n5s:
    check_formulas((1, 1, p*p, q**4, -r), rho_formulas_n5(p, q, r), f"n5 k=1 ({p},{q})")
    rp = radx_p(p); rq = radx_q(q); rr = radx(r)
    if (radx_pp2(p) < rp) != (math.log(rq*radx_pp2(p)*rr) < math.log(rq*rp*rr)):
        e2check_fail += 1
n6s = sam_6[::max(1, len(sam_6)//500)]
for (p, q, r) in n6s:
    check_formulas((1, 1, 1, p*p, q**4, -r), rho_formulas_n6(p, q, r), f"n6 k=1 ({p},{q})")
for (p, q, r) in g2s:
    check_formulas((1, 1, p*p, q**4, -(r*r)), rho_formulas_n5(p, q, r*r), f"n5 k=2 ({p},{q})")
for (p, q, r) in k3n5:
    check_formulas((1, 1, p*p, q**4, -(r**3)), rho_formulas_n5(p, q, r**3), f"n5 k=3 ({p},{q})")
for (p, q, r, k) in k2n6:
    check_formulas((1, 1, 1, p*p, q**4, -(r**k)), rho_formulas_n6(p, q, r**k), f"n6 k={k} ({p},{q})")
print(f"R4: closed-form Lambda verified on {cf_n} family tuples: failures = {cf_fail} (predict 0)")
print(f"R4: lambda(E2)<1 <=> rad(p^2+2)<rad(p) on {len(n5s)} n=5 samples: failures = {e2check_fail} (predict 0)")
print(f"R4: super-radical hits (R <= min rho' < h) over samples: {superrad} (predict 0)")
tup = (1, 1, 22*22, 59**4, -12117847)
cache = {}; R = 1
for t in tup: R *= RR(t, cache)
tr = full_triples(tup); cache2 = {}
Lm = min(lam(t, R, cache2) for t in tr)
rhoE2 = rad_s(59)*rad_s(486)*radx(12117847)
print(f"R4 control (22,59): Lambda={Lm:.4f} (expect 0.9055), rho'(E2)={rhoE2} (expect 255234), "
      f"R={R} (expect 935858), hit={rhoE2 < 12117847}, sub-radical={rhoE2 < R}")
fA = radx(3176524-1)*radx(3176524) < 3176524
print(f"R4 control (1501,31) h=3176524: A-inequality fails = {fA} (expect True)")
log("ALL DONE")
