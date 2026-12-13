import math, itertools, random, time, signal
from array import array
T0 = time.time()
def log(msg):
    print(f"[{time.time()-T0:7.1f}s] {msg}", flush=True)
log("Part XVI verifier start")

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

log("self-test: radx vs rad_big (200 values in (1e7,1e8)), pfactor2 vs pfactor_fast (300 small + 30 structured)")
random.seed(16)
for _ in range(200):
    n = random.randrange(10**7+3, 10**8, 2)
    assert radx(n) == rad_big(n), n
for _ in range(300):
    n = random.randrange(10**9, 10**12)
    assert pfactor2(n) == pfactor_fast(n), n
for _ in range(30):
    q = random.randrange(3, 5000, 2)
    assert pfactor2(q**4+2) == pfactor_fast(q**4+2), q
log("self-test passed")

# ======== R1: k=1 census r <= 1e8, three sub-cases, regression at 1e7 ========
print("== R1: k=1 census r <= 1e8 (regression at 1e7) ==", flush=True)
LIM = 10**8
def census_k1_16(sumconst, plo, qlo, both_odd, tag, n6=False, n5=False):
    sols7 = sols8 = 0
    qbig7 = []; qbig8 = []; viol7 = []; viol8 = []
    samples = []
    sfail = 0; stot = 0; g3pos = g4pos = 0
    stot5 = 0; hitA = hitB = hitE1 = hitE2 = hitC = 0; sit_members = []
    qmax = 2
    while qmax**4 <= LIM: qmax += 1
    for q in range(qlo, qmax):
        if both_odd and q % 2 == 0: continue
        q4 = q**4
        if q4 + sumconst > LIM: continue
        pmax = math.isqrt(LIM - sumconst - q4)
        for p in range(plo, pmax+1):
            if both_odd:
                if p % 2 == 0: continue
            elif (p % 2) == (q % 2): continue
            if igcd(p, q) != 1: continue
            r = sumconst + p*p + q4
            if igcd(p, r) != 1 or igcd(q, r) != 1: continue
            if is_pp(r): continue
            rp = radx(p); rq = radx(q); rr = radx(r)
            R = rp*rq*rr
            qflag = R < r
            rm1 = radx(r-1)
            okc = rr*rm1*rm1 >= rp*rq*r
            if r <= 10**7: sols7 += 1
            sols8 += 1
            if qflag:
                qn = math.log(r)/math.log(R)
                rec = (p, q, r, qn)
                if r <= 10**7:
                    qbig7.append(rec)
                    if not okc: viol7.append(rec)
                else:
                    qbig8.append(rec)
                    if not okc: viol8.append(rec)
            elif not okc:
                rec = (p, q, r, math.log(r)/math.log(R))
                if r <= 10**7: viol7.append(rec)
                else: viol8.append(rec)
            if sols8 % 200 == 0: samples.append((p, q, r))
            if n5:
                stot5 += 1
                fA = rm1*rr < r
                if r % 2 == 1:
                    fB = 2*radx(r-2)*rr < r
                else:
                    fB = radx((r-2)//2)*radx(r//2) < r//2
                fE1 = rp*radx(2+q4)*rr < r
                fE2 = rq*radx(2+p*p)*rr < r
                gc = igcd(p*p+1, q4+1)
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
    print(f"{tag}: solutions r<=1e7 = {sols7} (Part XIII: see regression), r<=1e8 = {sols8}")
    print(f"{tag}: q>1 at 1e7 = {len(qbig7)}: {[(p,q,r,round(qn,4)) for (p,q,r,qn) in qbig7]}")
    print(f"{tag}: criterion violations at 1e7 = {len(viol7)}: {[(p,q,r,round(qn,4)) for (p,q,r,qn) in viol7]}")
    print(f"{tag}: q>1 in (1e7,1e8] = {len(qbig8)}; violations in (1e7,1e8] = {len(viol8)}")
    print(f"{tag}: new exceptionals (1e7,1e8]: {[(p,q,r,round(qn,4)) for (p,q,r,qn) in qbig8]}")
    if n6:
        print(f"{tag}: type-III silence checks = {stot} members x 4 inequalities, failures = {sfail} (predict 0)")
        print(f"{tag}: members with g3=gcd(p^2+2,q^4+1)>1: {g3pos}; with g4=gcd(p^2+1,q^4+2)>1: {g4pos}")
    if n5:
        print(f"{tag}: sitting silence checks = {stot5} members x 5 inequalities (A,B,E1,E2,C)")
        print(f"{tag}: inequality failures: A(aux)={hitA} B={hitB} E1={hitE1} E2={hitE2} C={hitC}; "
              f"members with >=1 sitting hit: {len(sit_members)}")
        print(f"{tag}: sitting-hit members (first 20): {sit_members[:20]}")
    sf7 = sum(1 for (p,q,r,qn) in qbig7 if squarefree_s(r)); sf8 = sum(1 for (p,q,r,qn) in qbig8 if squarefree_s(r))
    print(f"{tag}: q>1 members with squarefree r (Thm 60.1 forbids): {sf7} at 1e7, {sf8} in (1e7,1e8]")
    return samples, qbig7, qbig8, viol7, viol8
sam_ab, qb7_ab, qb8_ab, v7_ab, v8_ab = census_k1_16(2, 2, 2, False, "n=5 (alpha)+(beta)", n5=True)
sam_g,  qb7_g,  qb8_g,  v7_g,  v8_g  = census_k1_16(2, 3, 3, True,  "n=5 (gamma1)", n5=True)
sam_6,  qb7_6,  qb8_6,  v7_6,  v8_6  = census_k1_16(3, 3, 3, True,  "n=6 k=1", n6=True)
# ======== R2: family inventory verification (Thm 78.1 / Thm 79.1) ========
print("== R2: inventory samples: n=5 expect 30 triples/III=0; n=6 expect 42 triples/III=24 ==", flush=True)
inv_fail = 0; inv_n = 0
def check_inventory(tup, expect_len, expect_III, expect_ms, tag):
    global inv_fail, inv_n
    inv_n += 1
    ri = partition_reps_n(tup); rm = merge_reps(tup)
    cnt = {'I': 0, 'II': 0, 'III': 0}
    tri = set()
    tr_list = full_triples(tup)
    for t in tr_list:
        ts = tuple(sorted(t)); tri.add(ts)
        typ = 'I' if ts in ri else ('II' if ts in rm else 'III')
        cnt[typ] += 1
    ok = (len(tr_list) == expect_len and cnt['III'] == expect_III and sum(cnt.values()) == expect_len)
    for (a, b, c) in expect_ms:
        if tuple(sorted((a, b, c))) not in tri: ok = False
        if tuple(sorted((-a, -b, -c))) not in tri: ok = False
    if not ok:
        inv_fail += 1
        print(f"  INVENTORY FAIL {tag}: tup={tup} |tri_list|={len(tr_list)} |tri_set|={len(tri)} cnt={cnt}")
    return cnt
def expected_ms_n5(p, q, h):
    return [(1, h-1, -h), (2, h-2, -h), (p*p, h-p*p, -h), (q**4, h-q**4, -h), (p*p+1, q**4+1, -h)]
def expected_ms_n6(p, q, h):
    return [(1, h-1, -h), (2, h-2, -h), (3, p*p+q**4, -h), (p*p, q**4+3, -h),
            (q**4, p*p+3, -h), (p*p+2, q**4+1, -h), (p*p+1, q**4+2, -h)]
n5_samples = sam_ab[::max(1, len(sam_ab)//900)] + sam_g[::max(1, len(sam_g)//900)]
cntI5 = cntII5 = 0
for (p, q, r) in n5_samples:
    c = check_inventory((1, 1, p*p, q**4, -r), 30, 0, expected_ms_n5(p, q, r), "n5 k=1")
    cntI5 += c['I']; cntII5 += c['II']
n6_samples = sam_6[::max(1, len(sam_6)//900)]
cntI6 = cntII6 = cntIII6 = 0
for (p, q, r) in n6_samples:
    c = check_inventory((1, 1, 1, p*p, q**4, -r), 42, 24, expected_ms_n6(p, q, r), "n6 k=1")
    cntI6 += c['I']; cntII6 += c['II']; cntIII6 += c['III']
k3n5 = [(485, 16, 67), (20816, 119, 859)]
for (p, q, r) in k3n5:
    assert 2 + p*p + q**4 == r**3
    check_inventory((1, 1, p*p, q**4, -(r**3)), 30, 0, expected_ms_n5(p, q, r**3), "n5 k=3")
k2n6 = [(951, 25, 109, 3), (5857, 125, 653, 3), (94109, 25, 2069, 3), (784575, 151, 8509, 3), (281, 37, 5, 9)]
for (p, q, r, k) in k2n6:
    assert 3 + p*p + q**4 == r**k
    c = check_inventory((1, 1, 1, p*p, q**4, -(r**k)), 42, 24, expected_ms_n6(p, q, r**k), "n6 k>=2")
    cntI6 += c['I']; cntII6 += c['II']; cntIII6 += c['III']
QG2S = 400
g2s = []
for q in range(3, QG2S+1, 2):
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
        if pc and nd: g2s.append((p, q, r))
for (p, q, r) in g2s[::max(1, len(g2s)//150)]:
    check_inventory((1, 1, p*p, q**4, -(r*r)), 30, 0, expected_ms_n5(p, q, r*r), "n5 k=2")
print(f"inventory samples: n=5 checked (k=1 sample {len(n5_samples)}, k=2 sample {min(len(g2s),150)}, k=3 {len(k3n5)}), "
      f"n=6 checked (k=1 sample {len(n6_samples)}, k>=2 {len(k2n6)}); failures = {inv_fail} (predict 0)")
print(f"n=5 type aggregate over samples: I={cntI5} II={cntII5} III=0")
print(f"n=6 type aggregate over samples: I={cntI6} II={cntII6} III={cntIII6}")
log("R2 complete")

# ======== R3: DEEP audits of new k=1 exceptionals in (1e7, 1e8] ========
print("== R3: DEEP audits of new k=1 exceptionals (1e7,1e8] ==", flush=True)
new_exc = ([((1, 1, p*p, q**4, -r), f"n5 a+b 2+{p}^2+{q}^4={r}") for (p, q, r, qn) in qb8_ab] +
           [((1, 1, p*p, q**4, -r), f"n5 g1 2+{p}^2+{q}^4={r}") for (p, q, r, qn) in qb8_g] +
           [((1, 1, 1, p*p, q**4, -r), f"n6 3+{p}^2+{q}^4={r}") for (p, q, r, qn) in qb8_6])
print(f"new exceptionals to DEEP-audit: {len(new_exc)}")
hit_tot = 0
for i, (tup, fam) in enumerate(new_exc):
    cnt, cop, hits, best3 = audit_tuple(tup)
    hit_tot += sum(hits.values())
    H = max(abs(t) for t in tup)
    cache = {}; R = 1
    for t in tup: R *= RR(t, cache)
    qn = math.log(H)/math.log(R)
    tr = full_triples(tup)
    cache2 = {}
    Lmin = min(lam(t, R, cache2) for t in tr)
    eps = Lmin - 1
    print(f"  [{i+1}] {fam}: qn={qn:.4f} Lambda={Lmin:.4f} eps={eps:.4f} (qn-1)/2={(qn-1)/2:.4f} "
          f"DEEP={eps >= (qn-1)/2} triples={sum(cnt.values())} III={cnt['III']} hits={sum(hits.values())}")
print(f"R3: sitting abc hits over {len(new_exc)} new exceptionals: {hit_tot} (predict 0); "
      f"cumulative sitting-audited exceptionals: 78 + {len(new_exc)}")
log("R3 complete")

# ======== R4: (gamma2) census q <= 1e6, streaming (WP-17 next horizon) ========
print("== R4: (gamma2) census q <= 1000000 (streaming) ==", flush=True)
QMAX = 10**6
HORIZONS = [9999, 31623, 100000, 316228, 500000]
cnt_h = {h: None for h in HORIZONS}
dcnt_h = {h: None for h in HORIZONS}
skp_h = {h: None for h in HORIZONS}
tot = 0; d19 = {1: 0, 3: 0, 9: 0}
qbig4 = []; cand_fail = 0; qskip = []
t_q = time.time()
for q in range(3, QMAX+1, 2):
    for h in HORIZONS:
        if cnt_h[h] is None and q > h:
            cnt_h[h] = tot; dcnt_h[h] = dict(d19); skp_h[h] = len(qskip)
            log(f"horizon q<={h}: members={tot} d1/3/9={dcnt_h[h]} skips={skp_h[h]}")
    signal.alarm(30)
    try:
        M = q**4 + 2
        fac = pfactor2(M)
        qf = prime_factors_small(q)
        for d in unitary_divisors(fac):
            e = M // d
            if d >= e: continue
            p = (e - d)//2; r = (e + d)//2
            if p < 3: continue
            d2 = d*d
            bad = False
            for t in qf:
                m = d2 % t
                if m == 2 % t or m == (t - 2) % t: bad = True; break
            if bad: continue
            if igcd(p, q) != 1 or igcd(p, r) != 1 or igcd(q, r) != 1 or 2 + p*p + q**4 != r*r:
                cand_fail += 1
                continue
            if r % 4 != 2:
                cand_fail += 1
                continue
            tot += 1
            if d in d19: d19[d] += 1
            rp = radx(p); rq = rad_s(q); rr = radx(r)
            R = rp*rq*rr
            if R < r*r:
                rs1 = radx(r-1); rs2 = radx(r+1)
                okc = rr*(rs1*rs2)*(rs1*rs2) >= rp*rq*r*r
                q5 = math.log(r*r)/math.log(R)
                qbig4.append((p, q, r, d, q5, okc))
    except QTimeout:
        qskip.append(q)
    finally:
        signal.alarm(0)
    if q % 25000 == 1:
        el = time.time() - t_q
        log(f"  q = {q} ... members={tot} qbig={len(qbig4)} skips={len(qskip)} ({el/q*1e6:.1f} us/q)")
log(f"R4 census done: {tot} members; candidate failures: {cand_fail} (predict 0); q-values skipped at 30s cap: {len(qskip)} {qskip[:10]}")
print(f"members q<=9999: {cnt_h[9999]} (Part XIII: 21747, skips {skp_h[9999]})")
print(f"members q<=31623: {cnt_h[31623]} (Part XIV: 76439, skips {skp_h[31623]})")
print(f"members q<=1e5: {cnt_h[100000]} (Part XV: 267162, skips {skp_h[100000]})")
print(f"members q<=316228: {cnt_h[316228]} (skips {skp_h[316228]})")
print(f"members q<=5e5: {cnt_h[500000]} (skips {skp_h[500000]})")
print(f"members q<={QMAX}: {tot} (skips {len(qskip)})")
print(f"d=1 strand: {dcnt_h[31623][1]} at 31623 (Part XIV: 10540), {dcnt_h[100000][1]} at 1e5, {d19[1]} at 1e6")
print(f"d=3 strand: {dcnt_h[31623][3]} at 31623 (Part XIV: 5474), {dcnt_h[100000][3]} at 1e5, {d19[3]} at 1e6")
print("-- strand predictions (Thm 74.1) at q <= 1e6 vs census --")
for d0 in (1, 3, 9):
    fac0 = pfactor_fast(d0)
    forbid = set()
    for w in (d0*d0 - 2, d0*d0 + 2):
        forbid |= set(pfactor_fast(w).keys())
    pred = 0
    for q in range(3, QMAX+1, 2):
        M = q**4 + 2
        if d0*d0 >= M: continue
        if any(q % t == 0 for t in forbid): continue
        if any(vp(M, p) != e for p, e in fac0.items()): continue
        if (M//d0 - d0)//2 < 3: continue
        pred += 1
    act = d19[d0]
    print(f"  d={d0}: predicted {pred} vs census {act} : {'MATCH' if pred == act else 'MISMATCH'}")
qbig4.sort(key=lambda t: -t[4])
print(f"q5 > 1 members at q <= {QMAX}: {len(qbig4)} (Part XV: 67 at q <= 1e5); "
      f"criterion violations: {sum(1 for t in qbig4 if not t[5])} (predict 0)")
print("top 12 by q5:")
for (p, q, r, d, q5, okc) in qbig4[:12]:
    print(f"  2 + {p}^2 + {q}^4 = {r}^2 (d={d}): q5={q5:.4f} criterion_ok={okc} r={pfactor2(r)}")
rec = qbig4[0][4] if qbig4 else 0
print(f"record watch: max q5 = {rec:.4f} vs Part XII record 1.1212 (2+239^2+169^4=28562^2): {'record stands' if rec <= 1.1212 else 'NEW RECORD'}")
lj = [t for t in qbig4 if t[0] == 239 and t[1] == 169]
print(f"Ljunggren tuple (239,169) present in census: {len(lj)} (expect 1), q5={lj[0][4]:.4f}" if lj else "Ljunggren tuple MISSING")
log("ALL DONE")
