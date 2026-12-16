import math, itertools, random, time
from array import array
T0 = time.time()
def log(msg):
    print(f"[{time.time()-T0:7.1f}s] {msg}", flush=True)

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

# ======== R1: the k = 2 stratum (Prop 73.1) ========
print("== R1: k = 2 stratum classification (Prop 73.1) ==", flush=True)
def isqrt_sq(v):
    s = math.isqrt(v)
    return s*s == v
cnt_a2 = cnt_b2 = cnt_n6_k2 = 0; cnt_g2_pos = 0
for p in range(3, 1001, 2):
    for q in range(2, 201, 2):
        if isqrt_sq(2 + p*p + q**4): cnt_a2 += 1
for p in range(2, 201, 2):
    for q in range(3, 201, 2):
        if isqrt_sq(2 + p*p + q**4): cnt_b2 += 1
for p in range(3, 201, 2):
    for q in range(3, 201, 2):
        if isqrt_sq(3 + p*p + q**4): cnt_n6_k2 += 1
for p in range(3, 201, 2):
    for q in range(3, 201, 2):
        v = 2 + p*p + q**4
        if isqrt_sq(v) and v % 8 == 4:
            cnt_g2_pos += 1
print(f"(alpha) k=2 squares (p odd, q even, p<=1000, q<=200): {cnt_a2} (Prop 73.1: 0)")
print(f"(beta)  k=2 squares (p even, q odd, p<=200, q<=200): {cnt_b2} (Prop 73.1: 0)")
print(f"n=6     k=2 squares (p,q odd, <=200): {cnt_n6_k2} (Prop 73.1: 0)")
print(f"(gamma2) k=2 squares with r = 2 mod 4 (positive control): {cnt_g2_pos} (> 0 expected)")

# ======== R2: (gamma2) census q <= 31623 + strand theory (Thm 74.1) ========
print("== R2: (gamma2) census q <= 31623 + d0-strand predictions ==", flush=True)
QG2 = 31623
sol = []; dhist = {}; qbig = []; cand_fail = 0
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
        bad = False
        for t in qf:
            m = d2 % t
            if m == 2 % t or m == (t - 2) % t: bad = True; break
        if bad: continue
        if igcd(p, q) != 1 or igcd(p, r) != 1 or igcd(q, r) != 1 or 2 + p*p + q**4 != r*r:
            cand_fail += 1
            continue
        if is_pp(r): continue
        tup = (1, 1, p*p, q**4, -(r*r))
        pc, nd = pc_nd(tup)
        if not (pc and nd):
            cand_fail += 1
            continue
        sol.append((p, q, r, d))
        dhist[d] = dhist.get(d, 0) + 1
    if q % 4000 == 1: log(f"  q = {q} ...")
log(f"R2 census done: {len(sol)} members; candidate failures: {cand_fail} (predict 0)")
print(f"members q <= 9999: {sum(1 for t in sol if t[1] <= 9999)} (Part XIV: 21747)")
print(f"members q <= {QG2}: {len(sol)} (Part XIV: 76439)")

def vp(n, p):
    v = 0
    while n % p == 0: n //= p; v += 1
    return v
STRANDS = [1, 3, 9, 11, 19, 27, 33, 43, 57, 73, 89, 99]
print("-- strand predictions (Thm 74.1) vs census --")
strand_ok = True
for d0 in STRANDS:
    fac0 = pfactor_fast(d0)
    forbid = set()
    for w in (d0*d0 - 2, d0*d0 + 2):
        forbid |= set(pfactor_fast(w).keys())
    pred = 0; pp_excl = 0
    for q in range(3, QG2+1, 2):
        M = q**4 + 2
        if d0*d0 >= M: continue
        if any(q % t == 0 for t in forbid): continue
        if any(vp(M, p) != e for p, e in fac0.items()): continue
        e0 = M // d0
        p = (e0 - d0)//2; r = (e0 + d0)//2
        if p < 3: continue
        if is_pp(r): pp_excl += 1; continue
        pred += 1
    act = dhist.get(d0, 0)
    ok = (pred == act)
    strand_ok &= ok
    print(f"  d={d0}: predicted {pred} (is_pp excluded {pp_excl}) vs census {act} : {'MATCH' if ok else 'MISMATCH'}")
print(f"strand theory: {'ALL MATCH' if strand_ok else 'FAILURE'}")
for (p, q, r, d) in sol:
    rp = rad_s(p); rq = rad_s(q); rr = rad_s(r)
    R = rp*rq*rr
    if R < r*r:
        rs1 = rad_s(r-1); rs2 = rad_s(r+1)
        okc = rr*(rs1*rs2)*(rs1*rs2) >= rp*rq*r*r
        q5 = math.log(r*r)/math.log(R)
        qbig.append((p, q, r, d, q5, okc))
print(f"q5 > 1 members at q <= {QG2}: {len(qbig)} (Part XIV: 50); criterion violations: {sum(1 for t in qbig if not t[5])} (predict 0)")
log("R2 complete")

# ======== R3: exceptional audit — all 78 exceptional tuples vs Conjecture 66.2' ========
print("== R3: exceptional-tuple audit (66.2'): type-III hits must be 0 ==", flush=True)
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

exc_all = []
for (p, q, r, d, q5, okc) in qbig:
    exc_all.append(((1, 1, p*p, q**4, -(r*r)), f"(g2) k=2 q={q}"))
s_ab = []; qb_ab = []
s_g = []; qb_g = []
s6 = []; qb6 = []
def census_k1(sumconst, plo, qlo, both_odd, tag, qbig_l):
    LIM = 10**7
    qmax = 2
    while qmax**4 <= LIM: qmax += 1
    for q in range(qlo, qmax):
        if both_odd and q % 2 == 0: continue
        q4 = q**4
        pmax = math.isqrt(LIM - sumconst - q4)
        for p in range(plo, pmax+1):
            if both_odd:
                if p % 2 == 0: continue
            elif (p % 2) == (q % 2): continue
            if igcd(p, q) != 1: continue
            r = sumconst + p*p + q4
            if igcd(p, r) != 1 or igcd(q, r) != 1: continue
            if is_pp(r): continue
            rp = rad_s(p); rq = rad_s(q); rr = rad_s(r)
            if rp*rq*rr < r: qbig_l.append((p, q, r))
census_k1(2, 2, 2, False, "n5 ab", qb_ab)
census_k1(2, 3, 3, True,  "n5 g1", qb_g)
census_k1(3, 3, 3, True,  "n6 k1", qb6)
print(f"k=1 exceptional: n5={len(qb_ab)+len(qb_g)} (Part XIII: 10), n6={len(qb6)} (Part XIII: 11)")
for (p, q, r) in qb_ab + qb_g:
    exc_all.append(((1, 1, p*p, q**4, -r), f"k=1 n5 q={q}"))
for (p, q, r) in qb6:
    exc_all.append(((1, 1, 1, p*p, q**4, -r), f"k=1 n6 q={q}"))
k3n5 = [(1, 1, 485*485, 16**4, -(67**3)), (1, 1, 20816*20816, 119**4, -(859**3))]
k2n6 = [(1, 1, 1, 951**2, 25**4, -(109**3)), (1, 1, 1, 5857**2, 125**4, -(653**3)),
        (1, 1, 1, 94109**2, 25**4, -(2069**3)), (1, 1, 1, 784575**2, 151**4, -(8509**3)),
        (1, 1, 1, 281*281, 37**4, -(5**9))]
for (p, q, r, k) in [(485, 16, 67, 3), (20816, 119, 859, 3)]:
    assert 2 + p*p + q**4 == r**k
for (p, q, r, k) in [(951, 25, 109, 3), (5857, 125, 653, 3), (94109, 25, 2069, 3), (784575, 151, 8509, 3), (281, 37, 5, 9)]:
    assert 3 + p*p + q**4 == r**k
for tup, fam in [(k3n5[0], "k=3 n5 (485,16,67)"), (k3n5[1], "k=3 n5 (20816,119,859)"),
                 (k2n6[0], "n6 109^3"), (k2n6[1], "n6 653^3"), (k2n6[2], "n6 2069^3"),
                 (k2n6[3], "n6 8509^3"), (k2n6[4], "n6 5^9")]:
    exc_all.append((tup, fam))
print(f"total exceptional tuples audited: {len(exc_all)} (expected 78)")
tot3 = 0; totI = 0; totII = 0
for i, (tup, fam) in enumerate(exc_all):
    cnt, cop, hits, best3 = audit_tuple(tup)
    tot3 += hits['III']; totI += hits['I']; totII += hits['II']
    pc, nd = pc_nd(tup)
    H = max(abs(t) for t in tup)
    R = 1
    for m in tup: R *= rad_s(m)
    qn = math.log(H)/math.log(R)
    print(f"  [{i+1:2d}] {fam}: H={H:.3e} qn={qn:.4f} PC={pc} ND={nd} triples={sum(cnt.values())} "
          f"cop(III)={cop['III']} hits I/II/III={hits['I']}/{hits['II']}/{hits['III']} maxq(III)={best3:.4f}")
print(f"TOTAL type-III coprime hits on exceptional tuples: {tot3} (Conjecture 66.2' predicts 0)")
print(f"TOTAL type-I hits: {totI}; type-II hits: {totII}")
log("R3 complete")

# ======== R4: (gamma2) census q <= 1e5 (WP-17a next horizon) ========
print("== R4: (gamma2) census q <= 100000 ==", flush=True)
QMAX = 100000
sol4 = []; dhist4 = {}; qbig4 = []; cand_fail4 = 0
for q in range(3, QMAX+1, 2):
    M = q**4 + 2
    fac = pfactor_fast(M)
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
            cand_fail4 += 1
            continue
        if is_pp(r): continue
        tup = (1, 1, p*p, q**4, -(r*r))
        pc, nd = pc_nd(tup)
        if not (pc and nd):
            cand_fail4 += 1
            continue
        sol4.append((p, q, r, d))
        dhist4[d] = dhist4.get(d, 0) + 1
    if q % 10000 == 1: log(f"  q = {q} ...")
log(f"R4 census done: {len(sol4)} members; candidate failures: {cand_fail4} (predict 0)")
print(f"members q <= 9999: {sum(1 for t in sol4 if t[1] <= 9999)} (expect 21747)")
print(f"members q <= 31623: {sum(1 for t in sol4 if t[1] <= 31623)} (expect 76439)")
print(f"members q <= {QMAX}: {len(sol4)}")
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
        if is_pp((M//d0 + d0)//2): continue
        pred += 1
    print(f"  d={d0} strand at q <= {QMAX}: predicted {pred} vs census {dhist4.get(d0, 0)} : {'MATCH' if pred == dhist4.get(d0, 0) else 'MISMATCH'}")
for (p, q, r, d) in sol4:
    rp = rad_s(p); rq = rad_s(q); rr = rad_s(r)
    R = rp*rq*rr
    if R < r*r:
        rs1 = rad_s(r-1); rs2 = rad_s(r+1)
        okc = rr*(rs1*rs2)*(rs1*rs2) >= rp*rq*r*r
        q5 = math.log(r*r)/math.log(R)
        qbig4.append((p, q, r, d, q5, okc))
qbig4.sort(key=lambda t: -t[4])
print(f"q5 > 1 members at q <= {QMAX}: {len(qbig4)} (Part XIV: 50 at q <= 31623); criterion violations: {sum(1 for t in qbig4 if not t[5])} (predict 0)")
print("top 12 by q5:")
for (p, q, r, d, q5, okc) in qbig4[:12]:
    print(f"  2 + {p}^2 + {q}^4 = {r}^2 (d={d}): q5={q5:.4f} criterion_ok={okc} r={pfactor_fast(r)}")
log("ALL DONE")
