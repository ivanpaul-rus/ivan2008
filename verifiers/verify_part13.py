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
def squarefree_s(m): return rad_s(m) == abs(m)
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
def divisors_from(fac):
    divs = [1]
    for pp, e in fac.items():
        divs = [d * pp**j for d in divs for j in range(e+1)]
    return sorted(divs)

# ============ R1: (gamma2) k=2 census scaled to q <= 9999 (WP-17a) ============
print("== R1: (gamma2) census via (r-p)(r+p) = q^4+2, q <= 9999 ==", flush=True)
QG2 = 9999
sol_g2 = []; qbig_g2 = []; viol_g2 = []
d1_count = 0; d1_qbig = 0; d1_list_max = []
for q in range(3, QG2+1, 2):
    M = q**4 + 2
    divs = divisors_from(pfactor_fast(M))
    for d in divs:
        if d*d > M: continue
        e = M // d
        if (d + e) % 4 != 0: continue
        p = (e - d)//2; r = (d + e)//2
        if p < 3: continue
        if igcd(p, q) != 1 or igcd(p, r) != 1 or igcd(q, r) != 1: continue
        if is_pp(r): continue
        if 2 + p*p + q**4 != r*r: continue
        tup = (1, 1, p*p, q**4, -(r*r))
        pc, nd = pc_nd(tup)
        if not (pc and nd): continue
        sol_g2.append((p, q, r))
        rp = rad_s(p); rq = rad_s(q); rr = rad_s(r)
        R = rp*rq*rr
        s = r//2
        q5flag = R < r*r
        rs1 = rad_s(r-1); rs2 = rad_s(r+1)
        okc = rr*(rs1*rs2)*(rs1*rs2) >= rp*rq*r*r
        if r - p == 1:
            d1_count += 1
            if q5flag: d1_qbig += 1
        if q5flag:
            qbig_g2.append((p, q, r))
            if not okc: viol_g2.append((p, q, r))
        elif not okc:
            viol_g2.append((p, q, r))
log(f"R1 factorization phase done")
print(f"(gamma2) members (q<={QG2}): {len(sol_g2)}; d=1 identity family: {d1_count} (expect ~3333), with q5>1: {d1_qbig}")
print(f"(gamma2) q5>1 = {len(qbig_g2)}")
for (p, q, r) in qbig_g2:
    rr = rad_s(r); rp = rad_s(p); rq = rad_s(q)
    q5 = math.log(r*r)/math.log(rp*rq*rr)
    s = r//2
    print(f"  2 + {p}^2 + {q}^4 = {r}^2: q5={q5:.4f} rad(p)rad(q)={rp*rq} rad(s)={rad_s(s)} "
          f"collapse_eq_check={rp*rq*rad_s(s) < 2*s*s} r={'squarefree' if squarefree_s(r) else pfactor_fast(r)} d1={r-p==1}")
print(f"(gamma2) criterion violations = {len(viol_g2)} (first 20): {[(p,q,r,round(math.log(r*r)/math.log(rad_s(p)*rad_s(q)*rad_s(r)),4)) for (p,q,r) in viol_g2[:20]]}")
DEEP_RMAX = 10**7
small_qbig = [t for t in qbig_g2 if t[2] <= DEEP_RMAX]
deferred = [t for t in qbig_g2 if t[2] > DEEP_RMAX]
print(f"(gamma2) q5>1 with r <= {DEEP_RMAX}: {len(small_qbig)} (full DEEP audit below); deferred r > {DEEP_RMAX}: {len(deferred)}")
for (p, q, r) in small_qbig:
    H = r*r
    tup = (1, 1, p*p, q**4, -H)
    cache = {}; R = 1
    for t in tup: R *= RR(t, cache)
    tr = full_triples(tup)
    cache2 = {}
    L = min(lam(t, R, cache2) for t in tr)
    eps = L - 1
    q5 = math.log(H)/math.log(R)
    print(f"  DEEP 2 + {p}^2 + {q}^4 = {r}^2: q5={q5:.4f} Lambda={L:.4f} eps={eps:.4f} (q5-1)/2={(q5-1)/2:.4f} DEEP={eps >= (q5-1)/2}")

# ============ R2: k=1 census, r <= 1e7, all sub-cases, n=5 and n=6 (WP-17b) ============
print("== R2: k=1 census, r <= 1e7, all sub-cases ==", flush=True)
LIM = 10**7
def audit_k1(sumconst, plo, qlo, both_odd, tag):
    sols = []; qbig = []; viol = []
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
            R = rp*rq*rr
            qflag = R < r
            okc = rr*rad_s(r-1)*rad_s(r-1) >= rp*rq*r
            sols.append((p, q, r))
            if qflag:
                qn = math.log(r)/math.log(R)
                qbig.append((p, q, r, qn))
                if not okc: viol.append((p, q, r, qn))
            elif not okc:
                viol.append((p, q, r, math.log(r)/math.log(R)))
    log(f"{tag} done")
    print(f"{tag}: solutions = {len(sols)}; q>1 = {len(qbig)}: {[(p,q,r,round(qn,4)) for (p,q,r,qn) in qbig]}")
    print(f"{tag}: criterion violations = {len(viol)}: {[(p,q,r,round(qn,4)) for (p,q,r,qn) in viol]}")
    sf_bad = [t for t in qbig if squarefree_s(t[2])]
    print(f"{tag}: q>1 members with squarefree r (Thm 60.1 forbids): {len(sf_bad)}")
    return sols, qbig, viol
s_ab, qb_ab, v_ab = audit_k1(2, 2, 2, False, "n=5 (alpha)+(beta)")
s_g, qb_g, v_g = audit_k1(2, 3, 3, True,  "n=5 (gamma1) p,q odd")
def audit_k1_n6():
    sols_l = []; qbig = []; viol = []
    qmax = 2
    while qmax**4 <= LIM: qmax += 1
    for q in range(3, qmax, 2):
        q4 = q**4
        pmax = math.isqrt(LIM - 3 - q4)
        for p in range(3, pmax+1, 2):
            if igcd(p, q) != 1: continue
            r = 3 + p*p + q4
            if igcd(p, r) != 1 or igcd(q, r) != 1: continue
            if is_pp(r): continue
            rp = rad_s(p); rq = rad_s(q); rr = rad_s(r)
            R = rp*rq*rr
            qflag = R < r
            okc = rr*rad_s(r-1)*rad_s(r-1) >= rp*rq*r
            sols_l.append((p, q, r))
            if qflag:
                qn = math.log(r)/math.log(R)
                qbig.append((p, q, r, qn))
                if not okc: viol.append((p, q, r, qn))
            elif not okc:
                viol.append((p, q, r, math.log(r)/math.log(R)))
    log("n=6 k=1 done")
    print(f"n=6 k=1: solutions = {len(sols_l)}; q>1 = {len(qbig)}: {[(p,q,r,round(qn,4)) for (p,q,r,qn) in qbig]}")
    print(f"n=6 k=1: criterion violations = {len(viol)}: {[(p,q,r,round(qn,4)) for (p,q,r,qn) in viol]}")
    return sols_l, qbig
s6k1, qb6k1 = audit_k1_n6()

print("== R2b: DEEP audits of all q>1 k=1 members (r <= 1e7) ==")
def deep_audit(p, q, r, n):
    tup = (1, 1, p*p, q**4, -r) if n == 5 else (1, 1, 1, p*p, q**4, -r)
    H = max(abs(t) for t in tup)
    cache = {}; R = 1
    for t in tup: R *= RR(t, cache)
    qn = math.log(H)/math.log(R)
    tr = full_triples(tup)
    cache2 = {}
    L = min(lam(t, R, cache2) for t in tr)
    eps = L - 1
    print(f"  n={n}: {sumconst[n]} + {p}^2 + {q}^4 = {r}: r = {pfactor_fast(r)}; q={qn:.4f} Lambda={L:.4f} eps={eps:.4f} (q-1)/2={(qn-1)/2:.4f} DEEP={eps >= (qn-1)/2}")
sumconst = {5: 2, 6: 3}
for (p, q, r, qn) in qb_ab: deep_audit(p, q, r, 5)
for (p, q, r, qn) in qb_g: deep_audit(p, q, r, 5)
for (p, q, r, qn) in qb6k1: deep_audit(p, q, r, 6)

# ============ R3: type-I inversion at |t|,|s| <= 256, top 6 hits (WP-17c) ============
print("== R3: inverse manufacture, top 6 hits, |t|,|s| <= 256 ==", flush=True)
N = 10**6; K = 100
A = [n for n in range(2, N+1) if rad(n) <= K]
hits = []
ra = {n: rad(n) for n in A}
for i, a in enumerate(A):
    for b in A[i+1:]:
        c = a + b
        if c > N: break
        if igcd(a, b) != 1: continue
        rc = rad(c)
        qq = math.log(c)/math.log(ra[a]*ra[b]*rc)
        if qq > 1.25: hits.append((a, b, -c, qq))
hits.sort(key=lambda h: -h[3])
print(f"hits recomputed: {len(hits)}; top 6: {[(a,b,round(qq,4)) for (a,b,c,qq) in hits[:6]]}")
top = hits[:6]
TMAX = 256
cand = 0; adm = set(); exc = []; q5s = []
for (x, y, z, qq) in top:
    vals = (x, y, z)
    hT = max(abs(v) for v in vals)
    for ei in range(3):
        others = [vals[m] for m in range(3) if m != ei]
        for sgn in (1, -1):
            e = sgn*vals[ei]
            for order in (0, 1):
                c1v = sgn*others[order]; c2v = sgn*others[1-order]
                for t in range(-TMAX, TMAX+1):
                    if t == 0 or c1v - t == 0: continue
                    for s in range(-TMAX, TMAX+1):
                        if s == 0 or c2v - s == 0: continue
                        tup = (e, c1v - t, t, c2v - s, s)
                        cand += 1
                        pc, nd = pc_nd(tup)
                        if not (pc and nd): continue
                        H = max(abs(m) for m in tup)
                        if H > hT: continue
                        key = tuple(sorted(tup))
                        if key in adm: continue
                        adm.add(key)
                        R = 1
                        for m in tup: R *= rad(m)
                        q5 = math.log(H)/math.log(R)
                        q5s.append(q5)
                        if q5 > 1: exc.append((tup, qq, q5))
log("R3 inversion scan done")
print(f"candidates: {cand}; distinct PC+ND+usable: {len(adm)}; q5>1: {len(exc)}")
print(f"max embedded q5: {max(q5s):.4f}" if q5s else "no admissible embeddings")
for (tup, qq, q5) in exc[:10]:
    print(f"  EMBEDDED EXCEPTIONAL: {tup} from hit q={qq:.4f}: q5={q5:.4f}")

# ============ R4: radical-collapse dichotomy checks (Thm 62.1/62.2) ============
print("== R4: radical-collapse dichotomy: exact equivalence check on all k=1 members ==")
mism = 0; checked = 0
for (p, q, r) in s_ab + s_g + s6k1:
    rp = rad_s(p); rq = rad_s(q); rr = rad_s(r)
    core_form = rp*rq < r//rr
    int_form = rp*rq*rr < r
    float_form = math.log(r)/math.log(rp*rq*rr) > 1
    checked += 1
    if core_form != int_form or int_form != float_form: mism += 1
print(f"members checked: {checked}; mismatches (core form vs R < r vs float q>1): {mism} (expect 0)")
print("tightness: r/rad(r) vs rad(p)rad(q) for all q>1 k=1 members:")
for (p, q, r, qn) in qb_ab + qb_g + qb6k1:
    rp = rad_s(p); rq = rad_s(q); rr = rad_s(r)
    core = r//rr
    print(f"  ({p},{q},{r}): q={qn:.4f} core={core} pair_radical={rp*rq} margin={core/(rp*rq):.3f} p powerful={not squarefree_s(p)} q powerful={not squarefree_s(q)}")
print("(gamma1) odd-core check: m = r/4 must be non-squarefree for q>1:")
g1_qbig = [(p, q, r, qn) for (p, q, r, qn) in qb_g if r % 4 == 0]
for (p, q, r, qn) in g1_qbig:
    m = r//4
    print(f"  ({p},{q},{r}): m = {m} = {pfactor_fast(m)}; squarefree = {squarefree_s(m)} (theorem: must be False)")
print("(gamma2) exact collapse equivalence on all members:")
gm = 0
for (p, q, r) in sol_g2:
    rp = rad_s(p); rq = rad_s(q); rs = rad_s(r//2)
    if (rp*rq*rs < 2*(r//2)*(r//2)) != (rp*rq*rad_s(r) < r*r): gm += 1
print(f"  mismatches: {gm} (expect 0) over {len(sol_g2)} members")

# ============ R5: quality by sitting type (WP-19 groundwork) ============
print("== R5: abc-quality of usable triples by sitting type ==", flush=True)
random.seed(20261212)
sample = []
while len(sample) < 3000:
    t4 = [random.randint(-200, 200) for _ in range(4)]
    tup = tuple(t4 + [-sum(t4)])
    if 0 in tup: continue
    pc, nd = pc_nd(tup)
    if pc and nd: sample.append(tup)
census = [(-25,-9,1,1,32), (-1,-1,9,25,-32), (-32,-1,-1,9,25), (-32,-1,-1,25,9),
          (-32,-1,9,25,-1), (-25,-9,1,32,1), (-25,1,1,32,-9), (-9,1,1,32,-25),
          (-1,-1,-1,-1,4), (1,1,1,1,-4), (-4,1,1,1,1), (-1,-1,-1,4,-1)]
family = []
for (p, q, r, k) in [(485,16,67,3), (20816,119,859,3), (19,8,4459,1), (125,8,19723,1)]:
    family.append((1, 1, p*p, q**4, -(r**k)))
allt = sample + census + family
def partition_reps(tup):
    n = len(tup); reps = set()
    for i in range(n):
        rest = [m for m in range(n) if m != i]
        for (p1, p2) in [((rest[0],rest[1]),(rest[2],rest[3])),
                         ((rest[0],rest[2]),(rest[1],rest[3])),
                         ((rest[0],rest[3]),(rest[1],rest[2]))]:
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
def has_coincidence(tup):
    n = len(tup)
    for k in range(n):
        for i, j in itertools.combinations(range(n), 2):
            if k not in (i, j) and abs(tup[k]) == abs(tup[i]+tup[j]): return True
    if len(set(tup)) < n: return True
    for i in range(n):
        for k in range(n):
            if i != k and abs(tup[k]) == 2*abs(tup[i]): return True
    for i in range(n):
        for j, m in itertools.combinations(range(n), 2):
            if i not in (j, m) and abs(tup[j]+tup[m]) == 2*abs(tup[i]): return True
    return False
cnt = {'I': 0, 'II': 0, 'III': 0}
cop_cnt = {'I': 0, 'II': 0, 'III': 0}
qmax_t = {'I': 0.0, 'II': 0.0, 'III': 0.0}
qbig_t = {'I': 0, 'II': 0, 'III': 0}
best_t = {}
bad3 = 0; coinc_tuples = 0
for tup in allt:
    ri = partition_reps(tup); rm = merge_reps(tup)
    coinc = has_coincidence(tup)
    if coinc: coinc_tuples += 1
    for t in full_triples(tup):
        ts = tuple(sorted(t))
        typ = 'I' if ts in ri else ('II' if ts in rm else 'III')
        cnt[typ] += 1
        if typ == 'III' and not coinc: bad3 += 1
        x, y, z = t
        if igcd(x, y) == 1 and igcd(y, z) == 1:
            cop_cnt[typ] += 1
            qT = math.log(max(abs(x), abs(y), abs(z)))/math.log(rad_s(x)*rad_s(y)*rad_s(z))
            if qT > qmax_t[typ]:
                qmax_t[typ] = qT; best_t[typ] = (tup, t, qT)
            if qT > 1: qbig_t[typ] += 1
log("R5 catalogue done")
print(f"tuples: {len(allt)}; type counts: {cnt}")
print(f"type III on coincidence-free tuples: {bad3} (Part XII measured 1354 with same seed)")
print(f"pairwise-coprime (genuine abc) triples by type: {cop_cnt}")
print("max q(T) among coprime triples by type:", {k: round(v, 4) for k, v in qmax_t.items()})
for typ in ('I', 'II', 'III'):
    print(f"  type {typ}: max q(T) = {qmax_t[typ]:.4f}, count q(T)>1 = {qbig_t[typ]}, argmax = {best_t.get(typ)}")
log("ALL DONE")
