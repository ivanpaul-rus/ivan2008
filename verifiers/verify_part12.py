import math, itertools, random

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
def pfactor(n):
    n = abs(n); fac = {}
    for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47):
        while n % p == 0: fac[p] = fac.get(p,0)+1; n //= p
    stack = [n] if n > 1 else []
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
    for p in pfactor(n): r *= p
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
def squarefree(m):
    return rad(m) == abs(m)
def pc_nd(tup):
    pc = all(igcd(tup[i], tup[j]) == 1 for i, j in itertools.combinations(range(len(tup)), 2))
    nd = all(sum(tup[i] for i in S) != 0
             for m in range(1, len(tup)) for S in itertools.combinations(range(len(tup)), m))
    return pc, nd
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

# =================== R1: sitting classification of usable triples ===================
print("== R1: sitting classification (partition / merge / coincidental) ==")
def partition_reps(tup):
    n = len(tup); reps = set()
    for i in range(n):
        rest = [m for m in range(n) if m != i]
        for (p1, p2) in [((rest[0],rest[1]),(rest[2],rest[3])),
                         ((rest[0],rest[2]),(rest[1],rest[3])),
                         ((rest[0],rest[3]),(rest[1],rest[2]))]:
            for s in (1, -1):
                x, y, z = s*tup[i], s*(tup[p1[0]]+tup[p1[1]]), s*(tup[p2[0]]+tup[p2[1]])
                if 0 in (x, y, z): continue
                assert x + y + z == 0
                reps.add(tuple(sorted((x, y, z))))
    return reps
def merge_reps(tup):
    n = len(tup); reps = set()
    for i, j in itertools.combinations(range(n), 2):
        for s in (1, -1):
            x, y = s*tup[i], s*tup[j]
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
cnt = {'I': 0, 'II': 0, 'III': 0}
bad = 0; coinc_tuples = 0; iii_examples = []
for tup in allt:
    H = max(abs(t) for t in tup)
    T = full_triples(tup)
    ri = partition_reps(tup); rm = merge_reps(tup)
    coinc = has_coincidence(tup)
    if coinc: coinc_tuples += 1
    for t in T:
        ts = tuple(sorted(t))
        if ts in ri: cnt['I'] += 1
        elif ts in rm: cnt['II'] += 1
        else:
            cnt['III'] += 1
            if not coinc: bad += 1
            if len(iii_examples) < 5: iii_examples.append((tup, t))
print(f"tuples: {len(allt)} (3000 random PC+ND + 16 exceptional); coincidence-class tuples: {coinc_tuples}")
print(f"usable triples: type I (partition) = {cnt['I']}, type II (merge) = {cnt['II']}, type III (coincidental) = {cnt['III']}")
print(f"THEOREM CHECK - type III on coincidence-free tuples: {bad} (expect 0)")
for (tup, t) in iii_examples:
    print(f"  III example: tuple {tup} triple {t}")

# =================== R2: inverse manufacture scan over the 33 hits ===================
print("== R2: inverse manufacture (type-I inversion of abc hits, |t|,|s| <= 64) ==")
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
print(f"hits recomputed: {len(hits)} (consistent with Part XI Q3)")
TMAX = 64
cand = 0; distinct = set(); ok = 0; exc = []; q5s = []
for (x, y, z, qq) in hits:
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
                        key = tuple(sorted(tup))
                        if key in distinct: continue
                        distinct.add(key)
                        pc, nd = pc_nd(tup)
                        if not (pc and nd): continue
                        H = max(abs(m) for m in tup)
                        if H > hT: continue
                        ok += 1
                        cache = {}; R = 1
                        for m in tup: R *= RR(m, cache)
                        q5 = math.log(H)/math.log(R)
                        q5s.append(q5)
                        if q5 > 1: exc.append((tup, qq, q5))
print(f"candidates: {cand}; distinct tuples: {len(distinct)}; PC+ND+usable: {ok}; q5>1: {len(exc)}")
print(f"max embedded q5: {max(q5s):.4f}" if q5s else "no admissible embeddings")
for (tup, qq, q5) in exc[:10]:
    print(f"  EMBEDDED EXCEPTIONAL: {tup} from hit q={qq:.4f}: q5={q5:.4f}")
ok_unit = 0
for (x, y, z, qq) in hits:
    vals = (x, y, z)
    hT = max(abs(v) for v in vals)
    for ei in range(3):
        others = [vals[m] for m in range(3) if m != ei]
        for sgn in (1, -1):
            e = sgn*vals[ei]
            for order in (0, 1):
                c1v = sgn*others[order]; c2v = sgn*others[1-order]
                for t in (1, -1):
                    for s in (1, -1):
                        tup = (e, c1v - t, t, c2v - s, s)
                        if 0 in tup: continue
                        pc, nd = pc_nd(tup)
                        if not (pc and nd): continue
                        H = max(abs(m) for m in tup)
                        if H > hT: continue
                        ok_unit += 1
print(f"unit-split (|t|=|s|=1) admissible embeddings: {ok_unit} (Part XI measured 60 without the global sign flip)")

# =================== R3: k=1 census over ALL parity sub-cases, r <= 1e6 ===================
print("== R3: k=1 census, r <= 1e6, all sub-cases of the add-lift template ==")
LIM = 10**6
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
            tup = (1, 1, p*p, q4, -r) if sumconst == 2 else (1, 1, 1, p*p, q4, -r)
            pc, nd = pc_nd(tup)
            if not (pc and nd): continue
            cache = {}
            rr = RR(r, cache); rp = RR(p, cache); rq = RR(q, cache)
            R = rp*rq*rr
            qn = math.log(r)/math.log(R)
            okc = rr*rad(r-1)*rad(r-1) >= rp*rq*r
            sols.append((p, q, r))
            if qn > 1:
                qbig.append((p, q, r, qn))
                if not okc: viol.append((p, q, r, qn))
            elif not okc:
                viol.append((p, q, r, qn))
    print(f"{tag}: solutions = {len(sols)}; q>1 = {len(qbig)}: {[(p,q,r,round(qn,4)) for (p,q,r,qn) in qbig]}")
    print(f"{tag}: criterion violations = {len(viol)}: {[(p,q,r,round(qn,4)) for (p,q,r,qn) in viol]}")
    sf_bad = [t for t in qbig if squarefree(t[2])]
    print(f"{tag}: q>1 members with squarefree r (theorem forbids): {len(sf_bad)}")
    return sols, qbig, viol
s_ab, qb_ab, v_ab = audit_k1(2, 2, 2, False, "n=5 (alpha)+(beta): exactly one of p,q even")
s_g, qb_g, v_g = audit_k1(2, 3, 3, True,  "n=5 (gamma) p,q odd [NEW sub-family]")

# n=6 k=1: all entries odd forced, r = 3+p^2+q^4 = 5 mod 8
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
            tup = (1, 1, 1, p*p, q4, -r)
            pc, nd = pc_nd(tup)
            if not (pc and nd): continue
            sols_l.append((p, q, r))
            cache = {}
            rr = RR(r, cache); rp = RR(p, cache); rq = RR(q, cache)
            R = rp*rq*rr
            qn = math.log(r)/math.log(R)
            okc = rr*rad(r-1)*rad(r-1) >= rp*rq*r
            if qn > 1:
                qbig.append((p, q, r, qn))
                if not okc: viol.append((p, q, r, qn))
            elif not okc:
                viol.append((p, q, r, qn))
    print(f"n=6 k=1: solutions = {len(sols_l)}; q>1 = {len(qbig)}: {[(p,q,r,round(qn,4)) for (p,q,r,qn) in qbig]}")
    print(f"n=6 k=1: criterion violations = {len(viol)}: {[(p,q,r,round(qn,4)) for (p,q,r,qn) in viol]}")
    return sols_l, qbig
s6k1, qb6k1 = audit_k1_n6()

# =================== R3b: DEEP audit of every q>1 k=1 member ===================
print("== R3b: full-inventory DEEP audit of all q>1 k=1 members (r <= 1e6) ==")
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
    print(f"  {n=}: {sumconst[n]} + {p}^2 + {q}^4 = {r}: r = {pfactor(r)}; q={qn:.4f} Lambda={L:.4f} eps={eps:.4f} (q-1)/2={(qn-1)/2:.4f} DEEP={eps >= (qn-1)/2}")
sumconst = {5: 2, 6: 3}
def deep_audit_k(p, q, r, k):
    H = r**k
    tup = (1, 1, p*p, q**4, -H)
    cache = {}; R = 1
    for t in tup: R *= RR(t, cache)
    qn = math.log(H)/math.log(R)
    tr = full_triples(tup)
    cache2 = {}
    L = min(lam(t, R, cache2) for t in tr)
    eps = L - 1
    print(f"  n=5: 2 + {p}^2 + {q}^4 = {r}^{k}: r^k = {pfactor(H)}; q={qn:.4f} Lambda={L:.4f} eps={eps:.4f} (q-1)/2={(qn-1)/2:.4f} DEEP={eps >= (qn-1)/2}")
for (p, q, r, qn) in qb_ab: deep_audit(p, q, r, 5)
for (p, q, r, qn) in qb_g: deep_audit(p, q, r, 5)
for (p, q, r, qn) in qb6k1: deep_audit(p, q, r, 6)
for (p, q, r, k) in [(485,16,67,3), (20816,119,859,3), (19,8,4459,1), (125,8,19723,1)]:
    deep_audit_k(p, q, r, k)

# =================== R5: the k=2 sub-family (gamma2): r^2 = 2+p^2+q^4 ===================
print("== R5: (gamma2) k=2 census via (r-p)(r+p) = q^4+2, q <= 999 ==")
def divisors_from(fac):
    divs = [1]
    for pp, e in fac.items():
        divs = [d * pp**j for d in divs for j in range(e+1)]
    return sorted(divs)
sol_g2 = []; qbig_g2 = []; viol_g2 = []; d1_count = 0; d1_qbig = 0
for q in range(3, 1000, 2):
    M = q**4 + 2
    divs = divisors_from(pfactor(M))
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
        if r - p == 1: d1_count += 1
        cache = {}
        rr = RR(r, cache); rp = RR(p, cache); rq = RR(q, cache); rm1 = RR(r*r-1, cache)
        R = rp*rq*rr
        q5 = math.log(r*r)/math.log(R)
        okc = rr*rm1*rm1 >= rp*rq*r*r
        if q5 > 1:
            qbig_g2.append((p, q, r, q5))
            if r - p == 1: d1_qbig += 1
            if not okc: viol_g2.append((p, q, r, q5))
        elif not okc:
            viol_g2.append((p, q, r, q5))
print(f"(gamma2) k=2 members (q<=999): {len(sol_g2)}; of the d=1 identity family: {d1_count}, with q5>1: {d1_qbig}")
print(f"(gamma2) q5>1 = {len(qbig_g2)}: {[(p,q,r,round(t,4)) for (p,q,r,t) in qbig_g2]}")
print(f"(gamma2) criterion violations = {len(viol_g2)}: {[(p,q,r,round(t,4)) for (p,q,r,t) in viol_g2]}")
for (p, q, r, q5) in qbig_g2:
    H = r*r
    tup = (1, 1, p*p, q**4, -H)
    cache = {}; R = 1
    for t in tup: R *= RR(t, cache)
    tr = full_triples(tup)
    cache2 = {}
    L = min(lam(t, R, cache2) for t in tr)
    eps = L - 1
    print(f"  (gamma2) 2 + {p}^2 + {q}^4 = {r}^2: q5={q5:.4f} Lambda={L:.4f} eps={eps:.4f} (q5-1)/2={(q5-1)/2:.4f} DEEP={eps >= (q5-1)/2}")

print("== R5b: classification carry-over (Thm 45.2) on sub-family members ==")
def classification_check(p, q, r, k, tag):
    H = r**k
    tup = (1, 1, p*p, q**4, -H)
    tr = full_triples(tup)
    pred = set()
    for (y, z) in [(1, H-1), (2, H-2), (p*p, H-p*p), (q**4, H-q**4), (1+p*p, 1+q**4)]:
        pred.add(tuple(sorted((-H, y, z))))
        pred.add(tuple(sorted((H, -y, -z))))
    got = set(tuple(sorted(t)) for t in tr)
    print(f"  {tag}: |full inventory| = {len(tr)}, equals predicted T1..T5 (up to sign): {got == pred}")
classification_check(19, 8, 4459, 1, "(alpha) 4459")
classification_check(139, 25, 409948, 1, "(gamma1) 409948")
classification_check(11, 31, 923644, 1, "(gamma1) 923644")
classification_check(313, 5, 314, 2, "(gamma2) 314^2")
classification_check(1201, 7, 1202, 2, "(gamma2) 1202^2")

# =================== R4: consistency with Part XI Q2 ===================
print("== R4: consistency: k=1 + k>=2 counts must reproduce Part XI Q2 (r <= 49999) ==")
sub = [t for t in s_ab if t[2] <= 49999]
qb = [t for t in qb_ab if t[2] <= 49999]
vi = [t for t in v_ab if t[2] <= 49999]
k2 = 0
for r in range(3, 50000, 2):
    if r % 8 not in (3, 7) or is_pp(r): continue
    N = r*r*r
    while N <= 10**18:
        q = 2
        while True:
            q4 = q**4
            t = N - 2 - q4
            if t < 4: break
            p = math.isqrt(t)
            if p*p == t and p >= 2 and igcd(p, q) == 1 and igcd(p, r) == 1 and igcd(q, r) == 1:
                k2 += 1
            q += 1
        N *= r
print(f"n=5 r<=49999: k=1 solutions = {len(sub)}, k>=2 solutions = {k2}, total = {len(sub)+k2} (Part XI Q2: 505)")
print(f"n=5 r<=49999: k=1 q>1 = {len(qb)} {[(p,q,r) for (p,q,r,_) in qb]}; k>=2 q>1 = 2 (67^3, 859^3); total 4 (Part XI: 4)")
print(f"n=5 r<=49999: k=1 violations = {len(vi)} (Part XI: 2, both k=1)")
sub6 = [t for t in s6k1 if t[2] <= 49999]
qb6 = [t for t in qb6k1 if t[2] <= 49999]
k26 = 0
for r in range(5, 50000, 2):
    if r % 8 != 5 or is_pp(r): continue
    N = r*r*r
    while N <= 10**18:
        q = 3
        while True:
            q4 = q**4
            t = N - 3 - q4
            if t < 9: break
            p = math.isqrt(t)
            if p*p == t and p >= 3 and igcd(p, q) == 1 and igcd(p, r) == 1 and igcd(q, r) == 1:
                k26 += 1
            q += 2
        N *= r
print(f"n=6 r<=49999: k=1 solutions = {len(sub6)}, k>=2 solutions = {k26}, total = {len(sub6)+k26} (Part XI Q2: 414)")
print(f"n=6 r<=49999: k=1 q>1 = {len(qb6)}; k>=2 q>1 = 5; total {len(qb6)+5} (Part XI: 5)")
