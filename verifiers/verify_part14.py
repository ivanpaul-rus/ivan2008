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

# ======== R1: (gamma2) census via unitary divisors, q <= 31623 (WP-17a closed; Thm 68.1) ========
print("== R1: (gamma2) census via unitary divisors, q <= 31623 (Thm 68.1) ==", flush=True)
def unitary_divisors(fac):
    pps = [p**e for p, e in fac.items()]
    divs = [1]
    for pp in pps: divs += [d*pp for d in divs]
    return divs
QG2 = 31623
sol = []; dhist = {}; qbig = []
cand_fail = 0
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
log(f"R1 census done: {len(sol)} members; theorem-candidate failures (PC/ND/identity): {cand_fail} (Thm 68.1 predicts 0)")
sub9999 = [t for t in sol if t[1] <= 9999]
print(f"members q <= 9999: {len(sub9999)} (Part XIII measured 21747 by independent divisor-pair enumeration)")
print(f"members q <= {QG2}: {len(sol)}")
d1 = dhist.get(1, 0); d3 = dhist.get(3, 0)
print(f"d=1 strand: {d1} (Thm 57.2: odd q <= {QG2}, 3|q excluded: expect {sum(1 for q in range(3, QG2+1, 2) if q % 3)}... recomputed below)")
d1_pred = sum(1 for q in range(3, QG2+1, 2) if q % 3 != 0)
print(f"d=1 strand: {d1} vs predicted {d1_pred}")
print(f"d=3 strand: {d3}")
small_d = sorted((v, k) for k, v in dhist.items() if k <= 99)
print("d-histogram (d <= 99, top 15 by count):", [(k, v) for (v, k) in sorted(small_d, reverse=True)[:15]])
print(f"distinct d values: {len(dhist)}; members with d > 99: {len(sol) - sum(v for k, v in dhist.items() if k <= 99)}")
rp_rad_cache = {}
for (p, q, r, d) in sol:
    rp = rad_s(p); rq = rad_s(q); rr = rad_s(r)
    R = rp*rq*rr
    if R < r*r:
        s = r//2
        rs1 = rad_s(r-1); rs2 = rad_s(r+1)
        okc = rr*(rs1*rs2)*(rs1*rs2) >= rp*rq*r*r
        q5 = math.log(r*r)/math.log(R)
        qbig.append((p, q, r, d, q5, okc))
print(f"q5 > 1 members: {len(qbig)}")
for (p, q, r, d, q5, okc) in qbig:
    print(f"  2 + {p}^2 + {q}^4 = {r}^2 (d={d}): q5={q5:.4f} criterion_ok={okc} r={pfactor_fast(r)}")
DEEP_RMAX = 10**7
for (p, q, r, d, q5, okc) in qbig:
    if r > DEEP_RMAX: continue
    H = r*r
    tup = (1, 1, p*p, q**4, -H)
    cache = {}; R = 1
    for t in tup: R *= RR(t, cache)
    tr = full_triples(tup)
    cache2 = {}
    L = min(lam(t, R, cache2) for t in tr)
    eps = L - 1
    print(f"  DEEP 2 + {p}^2 + {q}^4 = {r}^2 (d={d}): q5={q5:.4f} Lambda={L:.4f} eps={eps:.4f} (q5-1)/2={(q5-1)/2:.4f} DEEP={eps >= (q5-1)/2}")
log("R1 complete")

# ======== R2: sitting catalogue at scale (WP-19 / Conjecture 66.2) ========
print("== R2: sitting-type quality catalogue at scale ==", flush=True)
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
def run_catalogue(allt, label):
    cnt = {'I': 0, 'II': 0, 'III': 0}
    cop = {'I': 0, 'II': 0, 'III': 0}
    qmax_t = {'I': 0.0, 'II': 0.0, 'III': 0.0}
    hits_t = {'I': 0, 'II': 0, 'III': 0}
    best = {}
    bad3 = 0; tr_total = 0
    for tup in allt:
        ri = partition_reps_n(tup); rm = merge_reps(tup)
        coinc = has_coincidence(tup)
        for t in full_triples(tup):
            tr_total += 1
            ts = tuple(sorted(t))
            typ = 'I' if ts in ri else ('II' if ts in rm else 'III')
            cnt[typ] += 1
            if typ == 'III' and not coinc: bad3 += 1
            x, y, z = t
            if igcd(x, y) == 1 and igcd(y, z) == 1:
                cop[typ] += 1
                qT = math.log(max(abs(x), abs(y), abs(z)))/math.log(rad_s(x)*rad_s(y)*rad_s(z))
                if qT > qmax_t[typ]: qmax_t[typ] = qT; best[typ] = (tup, t, round(qT, 4))
                if qT > 1: hits_t[typ] += 1
    print(f"-- {label}: tuples={len(allt)} triples={tr_total}")
    print(f"   type counts: {cnt}; coprime: {cop}")
    print(f"   max q(T): { {k: round(v,4) for k,v in qmax_t.items()} }; hits q(T)>1: {hits_t}")
    for typ in ('I', 'II', 'III'):
        print(f"   type {typ} argmax: {best.get(typ)}")
    print(f"   type III on coincidence-free tuples: {bad3}")
    return cnt, cop, qmax_t, hits_t, bad3
random.seed(20261212)
reg = []
while len(reg) < 3000:
    t4 = [random.randint(-200, 200) for _ in range(4)]
    tup = tuple(t4 + [-sum(t4)])
    if 0 in tup: continue
    pc, nd = pc_nd(tup)
    if pc and nd: reg.append(tup)
reg += [(-25,-9,1,1,32), (-1,-1,9,25,-32), (-32,-1,-1,9,25), (-32,-1,-1,25,9),
        (-32,-1,9,25,-1), (-25,-9,1,32,1), (-25,1,1,32,-9), (-9,1,1,32,-25),
        (-1,-1,-1,-1,4), (1,1,1,1,-4), (-4,1,1,1,1), (-1,-1,-1,4,-1)]
for (p, q, r, k) in [(485,16,67,3), (20816,119,859,3), (19,8,4459,1), (125,8,19723,1)]:
    reg.append((1, 1, p*p, q**4, -(r**k)))
run_catalogue(reg, "REGRESSION corpus (3016 tuples, Part XII/XIII seed)")
log("regression catalogue done")
random.seed(1414)
corpusA = []
while len(corpusA) < 30000:
    t4 = [random.randint(-400, 400) for _ in range(4)]
    tup = tuple(t4 + [-sum(t4)])
    if 0 in tup: continue
    pc, nd = pc_nd(tup)
    if pc and nd: corpusA.append(tup)
log("corpus A (30000 5-tuples |a|<=400) generated")
corpusC = []
while len(corpusC) < 30000:
    t4 = [random.randint(-60, 60) for _ in range(4)]
    tup = tuple(t4 + [-sum(t4)])
    if 0 in tup: continue
    pc, nd = pc_nd(tup)
    if pc and nd: corpusC.append(tup)
log("corpus C (30000 5-tuples |a|<=60) generated")
PPO = [p for p in range(3, 200) if sieve[p] == p]
corpusB = []
while len(corpusB) < 10000:
    ms = random.sample(PPO, 5)
    ent = []
    for m in ms:
        v = m*m if (m <= 13 and random.random() < 0.3) else m
        ent.append(v if random.random() < 0.5 else -v)
    a6 = -sum(ent)
    if a6 == 0 or abs(a6) > 1200: continue
    tup = tuple(ent + [a6])
    pc, nd = pc_nd(tup)
    if pc and nd: corpusB.append(tup)
log(f"corpus B ({len(corpusB)} 6-tuples, prime-supported) generated")
exc5 = [(1, 1, p*p, q**4, -(r*r)) for (p, q, r, d) in sol if q <= 31623 and rad_s(p)*rad_s(q)*rad_s(r) < r*r]

print(f"exceptional (gamma2) tuples added to corpus: {len(exc5)}")
corpusA.extend(exc5)
run_catalogue(corpusA, "CORPUS A (30000 random + exceptional 5-tuples, |a|<=400)")
log("corpus A catalogue done")
run_catalogue(corpusC, "CORPUS C (30000 small-entry 5-tuples, |a|<=60)")
log("corpus C catalogue done")
run_catalogue(corpusB, "CORPUS B (10000 prime-supported 6-tuples)")
log("corpus B catalogue done")

# ======== R3: inversion top 3 hits, |t|,|s| <= 512 (WP-17c) ========
print("== R3: inverse manufacture, top 3 hits, |t|,|s| <= 512 ==", flush=True)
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
print(f"hits: {len(hits)}; top 3: {[(a, b, round(qq, 4)) for (a, b, c, qq) in hits[:3]]}")
top = hits[:3]
TMAX = 512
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
    log(f"  hit ({x},{y}) done")
print(f"candidates: {cand}; distinct PC+ND+usable: {len(adm)}; q5>1: {len(exc)}")
print(f"max embedded q5: {max(q5s):.4f}" if q5s else "no admissible embeddings")
for (tup, qq, q5) in exc[:10]:
    print(f"  EMBEDDED EXCEPTIONAL: {tup} from hit q={qq:.4f}: q5={q5:.4f}")

# ======== R4: k=1 census r <= 1e7 regression (Part XIII continuity) ========
print("== R4: k=1 census r <= 1e7 regression ==", flush=True)
LIM = 10**7
def audit_k1(sumconst, plo, qlo, both_odd, tag):
    sols = []; qbig_l = []; viol = []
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
                qbig_l.append((p, q, r))
                if not okc: viol.append((p, q, r))
            elif not okc:
                viol.append((p, q, r))
    print(f"{tag}: solutions={len(sols)} q>1={len(qbig_l)} violations={len(viol)} (Part XIII: 28558/7, 13804/3, 26081/11; violations 5/6/6)")
    return sols, qbig_l
s_ab, qb_ab = audit_k1(2, 2, 2, False, "n=5 (alpha)+(beta)")
s_g, qb_g = audit_k1(2, 3, 3, True,  "n=5 (gamma1)")
s6, qb6 = audit_k1(3, 3, 3, True, "n=6 k=1")
exc1_n5 = [(1, 1, p*p, q**4, -r) for (p, q, r) in qb_ab + qb_g]
exc1_n6 = [(1, 1, 1, p*p, q**4, -r) for (p, q, r) in qb6]
print(f"exceptional k=1 tuples: n5={len(exc1_n5)} n6={len(exc1_n6)} (Part XIII: 10, 11)")
log("ALL DONE")
