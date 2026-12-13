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
def usable_multisets(tup):
    H = max(abs(t) for t in tup)
    V = value_set(tup)
    out = set()
    for x, y in itertools.combinations_with_replacement(sorted(V), 2):
        z = -(x+y)
        if z in V and max(abs(x), abs(y), abs(z)) >= H:
            out.add(tuple(sorted((abs(x), abs(y), abs(z)))))
    return out

def lam(t, R, cache):
    x, y, z = t
    g = igcd(igcd(abs(x), abs(y)), abs(z))
    rho = g * RR(abs(x)//g, cache) * RR(abs(y)//g, cache) * RR(abs(z)//g, cache)
    return math.log(rho)/math.log(R)

def full_inventory(tup, merges):
    H = max(abs(t) for t in tup)
    V = value_set(tup)
    for rest in merges:
        V |= value_set(rest)
    out = set()
    for x, y in itertools.combinations_with_replacement(sorted(V), 2):
        z = -(x+y)
        if z in V and max(abs(x), abs(y), abs(z)) >= H:
            out.add((x, y, z))
    return out

# =================== P1 (WP-11): parity + PC-merge inventories at n=5, n=6 ===================
print("== P1: parity structure and PC-merge inventory (n=5, n=6), random PC+ND tuples ==")
random.seed(2026)
B = 300
hist6 = {}; viol_bound6 = 0; viol_disjoint6 = 0; tuples6 = 0; viol_parity6 = 0
hist5 = {}; viol_bound5 = 0; viol_even5 = 0; tuples5 = 0
for _ in range(60000):
    if random.random() < 0.5:
        odds = [random.randrange(-B+1, B, 2) for _ in range(5)]
        if 0 in odds: continue
        e = -sum(odds)
        if e == 0 or abs(e) > 4*B: continue
        if e % 2 == 0: viol_parity6 += 1
        tup = tuple(odds) + (e,)
        if any(t % 2 == 0 for t in tup): viol_parity6 += 1
        pc, nd = pc_nd(tup)
        if not (pc and nd): continue
        tuples6 += 1
        merges = []
        for i, j in itertools.combinations(range(6), 2):
            s = tup[i] + tup[j]
            if s == 0: continue
            rest = (s,) + tuple(tup[m] for m in range(6) if m not in (i, j))
            mpc, _ = pc_nd(rest)
            if mpc: merges.append((i, j))
        hist6[len(merges)] = hist6.get(len(merges), 0) + 1
        if len(merges) > 3: viol_bound6 += 1
        for a, b in itertools.combinations(merges, 2):
            if set(a) & set(b): viol_disjoint6 += 1
    else:
        odds = [random.randrange(-B+1, B, 2) for _ in range(4)]
        if 0 in odds: continue
        e = -sum(odds)
        if e == 0 or abs(e) > 4*B: continue
        tup = tuple(odds) + (e,)
        pc, nd = pc_nd(tup)
        if not (pc and nd): continue
        tuples5 += 1
        ev = 4
        if tup[ev] % 2 != 0: viol_even5 += 1
        merges = []
        for i, j in itertools.combinations(range(5), 2):
            s = tup[i] + tup[j]
            if s == 0: continue
            rest = (s,) + tuple(tup[m] for m in range(5) if m not in (i, j))
            mpc, _ = pc_nd(rest)
            if mpc: merges.append((i, j))
        hist5[len(merges)] = hist5.get(len(merges), 0) + 1
        if len(merges) > 4: viol_bound5 += 1
        if any(ev not in m for m in merges): viol_even5 += 1
print(f"n=6 PC+ND tuples: {tuples6}; #PC-merge histogram: {dict(sorted(hist6.items()))}")
print(f"n=6 violations: >3 merges: {viol_bound6}; intersecting PC merges: {viol_disjoint6}; parity: {viol_parity6}")
print(f"n=5 PC+ND tuples: {tuples5}; #PC-merge histogram: {dict(sorted(hist5.items()))}")
print(f"n=5 violations: >4 merges: {viol_bound5}; merge not containing even entry / bad parity: {viol_even5}")

# =================== P2 (WP-13): second-order lifting 3+p^2+q^4=r^k ===================
print("== P2: template (1,1,1,p^2,q^4,-r^k), 3+p^2+q^4=r^k, p,q odd, r==5 mod 8, k odd, non-PP, r<=19999, r^k<=1e18 ==")
LIM = 10**18; RMAX = 19999
sols6 = []
for r in range(5, RMAX+1, 2):
    if r % 8 != 5 or is_pp(r): continue
    N = r
    while N <= LIM:
        q = 3
        while True:
            q4 = q**4
            t = N - 3 - q4
            if t < 9: break
            p = math.isqrt(t)
            if p*p == t and p >= 3:
                if igcd(p, q) == 1 and igcd(p, r) == 1 and igcd(q, r) == 1:
                    sols6.append((p, q, r))
            q += 2
        N *= r
kcnt = {}
info = []
for (p, q, r) in sols6:
    k = 1
    while r**k < 3 + p*p + q**4: k += 1
    kcnt[k] = kcnt.get(k, 0) + 1
    info.append((p, q, r, k))
print(f"total PC solutions (p,q,r): {len(sols6)}; by k: {dict(sorted(kcnt.items()))}")
q6big = []
for (p, q, r, k) in sorted(info, key=lambda t: t[3]):
    H = r**k
    tup = (1, 1, 1, p*p, q**4, -H)
    pc, nd = pc_nd(tup)
    cache = {}; R = 1
    for t in tup: R *= RR(t, cache)
    q6 = math.log(H)/math.log(R)
    if q6 <= 1: continue
    q6big.append((p, q, r, k, q6))
    um = usable_multisets(tup)
    pred = {tuple(sorted((H, 1, H-1))), tuple(sorted((H, p*p, H-p*p))), tuple(sorted((H, q**4, H-q**4)))}
    L6 = {tuple(sorted(t)) for t in [(H, 1, H-1), (H, 2, H-2), (H, 3, H-3), (H, p*p, H-p*p),
                                     (H, q**4, H-q**4), (H, 2+p*p, 1+q**4), (H, 2+q**4, 1+p*p)]}
    cache2 = {}
    l1 = math.log(RR(H, cache2)*RR(H-1, cache2))/math.log(R)
    l3 = math.log(RR(H, cache2)*RR(p*p, cache2)*RR(H-p*p, cache2))/math.log(R)
    l4 = math.log(RR(H, cache2)*RR(q**4, cache2)*RR(H-q**4, cache2))/math.log(R)
    merges = []
    for i, j in itertools.combinations(range(6), 2):
        s = tup[i] + tup[j]
        if s == 0: continue
        rest = (s,) + tuple(tup[m] for m in range(6) if m not in (i, j))
        mpc, _ = pc_nd(rest)
        if mpc: merges.append(rest)
    finv = full_inventory(tup, merges)
    fms = {tuple(sorted((abs(x), abs(y), abs(z)))) for (x, y, z) in finv}
    cache3 = {}
    Lam_full = min(lam(t, R, cache3) for t in finv)
    eps = Lam_full - 1
    deep = eps >= (q6-1)/2
    qprimes = []
    for rest in merges:
        Rp = 1
        c3 = {}
        for t in rest: Rp *= RR(t, c3)
        qprimes.append(math.log(max(abs(t) for t in rest))/math.log(Rp))
    print(f"  3 + {p}^2 + {q}^4 = {r}^{k}: q6={q6:.4f} PC={pc} ND={nd}")
    print(f"    original usable == pred3: {um == pred} (|brute|={len(um)}); full-inventory multisets == L6(7): {fms == L6} (|full|={len(fms)})")
    print(f"    lambda1={l1:.4f} lambda3={l3:.4f} lambda4={l4:.4f} Lambda6(full)={Lam_full:.4f} eps6={eps:.4f} (q6-1)/2={(q6-1)/2:.4f} DEEP={deep}")
    print(f"    #PC merges={len(merges)}; merged qualities q': {', '.join(f'{x:.4f}' for x in sorted(qprimes, reverse=True))}")
print(f"n=6 tuples with q6>1: {len(q6big)}")

# =================== P3 (WP-10): deepness inequality, extended n=5 family ===================
print("== P3: 2+p^2+q^4=r^k, r==3,7 mod 8, k odd, non-PP, r<=19999, r^k<=1e18: criterion audit ==")
sols5 = []
for r in range(3, RMAX+1, 2):
    if r % 8 not in (3, 7) or is_pp(r): continue
    N = r
    while N <= LIM:
        q = 2
        while True:
            q4 = q**4
            t = N - 2 - q4
            if t < 4: break
            p = math.isqrt(t)
            if p*p == t and p >= 2:
                if igcd(p, q) == 1 and igcd(p, r) == 1 and igcd(q, r) == 1:
                    sols5.append((p, q, r))
            q += 1
        N *= r
kcnt5 = {}
templates = []
for (p, q, r) in sols5:
    k = 1
    while r**k < 2 + p*p + q**4: k += 1
    kcnt5[k] = kcnt5.get(k, 0) + 1
    H = r**k
    tup = (1, 1, p*p, q**4, -H)
    pc, nd = pc_nd(tup)
    if pc and nd: templates.append((p, q, r, k))
print(f"total solutions: {len(sols5)}; by k: {dict(sorted(kcnt5.items()))}; PC+ND templates: {len(templates)}")
viol = 0; worst = None; worstmargin = None
k3tab = []
for (p, q, r, k) in templates:
    H = r**k
    cache = {}
    rr = RR(r, cache); rp = RR(p, cache); rq = RR(q, cache); rm1 = RR(H-1, cache)
    lhs = rr * rm1 * rm1
    rhs = rp * rq * H
    ok = lhs >= rhs
    if not ok: viol += 1
    margin = math.log(lhs/rhs)
    if worstmargin is None or margin < worstmargin:
        worstmargin = margin; worst = (p, q, r, k, ok)
    if k >= 3:
        R = rp * rq * rr
        q5 = math.log(H)/math.log(R)
        l1 = math.log(rr*rm1)/math.log(R)
        k3tab.append((p, q, r, k, q5, l1, ok, margin))
print(f"criterion rad(r)*rad(r^k-1)^2 >= rad(p)*rad(q)*r^k: violations = {viol} (of {len(templates)})")
qbig = []
for (p, q, r, k) in templates:
    H = r**k
    cache = {}
    R = RR(p, cache)*RR(q, cache)*RR(r, cache)
    if math.log(H)/math.log(R) > 1: qbig.append((p, q, r, k))
viol_big = 0
for (p, q, r, k) in qbig:
    H = r**k
    cache = {}
    lhs = RR(r, cache)*RR(H-1, cache)**2
    rhs = RR(p, cache)*RR(q, cache)*H
    if lhs < rhs: viol_big += 1
print(f"templates with q5>1: {len(qbig)} -> {[(p,q,r,k) for (p,q,r,k) in qbig]}")
print(f"WP-10 criterion violations among q5>1 templates: {viol_big}")
print(f"worst log-margin overall: {worstmargin:.4f} at {worst} (q5<=1, vacuous for WP-10)")
print(f"k>=3 templates: {len(k3tab)}")
for (p, q, r, k, q5, l1, ok, margin) in sorted(k3tab, key=lambda t: -t[4])[:15]:
    print(f"  2 + {p}^2 + {q}^4 = {r}^{k}: q5={q5:.4f} lambda1={l1:.4f} eps5={l1-1:.4f} criterion={'OK' if ok else 'VIOLATED'} logmargin={margin:.4f}")
