import math, itertools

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

# =================== T9a: template classification + explicit Lambda5 formula ===================
print("== T9a: add-lift template (1,1,p^2,q^4,-r^k): usable-triple classification + Lambda5 formula ==")

def template_analysis(p, q, r, k, label):
    H = r**k
    tup = (1, 1, p*p, q**4, -H)
    pc = all(igcd(tup[i], tup[j]) == 1 for i, j in itertools.combinations(range(5), 2))
    nd = all(sum(tup[i] for i in S) != 0 for r_ in range(1, 5) for S in itertools.combinations(range(5), r_))
    cache = {}
    rl = [RR(t, cache) for t in tup]
    R = 1
    for t in rl: R *= t
    Rl = math.log(R)
    q5 = math.log(H)/Rl
    A = set(tup)
    Sv = [tup[i]+tup[j] for i, j in itertools.combinations(range(5), 2)]
    V = set(A) | set(Sv); V.discard(0)
    V = set(V) | set(-v for v in V)
    vl = sorted(V); Vs = set(vl)
    brute = set(); lam_c = None
    for ii in range(len(vl)):
        x = vl[ii]
        for jj in range(ii, len(vl)):
            y = vl[jj]
            z = -(x+y)
            if z < y or z not in Vs: continue
            if x*y*z == 0: continue
            if max(abs(x), abs(y), abs(z)) < H: continue
            key = tuple(sorted((abs(x), abs(y), abs(z))))
            brute.add(key)
            g = igcd(igcd(abs(x), abs(y)), abs(z))
            lT = math.log(g*RR(x//g, cache)*RR(y//g, cache)*RR(z//g, cache))/Rl
            if lam_c is None or lT < lam_c: lam_c = lT
    predicted = set()
    for (u, v) in ((1, H-1), (2, H-2), (p*p, H-p*p), (q**4, H-q**4), (1+p*p, 1+q**4)):
        predicted.add(tuple(sorted((H, u, v))))
    ok = (brute == predicted)
    lams = []
    for (u, v, ru, rv) in ((1, H-1, 1, RR(H-1, cache)),
                           (2, H-2, 2, RR(H-2, cache)),
                           (p*p, H-p*p, rl[2], RR(H-p*p, cache)),
                           (q**4, H-q**4, rl[3], RR(H-q**4, cache)),
                           (1+p*p, 1+q**4, RR(1+p*p, cache), RR(1+q**4, cache))):
        g = igcd(igcd(u, v), H)
        rho = g*RR(u//g, cache)*RR(v//g, cache)*RR(H//g, cache)
        lams.append(math.log(rho)/Rl)
    lam_direct = min(lams)
    merge_eff = []
    ev = None
    for (i, j) in itertools.combinations(range(5), 2):
        comp = [m for m in range(5) if m not in (i, j)]
        s = tup[i]+tup[j]
        t4 = (s,) + tuple(tup[m] for m in comp)
        H4 = max(abs(t) for t in t4)
        if H4 < H: continue
        if not all(igcd(t4[u], t4[v]) == 1 for u, v in itertools.combinations(range(4), 2)): continue
        R4 = 1
        for t in t4: R4 *= RR(t, cache)
        R4l = math.log(R4)
        V4 = set(t4) | set(t4[u]+t4[v] for u, v in itertools.combinations(range(4), 2))
        V4.discard(0); V4 = set(V4) | set(-v for v in V4)
        w4 = sorted(V4); Ws = set(w4)
        l4 = None
        for ii in range(len(w4)):
            x = w4[ii]
            for jj in range(ii, len(w4)):
                y = w4[jj]
                z = -(x+y)
                if z < y or z not in Ws: continue
                if x*y*z == 0: continue
                if max(abs(x), abs(y), abs(z)) < H4: continue
                g = igcd(igcd(abs(x), abs(y)), abs(z))
                lT = math.log(g*RR(x//g, cache)*RR(y//g, cache)*RR(z//g, cache))/R4l
                if l4 is None or lT < l4: l4 = lT
        if l4 is not None:
            merge_eff.append((l4*R4l/Rl, (i, j), s))
    lam_merge = min((e for e, _, _ in merge_eff), default=None)
    lam_formula = lam_direct if lam_merge is None else min(lam_direct, lam_merge)
    print(f"{label}: p={p} q={q} r={r} k={k}  H={H}  PC={pc} ND={nd}  q5={q5:.4f}")
    print(f"   usable triple abs-multisets: brute == predicted 5-pair list: {ok}  (|brute|={len(brute)})")
    for nm, lv in zip(("l1 (1,H-1)", "l2 (2,H-2)", "l3 (p2,H-p2)", "l4 (q4,H-q4)", "l5 (1+p2,1+q4)"), lams):
        print(f"   {nm}: Lambda = {lv:.4f}")
    print(f"   merge branch terms: {[(round(e,4), m) for e, m, _ in merge_eff]}")
    print(f"   Lambda5 formula = {lam_formula:.4f}   brute force = {lam_c:.4f}   match: {abs(lam_formula-lam_c) < 1e-3}")
    eps = lam_formula - 1
    cls = 'CASE-1' if eps <= 0 else ('DEEP' if eps >= (q5-1)/2 else 'MIDDLE!')
    print(f"   eps5 = {eps:.4f}  (q5-1)/2 = {(q5-1)/2:.4f}  class = {cls}")
    return ok, abs(lam_formula-lam_c) < 1e-3

ok1 = template_analysis(485, 16, 67, 3, "orphan-1")
ok2 = template_analysis(20816, 119, 859, 3, "orphan-2")

# =================== T9b: companion-triple diagnostics on the MITM stratum ===================
print("== T9b: companion triples (v, v, -2v) on the MITM q>1 stratum: prevalence and binding ==")
N_POWER = 100000
N_PRIME = 50000
pool_pos = set([1])
for m in range(3, N_POWER+1, 2):
    if rad(m)*rad(m) <= m:
        pool_pos.add(m)
for p in range(3, N_PRIME+1, 2):
    if sieve[p] == p and (rad(p+1) > p or rad(p-1) > p):
        pool_pos.add(p)
signed = sorted(pool_pos) + sorted(-m for m in pool_pos)
radx = {m: rad(m) for m in signed}
buckets = {}
sl = signed
for ii in range(len(sl)):
    x = sl[ii]; rx = radx[x]
    for jj in range(ii+1, len(sl)):
        y = sl[jj]
        if igcd(x, y) != 1: continue
        s = x + y
        if s == 0: continue
        if rx*radx[y] >= abs(x)+abs(y): continue
        rs = rad(s)
        if rx*radx[y] >= rs: continue
        buckets.setdefault(s, []).append((x, y))

n_q = 0; n_with_comp = 0; n_comp_binds = 0
comp_examples = []
for S, bS in buckets.items():
    bM = buckets.get(-S)
    if not bM: continue
    for (x, y) in bS:
        for (u, v) in bM:
            if u in (x, y) or v in (x, y): continue
            if igcd(x, u) != 1 or igcd(x, v) != 1 or igcd(y, u) != 1 or igcd(y, v) != 1: continue
            tup = (x, y, u, v)
            if any(sum(tup[i] for i in S2) == 0
                   for r_ in range(1, 4) for S2 in itertools.combinations(range(4), r_)):
                continue
            H = max(abs(t) for t in tup)
            rade = [rad(t) for t in tup]
            R = rade[0]*rade[1]*rade[2]*rade[3]
            if H <= R: continue
            n_q += 1
            Rl = math.log(R); q4 = math.log(H)/Rl
            comps = []
            A = set(tup)
            Sv = [tup[i]+tup[j] for i, j in itertools.combinations(range(4), 2)]
            V = set(A) | set(Sv); V.discard(0)
            V = set(V) | set(-v2 for v2 in V)
            for val in V:
                if val > 0 and 2*val in V and 2*val >= H:
                    comps.append(val)
            if not comps: continue
            n_with_comp += 1
            lam_pd = None
            for (i, j) in itertools.combinations(range(4), 2):
                kk, ll = [m for m in range(4) if m not in (i, j)]
                s = tup[i]+tup[j]
                if max(abs(s), abs(tup[kk]), abs(tup[ll])) < H: continue
                lam = math.log(rade[kk]*rade[ll]*rad(s))/Rl
                if lam_pd is None or lam < lam_pd: lam_pd = lam
            for pp in range(4):
                for j in range(4):
                    if j == pp: continue
                    t = 2*tup[pp] + tup[j]
                    if t == 0: continue
                    if not any(tup[m] == t for m in range(4) if m != pp and m != j): continue
                    s = tup[pp]+tup[j]
                    if s == 0: continue
                    if max(abs(tup[pp]), abs(t), abs(s)) < H: continue
                    lam = math.log(rade[pp]*rad(t)*rad(s))/Rl
                    if lam < lam_pd: lam_pd = lam
            binds = False
            for val in comps:
                lc = math.log(2*val)/Rl
                if lc < lam_pd:
                    binds = True
                    if len(comp_examples) < 6:
                        comp_examples.append((tup, q4, val, lc, lam_pd))
            if binds: n_comp_binds += 1
print(f"q>1 MITM tuples: {n_q}; with >=1 usable companion triple: {n_with_comp}; companion binds below PD-min: {n_comp_binds}")
for (tup, q4, val, lc, lpd) in comp_examples:
    print(f"   {tup}: q4={q4:.4f}  companion v={val}: Lam+(comp)={lc:.4f} < PD-min={lpd:.4f}")

# =================== T9c: extended add-lift search, r <= 4999 ===================
print("== T9c: 2 + p^2 + q^4 = r^k, r odd in {3,7} mod 8, non-PP, r<=4999, r^k<=1e18 ==")
CAP = 10**18
QR9 = {0, 1, 4, 7}; QR5 = {0, 1, 4}; QR7 = {0, 1, 2, 4}
def is_pp(r):
    for j in range(2, 41):
        b = round(r ** (1.0/j))
        for bb in (b-1, b, b+1):
            if bb >= 2 and bb**j == r: return True
    return False
q4e = [qq*qq*qq*qq for qq in range(2, 31623, 2)]
q4o = [qq*qq*qq*qq for qq in range(1, 31623, 2)]
sols = set()
for r in range(3, 5000, 2):
    if r % 8 not in (3, 7): continue
    if is_pp(r): continue
    k = 3
    while r**k <= CAP:
        N = r**k
        for lst, ppar in ((q4e, 1), (q4o, 0)):
            for Q in lst:
                w = N - 2 - Q
                if w <= 0: break
                if (w % 9) not in QR9: continue
                if (w % 5) not in QR5: continue
                if (w % 7) not in QR7: continue
                pp = math.isqrt(w)
                if pp*pp != w: continue
                if (pp % 2) != ppar: continue
                q4rt = math.isqrt(math.isqrt(Q))
                if q4rt**4 != Q: continue
                if igcd(pp, q4rt) != 1 or igcd(pp, r) != 1 or igcd(q4rt, r) != 1: continue
                sols.add((r, k, pp, q4rt))
        k += 2
print(f"solutions: {len(sols)}")
for (r, k, pp, qq) in sorted(sols):
    N = r**k
    R5 = rad_big(pp)*rad_big(qq)*rad_big(r)
    q5 = math.log(N)/math.log(R5)
    tup = (1, 1, pp*pp, qq**4, -N)
    nd = all(sum(tup[i] for i in S2) != 0 for r_ in range(1, 5) for S2 in itertools.combinations(range(5), r_))
    print(f"  2 + {pp}^2 + {qq}^4 = {r}^{k}:  q5={q5:.4f}  R5={R5}  ND={nd}")
