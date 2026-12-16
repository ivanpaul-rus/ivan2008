import math, itertools

SB = 1000000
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
            d = d2; break
        stack.append(d); stack.append(m//d)
    return fac

def rad_big(n):
    r = 1
    for p in pfactor(n): r *= p
    return r

# ---------- Test L1: Nagell surface 1+p^2+q^4 = r^k, r odd non-PP <= 999, r^k <= 1e18 ----------
print("== Test L1: 1 + p^2 + q^4 = r^k, r odd (not a perfect power) <= 999, r^k <= 1e18 ==")
CAP = 10**18
QR = set()
for x in range(315):
    if x % 9 in (0,1,4,7) and x % 5 in (0,1,4) and x % 7 in (0,1,2,4):
        QR.add(x)
sols = []
for r in range(3, 1000, 2):
    isp = False
    for j in range(2, 41):
        b = round(r ** (1.0/j))
        for bb in (b-1, b, b+1):
            if bb >= 2 and bb**j == r: isp = True
    if isp: continue
    k = 3
    while r**k <= CAP:
        N = r**k
        qmax = math.isqrt(math.isqrt(N-2))
        q = 1
        while q <= qmax:
            w = N - q*q*q*q - 1
            if w <= 0: break
            if (w % 315) in QR:
                p = math.isqrt(w)
                if p*p == w and p % 2 == 1:
                    if igcd(p, q) == 1 and igcd(p, r) == 1 and igcd(q, r) == 1:
                        sols.append((r, k, p, q))
            q += 2
        k += 2
print(f"solutions: {len(sols)}")
rows = []
for (r, k, p, q) in sols:
    N = r**k
    Rp = rad_big(p*p) if p > 1000 else rad(p)
    Rq = rad_big(q**4) if q > 1000 else rad(q)
    R = Rp * Rq * rad(r)
    q4 = math.log(N)/math.log(R)
    pell = rad_big(p*p-1) < p
    n_infl = 0
    tup = (1, p*p, q**4, -N)
    ents = [1, p*p, q**4, N]
    rade = [1, Rp, Rq, rad(r)]
    for (i, j) in itertools.combinations(range(4), 2):
        s = tup[i] + tup[j]
        rs = rad_big(s) if abs(s) > SB else rad(s)
        if rade[i]*rade[j] < rs: n_infl += 1
    rk2 = rad_big(N-2)
    rows.append((q4, r, k, p, q, R, pell, n_infl, rk2))
rows.sort(key=lambda t: -t[0])
for (q4, r, k, p, q, R, pell, n_infl, rk2) in rows:
    print(f"  1 + {p}^2 + {q}^4 = {r}^{k}:  q4={q4:.4f}  R={R}  Pell-flag (rad(p^2-1)<p): {pell}  "
          f"infl merges {n_infl}/6  rad(r^k - 2) = {rk2}")

# ---------- Test L2c: MITM search, full-inventory depth profiles on q>1 finds ----------
print("== Test L2c: MITM adversarial search, full-inventory depth profiles ==")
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
pairs_kept = 0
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
        pairs_kept += 1
        buckets.setdefault(s, []).append((x, y))
print(f"pool {len(pool_pos)} positive / {len(signed)} signed; inflationary pairs {pairs_kept}; sums {len(buckets)}")
found = 0; qgt1 = 0
halfviol = 0; fullviol = 0
min_halfmargin = None; arg_half = None
best = None; bestq = 0.0
diag_present = 0; diag_bind = 0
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
            found += 1
            q4 = math.log(H)/math.log(R)
            if q4 > bestq: bestq, best = q4, tup
            if q4 <= 1: continue
            qgt1 += 1
            Rl = math.log(R)
            lam_min = None; ok_full = True; ok_half = True
            for (i, j) in itertools.combinations(range(4), 2):
                k, l = [m for m in range(4) if m not in (i, j)]
                s = tup[i]+tup[j]
                HT = max(abs(s), abs(tup[k]), abs(tup[l]))
                if HT < H: continue
                rho = rade[k]*rade[l]*rad(s)
                lam = math.log(rho)/Rl
                if lam_min is None or lam < lam_min: lam_min = lam
                if rho < H: ok_full = False
                if rho*rho < H*R: ok_half = False
            for p in range(4):
                for j in range(4):
                    if j == p: continue
                    t = 2*tup[p] + tup[j]
                    if t == 0: continue
                    qs = [m for m in range(4) if m != p and m != j and tup[m] == t]
                    if not qs: continue
                    s = tup[p]+tup[j]
                    if s == 0: continue
                    ht = max(abs(tup[p]), abs(t), abs(s))
                    if ht < H: continue
                    diag_present += 1
                    rho = rade[p]*rad(t)*rad(s)
                    lam = math.log(rho)/Rl
                    if lam_min is None or lam < lam_min: lam_min = lam
                    if rho < H: ok_full = False
                    if rho*rho < H*R: ok_half = False
                    if best is not None and lam < math.log(rade[0]*rade[1]*rade[2]*rade[3])/Rl - 1:
                        pass
            eps = (lam_min - 1) if lam_min is not None else None
            if not ok_full: fullviol += 1
            if not ok_half: halfviol += 1
            if eps is not None:
                marg = eps - (q4-1)/2
                if min_halfmargin is None or marg < min_halfmargin:
                    min_halfmargin, arg_half = marg, tup
print(f"q>1 tuples found: {qgt1}; max q4 = {bestq:.4f} at {best}")
print(f"full Depth Law (rho >= H for every usable closure triple) violations: {fullviol}")
print(f"HALF Depth Law (rho^2 >= H*R for every usable closure triple) violations: {halfviol}")
print(f"min half-margin (eps - (q4-1)/2): {min_halfmargin if min_halfmargin is None else round(min_halfmargin,4)} at {arg_half}")
print(f"usable diagonal-triple instances among q>1 finds: {diag_present}")

# ---------- Test L2d: all q>1 tuples at B=300 -- half-law margins, padding structure ----------
print("== Test L2d: q>1 tuples at B=300 -- epsilon, half-law margin, padding ==")
B = 300
res = []
for a1 in range(-B+1, B+1, 2):
    if a1 == 0: continue
    for a2 in range(a1+2, B+1, 2):
        if a2 == 0 or igcd(a1, a2) != 1: continue
        for a3 in range(-B+1, B+1, 2):
            if a3 == 0 or igcd(a1, a3) != 1 or igcd(a2, a3) != 1: continue
            a4 = -(a1+a2+a3)
            if a4 == 0 or abs(a4) > 3*B: continue
            if igcd(a1, a4) != 1 or igcd(a2, a4) != 1 or igcd(a3, a4) != 1: continue
            tup = (a1, a2, a3, a4)
            if any(sum(tup[i] for i in S2) == 0
                   for r_ in range(1, 4) for S2 in itertools.combinations(range(4), r_)):
                continue
            H = max(abs(x) for x in tup)
            rade = [rad(x) for x in tup]
            R = rade[0]*rade[1]*rade[2]*rade[3]
            if H <= R: continue
            Rl = math.log(R); q4 = math.log(H)/Rl
            lam_min = None
            for (i, j) in itertools.combinations(range(4), 2):
                k, l = [m for m in range(4) if m not in (i, j)]
                s = tup[i]+tup[j]
                HT = max(abs(s), abs(tup[k]), abs(tup[l]))
                if HT < H: continue
                rho = rade[k]*rade[l]*rad(s)
                lam = math.log(rho)/Rl
                if lam_min is None or lam < lam_min: lam_min = lam
            for p in range(4):
                for j in range(4):
                    if j == p: continue
                    t = 2*tup[p] + tup[j]
                    if t == 0: continue
                    qs = [m for m in range(4) if m != p and m != j and tup[m] == t]
                    if not qs: continue
                    s = tup[p]+tup[j]
                    if s == 0: continue
                    if max(abs(tup[p]), abs(t), abs(s)) < H: continue
                    rho = rade[p]*rad(t)*rad(s)
                    lam = math.log(rho)/Rl
                    if lam_min is None or lam < lam_min: lam_min = lam
            eps = lam_min - 1
            frozen = any(max(abs(tup[i]+tup[j]), abs(tup[k]), abs(tup[l])) <= 3
                         for (i, j) in itertools.combinations(range(4), 2)
                         for (k, l) in [tuple(m for m in range(4) if m not in (i, j))])
            units = sum(1 for x in tup if abs(x) == 1)
            res.append((q4, eps, eps-(q4-1)/2, tup, frozen, units))
res.sort(key=lambda t: -t[0])
print(f"q>1 tuples at B=300: {len(res)}")
halfv = sum(1 for r_ in res if r_[2] < 0)
print(f"half-law violations: {halfv}; min half-margin: {min(r_[2] for r_ in res):.4f}")
for (q4, eps, hm, tup, frozen, units) in res:
    print(f"  {tup}: q4={q4:.4f}  eps={eps:.4f}  half-margin={hm:+.4f}  frozen={frozen}  unit-entries={units}")

# ---------- Test L4b: Pell family rad(p^2-1) < p ----------
print("== Test L4b: Pell p^2 - 8m^2 = 1 => rad(p^2-1) < p ==")
P, M = 3, 1
for n in range(1, 9):
    r = rad_big(P*P-1)
    print(f"  n={n}: p = {P}, m = {M}, p^2-1 = {P*P-1}, rad = {r}, rad < p: {r < P}")
    P, M = 3*P + 8*M, P + 3*M
