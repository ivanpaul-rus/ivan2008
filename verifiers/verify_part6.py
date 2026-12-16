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
        d = m
        # Pollard rho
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

def depth_profile(tup):
    """Full-inventory transfer profile. Returns dict with:
       q4gt1 (bool, exact H>R), Lam_star (min log rho/logR over usable PAIRING triples),
       Lam_deg (min over usable closure triples incl. diagonal),
       dl_ok_pair, dl_ok_full (Depth Law: every usable triple has rho >= H),
       min_ratio, n_diag, diag_better"""
    H = max(abs(x) for x in tup)
    R = 1
    rade = [rad(x) for x in tup]
    for rr in rade: R *= rr
    out = {'q4gt1': H > R, 'Lam_star': None, 'Lam_deg': None,
           'dl_ok_pair': True, 'dl_ok_full': True, 'min_ratio': None,
           'n_diag': 0, 'diag_better': 0}
    if H <= R: return out
    Rl = math.log(R)
    best_pair = None; best_full = None; minr = None
    for (i, j) in itertools.combinations(range(4), 2):
        k, l = [x for x in range(4) if x not in (i, j)]
        s = tup[i]+tup[j]
        HT = max(abs(s), abs(tup[k]), abs(tup[l]))
        if HT < H: continue
        rho = rade[k]*rade[l]*rad(s)
        lam = math.log(rho)/Rl
        ratio = rho/H
        if minr is None or ratio < minr: minr = ratio
        if best_pair is None or lam < best_pair: best_pair = lam
        if best_full is None or lam < best_full: best_full = lam
        if rho < H: out['dl_ok_pair'] = False; out['dl_ok_full'] = False
    # diagonal triples: (a_p, -a_q, s_pj) with a_q = 2 a_p + a_j among entries
    for p in range(4):
        for j in range(4):
            if j == p: continue
            t = 2*tup[p] + tup[j]
            if t == 0: continue
            qs = [q for q in range(4) if q != p and q != j and tup[q] == t]
            if not qs: continue
            q = qs[0]
            s = tup[p] + tup[j]
            if s == 0: continue
            ht = max(abs(tup[p]), abs(t), abs(s))
            if ht < H: continue
            out['n_diag'] += 1
            rho = rade[p]*rad(t)*rad(s)
            lam = math.log(rho)/Rl
            if best_full is None or lam < best_full: best_full = lam
            if rho < H: out['dl_ok_full'] = False
            if best_pair is not None and lam < best_pair - 1e-12: out['diag_better'] += 1
    out['Lam_star'] = best_pair
    out['Lam_deg'] = best_full
    out['min_ratio'] = minr
    return out

# ---------- Test L2a: Depth Law on census |a_i| <= 100 (full inventory) ----------
print("== Test L2a: Depth Law, census |a_i| <= 100, full closure inventory ==")
B = 100
cnt = 0; qgt1 = 0; viol_pair = 0; viol_full = 0
min_ratio = None; arg_minr = None
min_margin = None; arg_marg = None
diag_tuples = 0; diag_better_tot = 0; diag_usable_viol = 0
qmax = 0.0; arg_q = None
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
            cnt += 1
            pr = depth_profile(tup)
            if not pr['q4gt1']: continue
            qgt1 += 1
            H = max(abs(x) for x in tup); Rl = sum(math.log(rad(x)) for x in tup)
            q4 = math.log(H)/Rl
            if q4 > qmax: qmax, arg_q = q4, tup
            if not pr['dl_ok_pair']: viol_pair += 1
            if not pr['dl_ok_full']: viol_full += 1
            if pr['n_diag']: diag_tuples += 1
            diag_better_tot += 1 if pr['diag_better'] else 0
            if pr['min_ratio'] is not None and (min_ratio is None or pr['min_ratio'] < min_ratio):
                min_ratio, arg_minr = pr['min_ratio'], tup
            if pr['Lam_deg'] is not None:
                marg = pr['Lam_deg'] - q4
                if min_margin is None or marg < min_margin:
                    min_margin, arg_marg = marg, tup
print(f"tuples: {cnt}; with q4 > 1 (exact H>R): {qgt1}; max q4 = {qmax:.4f} at {arg_q}")
print(f"Depth Law (pairing inventory only) violations: {viol_pair}")
print(f"Depth Law (full inventory incl. diagonal) violations: {viol_full}")
print(f"q>1 tuples possessing diagonal triples: {diag_tuples}; where diagonal is binding (Lam < Lam_star): {diag_better_tot}")
print(f"min over q>1 tuples of min usable rho/H: {min_ratio if min_ratio is None else round(min_ratio,4)} at {arg_minr}")
print(f"min over q>1 tuples of (Lam_deg - (q4-1)): {min_margin if min_margin is None else round(min_margin,4)} at {arg_marg}")

# ---------- Test L2b: Depth Law on census |a_i| <= 300, q>1 tuples ----------
print("== Test L2b: Depth Law, census |a_i| <= 300, q>1 tuples ==")
B = 300
cnt = 0; qgt1 = 0; viol_pair = 0; viol_full = 0
min_ratio = None; arg_minr = None
min_margin = None; arg_marg = None
diag_tuples = 0
qmax = 0.0; arg_q = None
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
            cnt += 1
            H = max(abs(x) for x in tup)
            rade = [rad(x) for x in tup]
            R = rade[0]*rade[1]*rade[2]*rade[3]
            if H <= R: continue
            qgt1 += 1
            pr = depth_profile(tup)
            Rl = math.log(R); q4 = math.log(H)/Rl
            if q4 > qmax: qmax, arg_q = q4, tup
            if not pr['dl_ok_pair']: viol_pair += 1
            if not pr['dl_ok_full']: viol_full += 1
            if pr['n_diag']: diag_tuples += 1
            if pr['min_ratio'] is not None and (min_ratio is None or pr['min_ratio'] < min_ratio):
                min_ratio, arg_minr = pr['min_ratio'], tup
            if pr['Lam_deg'] is not None:
                marg = pr['Lam_deg'] - q4
                if min_margin is None or marg < min_margin:
                    min_margin, arg_marg = marg, tup
print(f"tuples: {cnt}; with q4 > 1: {qgt1}; max q4 = {qmax:.4f} at {arg_q}")
print(f"Depth Law violations: pairing-only {viol_pair}, full inventory {viol_full}")
print(f"q>1 tuples possessing diagonal triples: {diag_tuples}")
print(f"min min-ratio: {min_ratio if min_ratio is None else round(min_ratio,4)} at {arg_minr}")
print(f"min (Lam_deg - (q4-1)): {min_margin if min_margin is None else round(min_margin,4)} at {arg_marg}")

# ---------- Test L4: the add-lift equation  2 + p^2 + q^4 = r^k ----------
print("== Test L4: 2 + p^2 + q^4 = r^k  (add-lift equation for 5-tuples (1,1,p^2,q^4,-r^k)) ==")
QMAX = 2000; PMAX = 8000
VMAX = QMAX**4 + PMAX**2 + 2
pp = {}
for k in range(3, 60, 2):
    b = 1
    while b**k <= VMAX:
        v = b**k
        if v not in pp or pp[v][1] < k: pp[v] = (b, k)
        b += 1
print(f"perfect-power table (odd exponents 3..59, bases >= 2): {len(pp)} entries, VMAX = {VMAX}")
hits = []
q4v = [q*q*q*q for q in range(QMAX+1)]
for q in range(1, QMAX+1):
    base = q4v[q]
    for p in range(1, PMAX+1):
        if (p & 1) == (q & 1): continue
        v = base + p*p + 2
        got = pp.get(v)
        if got:
            r, k = got
            if igcd(p, q) != 1: continue
            if igcd(p, r) != 1 or igcd(q, r) != 1: continue
            hits.append((p, q, r, k))
print(f"solutions with gcd conditions (PC): {len(hits)}")
maxq5 = 0.0; best = None
for (p, q, r, k) in hits:
    tup = (1, 1, p*p, q**4, -(r**k))
    nd = all(sum(tup[i] for i in S2) != 0
             for r_ in range(1, 5) for S2 in itertools.combinations(range(5), r_))
    R5 = rad(p)*rad(q)*rad(r)
    q5 = math.log(r**k)/math.log(R5)
    ninfl = sum(1 for (i, j) in itertools.combinations(range(5), 2)
                if rad(tup[i])*rad(tup[j]) < rad_big(tup[i]+tup[j]))
    par = "p-even,q-odd" if p % 2 == 0 else "p-odd,q-even"
    print(f"  2 + {p}^2 + {q}^4 = {r}^{k}: tuple {tup}  ND={nd}  q5={q5:.4f}  {par}  infl merges {ninfl}/10")
    if q5 > maxq5: maxq5, best = q5, (p, q, r, k)
print(f"max q5 among hits: {maxq5:.4f} at {best}")
print(f"q5 > 1 threshold: rad(p)*rad(q)*rad(r) < r^k")
