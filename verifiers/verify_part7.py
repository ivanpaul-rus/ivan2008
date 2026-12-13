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

# =================== N2: full transfer profile of the n=5 orphan ===================
print("== Test N2: transfer profile of (1, 1, 485^2, 16^4, -67^3) ==")
tup5 = (1, 1, 235225, 65536, -300763)
H5 = max(abs(t) for t in tup5)
rade5 = [rad_big(t) for t in tup5]
R5 = rade5[0]*rade5[1]*rade5[2]*rade5[3]*rade5[4]
q5 = math.log(H5)/math.log(R5)
print(f"H5={H5} R5={R5} q5={q5:.4f}")
print("PC:", all(igcd(tup5[i], tup5[j]) == 1 for i, j in itertools.combinations(range(5), 2)))
subsums_ok = all(sum(tup5[i] for i in S) != 0
                 for r_ in range(1, 5) for S in itertools.combinations(range(5), r_))
print("ND:", subsums_ok)
# closure values
Avals = list(tup5)
Svals = []
for i, j in itertools.combinations(range(5), 2):
    Svals.append(tup5[i]+tup5[j])
V = set(Avals) | set(Svals)
V.discard(0)
Vall = set(V) | set(-v for v in V)
radv = {v: rad_big(v) for v in Vall}
# brute-force all vanishing triples in C5
triples = []
vl = sorted(Vall)
for ii in range(len(vl)):
    x = vl[ii]
    for jj in range(ii, len(vl)):
        y = vl[jj]
        z = -(x+y)
        if z < y: continue
        if z not in Vall: continue
        if x*y*z == 0: continue
        triples.append((x, y, z))
print(f"vanishing closure triples: {len(triples)}")
lam_min = None; bind = None; n_usable = 0
for (x, y, z) in triples:
    ht = max(abs(x), abs(y), abs(z))
    if ht < H5: continue
    n_usable += 1
    rho = radv[x]*radv[y]*radv[z]
    lam = math.log(rho)/math.log(R5)
    if lam_min is None or lam < lam_min: lam_min, bind = lam, (x, y, z)
print(f"usable direct triples: {n_usable}; best Lambda_eff = {lam_min:.4f} at {bind}")
# merges: 10 merges, PC check, chain through 4-tuple full inventory
merge_report = []
for (i, j) in itertools.combinations(range(5), 2):
    comp = [m for m in range(5) if m not in (i, j)]
    s = tup5[i]+tup5[j]
    t4 = (s, tup5[comp[0]], tup5[comp[1]], tup5[comp[2]])
    H4 = max(abs(t) for t in t4)
    pc = all(igcd(t4[u], t4[v]) == 1 for u, v in itertools.combinations(range(4), 2))
    eM = math.log(H4) - math.log(H5) if H4 > 0 else None
    row = (i, j, s, pc, H4 >= H5)
    if pc and H4 >= H5:
        rade4 = [rad_big(t) for t in t4]
        R4 = rade4[0]*rade4[1]*rade4[2]*rade4[3]
        V4 = set(t4) | set(t4[u]+t4[v] for u, v in itertools.combinations(range(4), 2))
        V4.discard(0)
        V4 = set(V4) | set(-v for v in V4)
        rv4 = {v: rad_big(v) for v in V4}
        l4 = None
        w4 = sorted(V4)
        for ii in range(len(w4)):
            x = w4[ii]
            for jj in range(ii, len(w4)):
                y = w4[jj]
                z = -(x+y)
                if z < y or z not in rv4: continue
                if x*y*z == 0: continue
                if max(abs(x), abs(y), abs(z)) < H4: continue
                rho = rv4[x]*rv4[y]*rv4[z]
                lam = math.log(rho)/math.log(R4)
                if l4 is None or lam < l4: l4 = lam
        eff = l4*math.log(R4)/math.log(R5)
        merge_report.append((eff, i, j, s, l4, R4))
        if lam_min is None or eff < lam_min: lam_min, bind = eff, ('merge', i, j, s)
merge_report.sort()
print("PC+visible merges (effective Lambda_eff, merge, s, Lambda4, R4):")
for (eff, i, j, s, l4, R4) in merge_report:
    print(f"  M={{{i+1},{j+1}}} s={s}: Lambda4={l4:.4f}  eff={eff:.4f}  R4={R4}")
eps5 = lam_min - 1
cls = 'CASE-1 (abc-effective)' if eps5 <= 0 else ('DEEP' if eps5 >= (q5-1)/2 else 'MIDDLE-ZONE!')
print(f"Lam5={lam_min:.4f}  eps5={eps5:.4f}  q5-1={q5-1:.4f}  class={cls}")

# =================== N1: classification cross-check of vanishing C5-triples ===================
print("== Test N1: classification cross-check on census subsample ==")

def classify(tup, triple):
    a = list(tup)
    ev = [i for i in range(5) if a[i] % 2 == 0][0]
    odds = [i for i in range(5) if i != ev]
    A = set(a); S = {a[i]+a[j] for i, j in itertools.combinations(range(5), 2)}
    x, y, z = triple
    ents = [x, y, z]
    # identity checks
    # (A5) (a_l, a_m, -s_lm) up to signs
    for l, m in itertools.combinations(range(5), 2):
        for e1, e2, e3 in ((a[l], a[m], -(a[l]+a[m])), (-a[l], -a[m], a[l]+a[m])):
            if sorted(ents) == sorted([e1, e2, e3]): return 'ID-A5'
    # (B5/J5) 2+2+1 partition identities: s_p1p2 + s_p3p4 + a_m = 0 with {p1..p4, m} = {1..5}
    for m in range(5):
        rest = [i for i in range(5) if i != m]
        for (p1, p2) in itertools.combinations(rest, 2):
            p3, p4 = [i for i in rest if i not in (p1, p2)]
            trip = (a[p1]+a[p2], a[p3]+a[p4], a[m])
            for sg in (1, -1):
                if sorted(ents) == sorted([sg*t for t in trip]): return 'ID-B5'
    # shape readings
    def readings(v):
        out = []
        for i in range(5):
            if v == a[i]: out.append(('a', i))
            if v == -a[i]: out.append(('a', i, -1))
        for i, j in itertools.combinations(range(5), 2):
            s = a[i]+a[j]
            if v == s: out.append(('s', i, j))
            if v == -s: out.append(('s', i, j, -1))
        return out
    r0, r1, r2 = readings(x), readings(y), readings(z)
    labels = set()
    for w0 in r0:
        for w1 in r1:
            for w2 in r2:
                lab = classify_reading(a, ev, odds, w0, w1, w2)
                if lab: labels.add(lab)
    return 'UNClassified!' if not labels else '/'.join(sorted(labels))

def classify_reading(a, ev, odds, w0, w1, w2):
    def norm(w):
        if len(w) == 2: return (w[0], w[1], 1)
        return (w[0], w[1], w[2])
    ws = [norm(w) if len(w) == 3 else (w[0], w[1], 1) for w in (w0, w1, w2)]
    types = [w[0] for w in ws]
    idxs = [w[1] for w in ws if w[0] == 'a']
    sidx = [(w[1], w[2]) for w in ws if w[0] == 's']
    if types == ['a', 'a', 'a']:
        if ev in idxs:
            return 'D/D-prime'
        return None  # three odds: parity-dead, cannot vanish
    if types == ['a', 'a', 's']:
        (i, j) = sidx[0]
        m, n = idxs[0], idxs[1]
        if m == n:
            if m in (i, j):
                return 'ID-A5-repeat'
            return 'E' if set((i, j)) <= set(odds) else None
        if {m, n} == {i, j}:
            return 'ID-A5'
        if ev in (m, n):
            if i == ev or j == ev:
                return 'H-or-I'
            sn = a[i]+a[j]
            return 'H-or-I'  # unit-coincidence / doubling with even entry in s
        if i == ev or j == ev:
            return None  # parity-dead
        ov = set((m, n)) & set((i, j))
        if len(ov) == 1:
            return 'G'
        return 'F' if len(ov) == 0 else None
    if types == ['a', 's', 's']:
        m = idxs[0]
        (i, j), (k, l) = sidx[0], sidx[1]
        if (i, j) == (k, l):
            return None  # 2s +- a: parity-dead
        shared = set((i, j)) & set((k, l))
        if not shared:
            if m in (i, j, k, l): return None
            if ev in (i, j, k, l):
                return 'ID-B5'
            return None
        if ev in shared:
            return None  # parity-dead (a5-coeff odd or dead)
        if m == ev:
            return 'K'
        if m in shared:
            return None
        return 'G4' if ev not in (i, j, k, l) else 'M-or-F'
    if types == ['s', 's', 's']:
        e1, e2, e3 = sidx
        sets = [set(e) for e in sidx]
        t5 = sum(1 for st in sets if ev in st)
        if t5 == 3 or t5 == 1 and len(sets[0] | sets[1] | sets[2]) >= 5:
            pass
        if len(sets[0]) + len(sets[1]) + len(sets[2]) - len(sets[0] | sets[1] | sets[2]) > 0:
            pass
        return 'delta-class'
    return None

random.seed(7)
census_sample = []
B = 25
odds = [v for v in range(-B, B+1) if v % 2 != 0 and v != 0]
evens = [v for v in range(-B, B+1) if v % 2 == 0 and v != 0]
# case A: a1..a4 all odd (sorted), a5 = -sum
def gen_sorted(pool, k, B, acc, out):
    if len(acc) == k:
        out.append(tuple(acc)); return
    start = 0
    if acc and acc[-1] in pool:
        start = pool.index(acc[-1])
    for v in pool[start:]:
        if v == 0: continue
        acc.append(v); gen_sorted(pool, k, B, acc, out); acc.pop()
caseA = []
gen_sorted(odds, 4, B, [], caseA)
print(f"case-A raw: {len(caseA)}")
cnt_pc_nd = 0
sample_triples = []
n_class = {}
n_unclass = 0
random.shuffle(caseA)
checked = 0
for t4 in caseA:
    if checked >= 1200: break
    a5 = -sum(t4)
    if a5 == 0 or abs(a5) > 3*B: continue
    tup = t4 + (a5,)
    checked += 1
    if not all(igcd(tup[i], tup[j]) == 1 for i, j in itertools.combinations(range(5), 2)): continue
    if any(sum(tup[i] for i in S) == 0 for r_ in range(1, 5) for S in itertools.combinations(range(5), r_)): continue
    cnt_pc_nd += 1
    if cnt_pc_nd > 300: break
    A = set(tup); Sv = [tup[i]+tup[j] for i, j in itertools.combinations(range(5), 2)]
    V = set(A) | set(Sv); V.discard(0)
    V = set(V) | set(-v for v in V)
    vl = sorted(V)
    for ii in range(len(vl)):
        x = vl[ii]
        for jj in range(ii, len(vl)):
            y = vl[jj]
            z = -(x+y)
            if z < y or z not in V: continue
            if x*y*z == 0: continue
            lab = classify(tup, (x, y, z))
            if lab.startswith('UN'):
                n_unclass += 1
                if n_unclass <= 10:
                    print(f"  UNCLASSIFIED: tuple {tup} triple {(x, y, z)}")
            else:
                for L in lab.split('/'):
                    n_class[L] = n_class.get(L, 0) + 1
print(f"subsample tuples fully checked: {cnt_pc_nd}")
print(f"unclassified vanishing triples: {n_unclass}")
print(f"label histogram: {dict(sorted(n_class.items()))}")

# =================== N3: n=5 census, q5>1 tuples, dichotomy ===================
print("== Test N3: n=5 census B=25, q5 > 1 tuples, Depth Dichotomy ==")
qgt1 = []
n_tot = 0
n_pcnd = 0
def check_tuple(t4):
    global n_tot, n_pcnd
    a5 = -sum(t4)
    if a5 == 0 or abs(a5) > 3*B: return
    tup = t4 + (a5,)
    n_tot += 1
    if not all(igcd(tup[i], tup[j]) == 1 for i, j in itertools.combinations(range(5), 2)): return
    if any(sum(tup[i] for i in S) == 0 for r_ in range(1, 5) for S in itertools.combinations(range(5), r_)): return
    n_pcnd += 1
    H = max(abs(t) for t in tup)
    R = 1
    for t in tup: R *= rad(t)
    if H > R:
        qgt1.append(tup)

def gen_c(pool, k, acc, out):
    if len(acc) == k:
        out.append(tuple(acc)); return
    start = 0
    if acc:
        start = pool.index(acc[-1]) if acc[-1] in pool else 0
        if acc[-1] in pool: start = pool.index(acc[-1])
    for v in pool[start:]:
        acc.append(v); gen_c(pool, k, acc, out); acc.pop()

listA = []
gen_c(odds, 4, [], listA)
for t4 in listA: check_tuple(t4)
# case B: exactly one even among a1..a4, a5 odd
for ev in evens:
    rest = [o for o in odds]
    # multisets of 3 odds + ev, sorted overall: generate combos of 3 odds (sorted), merge ev by value position
    listO = []
    gen_c(odds, 3, [], listO)
    for o3 in listO:
        m = tuple(sorted(o3 + (ev,)))
        check_tuple(m)
print(f"census tuples (parity-legal): {n_tot}; PC+ND: {n_pcnd}; q5>1: {len(qgt1)}")
# profiles for q5>1
rows = []
for tup in qgt1:
    H = max(abs(t) for t in tup)
    R = 1
    for t in tup: R *= rad(t)
    Rl = math.log(R)
    A = set(tup); Sv = [tup[i]+tup[j] for i, j in itertools.combinations(range(5), 2)]
    V = set(A) | set(Sv); V.discard(0)
    V = set(V) | set(-v for v in V)
    rv = {v: rad(v) for v in V}
    vl = sorted(V)
    lam = None
    for ii in range(len(vl)):
        x = vl[ii]
        for jj in range(ii, len(vl)):
            y = vl[jj]
            z = -(x+y)
            if z < y or z not in rv: continue
            if x*y*z == 0: continue
            if max(abs(x), abs(y), abs(z)) < H: continue
            rho = rv[x]*rv[y]*rv[z]
            lT = math.log(rho)/Rl
            if lam is None or lT < lam: lam = lT
    # PC visible merges
    for (i, j) in itertools.combinations(range(5), 2):
        comp = [m for m in range(5) if m not in (i, j)]
        s = tup[i]+tup[j]
        t4 = (s, tup[comp[0]], tup[comp[1]], tup[comp[2]])
        H4 = max(abs(t) for t in t4)
        if H4 < H: continue
        if not all(igcd(t4[u], t4[v]) == 1 for u, v in itertools.combinations(range(4), 2)): continue
        R4 = 1
        for t in t4: R4 *= rad(t)
        V4 = set(t4) | set(t4[u]+t4[v] for u, v in itertools.combinations(range(4), 2))
        V4.discard(0); V4 = set(V4) | set(-v for v in V4)
        rv4 = {v: rad(v) for v in V4}
        w4 = sorted(V4)
        l4 = None
        for ii in range(len(w4)):
            x = w4[ii]
            for jj in range(ii, len(w4)):
                y = w4[jj]
                z = -(x+y)
                if z < y or z not in rv4: continue
                if x*y*z == 0: continue
                if max(abs(x), abs(y), abs(z)) < H4: continue
                rho = rv4[x]*rv4[y]*rv4[z]
                lT = math.log(rho)/math.log(R4)
                if l4 is None or lT < l4: l4 = lT
        if l4 is None: continue
        eff = l4*math.log(R4)/Rl
        if lam is None or eff < lam: lam = eff
    eps = lam - 1 if lam is not None else None
    q5l = math.log(H)/Rl
    if eps is None:
        clsx = 'NO-TRIPLE'
    else:
        clsx = 'CASE-1' if eps <= 0 else ('DEEP' if eps >= (q5l-1)/2 else 'MIDDLE!')
    rows.append((q5l, eps, clsx, tup, H, R))
rows.sort(key=lambda t: -t[0])
print("q5>1 tuples (q5, eps5, class, tuple):")
for (q5l, eps, clsx, tup, H, R) in rows[:25]:
    print(f"  {tup}: q5={q5l:.4f}  eps={eps if eps is None else round(eps,4)}  {clsx}  H={H} R={R}")
mid = [r for r in rows if r[2] == 'MIDDLE!']
print(f"middle-zone count: {len(mid)}")
c1 = sum(1 for r in rows if r[2] == 'CASE-1')
dp = sum(1 for r in rows if r[2] == 'DEEP')
print(f"CASE-1: {c1}  DEEP: {dp}")

# =================== N4: extended add-lift search 2+p^2+q^4 = r^k ===================
print("== Test N4: 2 + p^2 + q^4 = r^k, r odd =3 mod 8, non-PP, r<=1999, r^k<=1e18 ==")
CAP = 10**18
QR9 = {0, 1, 4, 7}
QR5 = {0, 1, 4}
QR7 = {0, 1, 2, 4}
def is_pp(r):
    for j in range(2, 41):
        b = round(r ** (1.0/j))
        for bb in (b-1, b, b+1):
            if bb >= 2 and bb**j == r: return True
    return False
sols = []
q4list_even = [q*q*q*q for q in range(2, 31623, 2)]
q4list_odd = [q*q*q*q for q in range(1, 31623, 2)]
for r in range(3, 2000, 8):
    if is_pp(r): continue
    k = 3
    while r**k <= CAP:
        N = r**k
        for lst, par in ((q4list_even, 1), (q4list_odd, 0)):
            for Q in lst:
                w = N - 2 - Q
                if w <= 0: break
                if (w % 9) not in QR9: continue
                if (w % 5) not in QR5: continue
                if (w % 7) not in QR7: continue
                p = math.isqrt(w)
                if p*p != w: continue
                if par == 1 and p % 2 == 0: continue
                if par == 0 and p % 2 == 1: continue
                q = math.isqrt(Q)
                if igcd(p, q) != 1 or igcd(p, r) != 1 or igcd(q, r) != 1: continue
                sols.append((r, k, p, q))
        k += 2
print(f"solutions: {len(sols)}")
for (r, k, p, q) in sorted(set(sols)):
    N = r**k
    R = rad_big(p)*rad_big(q)*rad_big(r)
    q5v = math.log(N)/math.log(R*2) if R*2 > 1 else 0
    print(f"  2 + {p}^2 + {q}^4 = {r}^{k}:  N={N}  rad-entries p,q,r = {rad_big(p)},{rad_big(q)},{rad_big(r)}")
