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

# =================== N2b: transfer profiles of BOTH n=5 orphans ===================
def profile5(tup, label):
    H = max(abs(t) for t in tup)
    rade = [rad_big(t) for t in tup]
    R = 1
    for t in rade: R *= t
    Rl = math.log(R)
    qn = math.log(H)/Rl
    pc = all(igcd(tup[i], tup[j]) == 1 for i, j in itertools.combinations(range(5), 2))
    nd = all(sum(tup[i] for i in S) != 0 for r_ in range(1, 5) for S in itertools.combinations(range(5), r_))
    ev = [i for i in range(5) if tup[i] % 2 == 0]
    A = set(tup)
    S = [tup[i]+tup[j] for i, j in itertools.combinations(range(5), 2)]
    V = set(A) | set(S); V.discard(0)
    V = set(V) | set(-v for v in V)
    rv = {v: rad_big(v) for v in V}
    vl = sorted(V)
    lam = None; bind = None; nuse = 0
    for ii in range(len(vl)):
        x = vl[ii]
        for jj in range(ii, len(vl)):
            y = vl[jj]
            z = -(x+y)
            if z < y or z not in rv: continue
            if x*y*z == 0: continue
            if max(abs(x), abs(y), abs(z)) < H: continue
            nuse += 1
            rho = rv[x]*rv[y]*rv[z]
            lT = math.log(rho)/Rl
            if lam is None or lT < lam: lam, bind = lT, ('direct', x, y, z)
    npc = 0
    for (i, j) in itertools.combinations(range(5), 2):
        comp = [m for m in range(5) if m not in (i, j)]
        s = tup[i]+tup[j]
        t4 = (s, tup[comp[0]], tup[comp[1]], tup[comp[2]])
        H4 = max(abs(t) for t in t4)
        if H4 < H: continue
        if not all(igcd(t4[u], t4[v]) == 1 for u, v in itertools.combinations(range(4), 2)): continue
        npc += 1
        R4 = 1
        for t in t4: R4 *= rad_big(t)
        V4 = set(t4) | set(t4[u]+t4[v] for u, v in itertools.combinations(range(4), 2))
        V4.discard(0); V4 = set(V4) | set(-v for v in V4)
        rv4 = {v: rad_big(v) for v in V4}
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
        if eff < lam: lam, bind = eff, ('merge', i, j, s)
    eps = lam - 1
    cls = 'CASE-1' if eps <= 0 else ('DEEP' if eps >= (qn-1)/2 else 'MIDDLE!')
    print(f"{label}: H={H} R={R} q5={qn:.4f} PC={pc} ND={nd} even-entry-idx={ev}")
    print(f"   usable direct triples={nuse}, PC visible merges={npc}")
    print(f"   Lam5={lam:.4f}  eps5={eps:.4f}  (q5-1)/2={(qn-1)/2:.4f}  class={cls}  binding={bind}")
    return qn, eps, cls

print("== Test N2b: transfer profiles of both n=5 orphans ==")
profile5((1, 1, 235225, 65536, -300763), "orphan-1 (1,1,485^2,16^4,-67^3)")
profile5((1, 1, 20816**2, 119**4, -(859**3)), "orphan-2 (1,1,20816^2,119^4,-859^3)")
print("factorizations:")
for m in (300761, 300763, 65538, 235227, 633839779, 433305856, 200533921, 20816, 119, 859):
    print(f"  {m} = {pfactor(m)}")

# =================== N1b: formal-label intersection (unconditionality) ===================
print("== Test N1b: only the 25 identity triples are unconditional ==")

def _is_identity_label(L):
    ts = sorted(L)
    kinds = [t for (t, ix, sg) in ts]
    if kinds == ['a', 'a', 's']:
        _, (i1,), s1 = ts[0]; _, (i2,), s2 = ts[1]; _, (j1, j2), s3 = ts[2]
        return {i1, i2} == {j1, j2} and s1 == s2 and s3 == -s1
    if kinds == ['a', 's', 's']:
        _, (m,), sa = ts[0]; _, P, s1 = ts[1]; _, Q, s2 = ts[2]
        if len(P) == 2 and len(Q) == 2 and not (set(P) & set(Q)) and m not in P and m not in Q:
            if set(P) | set(Q) | {m} == set(range(5)) and s1 == s2 == sa:
                return True
        return False
    return False

def formal_labels(tup, triple):
    a = list(tup)
    x, y, z = triple
    ents = [x, y, z]
    def readings(v):
        out = []
        for i in range(5):
            if v == a[i]: out.append(('a', (i,), 1))
            if v == -a[i]: out.append(('a', (i,), -1))
        for i, j in itertools.combinations(range(5), 2):
            s = a[i]+a[j]
            if v == s: out.append(('s', (i, j), 1))
            if v == -s: out.append(('s', (i, j), -1))
        return out
    labels = set()
    for r0 in readings(ents[0]):
        for r1 in readings(ents[1]):
            for r2 in readings(ents[2]):
                lab = tuple(sorted([r0, r1, r2]))
                alt = tuple(sorted([(t, ix, -sg) for (t, ix, sg) in lab]))
                labels.add(min(lab, alt))
    return labels

random.seed(11)
B = 25
odds = [v for v in range(-B, B+1) if v % 2 != 0 and v != 0]
evens = [v for v in range(-B, B+1) if v % 2 == 0 and v != 0]
def gen_c(pool, k, acc, out):
    if len(acc) == k:
        out.append(tuple(acc)); return
    start = pool.index(acc[-1]) if acc and acc[-1] in pool else 0
    for v in pool[start:]:
        acc.append(v); gen_c(pool, k, acc, out); acc.pop()
cand = []
listA = []
gen_c(odds, 4, [], listA)
cand.extend(listA)
listO = []
gen_c(odds, 3, [], listO)
for ev in evens:
    for o3 in listO:
        cand.append(tuple(sorted(o3 + (ev,))))
random.shuffle(cand)
inter = None
n_pcnd = 0
pcmerge_hist = {}
label_hist = {}
checked = 0
for t4 in cand:
    if checked >= 2500 or n_pcnd >= 350: break
    a5 = -sum(t4)
    if a5 == 0 or abs(a5) > 3*B: continue
    tup = t4 + (a5,)
    checked += 1
    if not all(igcd(tup[i], tup[j]) == 1 for i, j in itertools.combinations(range(5), 2)): continue
    if any(sum(tup[i] for i in S) == 0 for r_ in range(1, 5) for S in itertools.combinations(range(5), r_)): continue
    n_pcnd += 1
    evi = [i for i in range(5) if tup[i] % 2 == 0][0]
    npc = 0
    for j in range(5):
        if j == evi: continue
        s = tup[evi]+tup[j]
        comp = [m for m in range(5) if m not in (evi, j)]
        if all(igcd(s, tup[m]) == 1 for m in comp): npc += 1
    pcmerge_hist[npc] = pcmerge_hist.get(npc, 0) + 1
    A = set(tup)
    S = [tup[i]+tup[j] for i, j in itertools.combinations(range(5), 2)]
    V = set(A) | set(S); V.discard(0)
    V = set(V) | set(-v for v in V)
    vl = sorted(V)
    labset = set()
    nonid_here = 0
    for ii in range(len(vl)):
        x = vl[ii]
        for jj in range(ii, len(vl)):
            y = vl[jj]
            z = -(x+y)
            if z < y or z not in V: continue
            if x*y*z == 0: continue
            labs = formal_labels(tup, (x, y, z))
            labset |= labs
            for L in labs:
                if not _is_identity_label(L):
                    nonid_here += 1
                    key = tuple(sorted((t, ix) for (t, ix, sg) in L))
                    label_hist[key] = label_hist.get(key, 0) + 1
    inter = labset if inter is None else (inter & labset)
print(f"sampled PC+ND tuples: {n_pcnd}")
print(f"formal labels present in EVERY tuple: {len(inter)}")
idcnt = sum(1 for L in inter if _is_identity_label(L))
print(f"  of which identity-form labels: {idcnt}")
nonid_inter = [L for L in inter if not _is_identity_label(L)]
print(f"  NON-identity labels in intersection: {len(nonid_inter)} {nonid_inter[:5]}")
print(f"#PC-merge histogram (merges {'{ev,j}'}) over census: {dict(sorted(pcmerge_hist.items()))}")
print("top non-identity formal labels (index-spec, count):")
for (key, cnt) in sorted(label_hist.items(), key=lambda t: -t[1])[:12]:
    print(f"  {key}: {cnt}")

# =================== N4b: extended add-lift search, r = 3,7 mod 8 ===================
print("== Test N4b: 2 + p^2 + q^4 = r^k, r odd in {3,7} mod 8, non-PP, r<=1999, r^k<=1e18 ==")
CAP = 10**18
QR9 = {0, 1, 4, 7}; QR5 = {0, 1, 4}; QR7 = {0, 1, 2, 4}
def is_pp(r):
    for j in range(2, 41):
        b = round(r ** (1.0/j))
        for bb in (b-1, b, b+1):
            if bb >= 2 and bb**j == r: return True
    return False
q4e = [q*q*q*q for q in range(2, 31623, 2)]
q4o = [q*q*q*q for q in range(1, 31623, 2)]
sols = set()
for r in range(3, 2000, 2):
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
                p = math.isqrt(w)
                if p*p != w: continue
                if (p % 2) != ppar: continue
                q4rt = math.isqrt(math.isqrt(Q))
                if q4rt**4 != Q: continue
                if igcd(p, q4rt) != 1 or igcd(p, r) != 1 or igcd(q4rt, r) != 1: continue
                sols.add((r, k, p, q4rt))
        k += 2
print(f"solutions: {len(sols)}")
for (r, k, p, q) in sorted(sols):
    N = r**k
    R5 = rad_big(p)*rad_big(q)*rad_big(r)
    q5 = math.log(N)/math.log(R5)
    tup = (1, 1, p*p, q**4, -N)
    nd = all(sum(tup[i] for i in S) != 0 for r_ in range(1, 5) for S in itertools.combinations(range(5), r_))
    print(f"  2 + {p}^2 + {q}^4 = {r}^{k}:  q5={q5:.4f}  R5={R5}  rad(p)={rad_big(p)} rad(q)={rad_big(q)} rad(r)={rad_big(r)}  ND={nd}")
