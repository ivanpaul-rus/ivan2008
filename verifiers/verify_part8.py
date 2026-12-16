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

# =================== Test M1 (WP-1): MITM stratum re-audit under Lambda-plus ===================
print("== Test M1: MITM q>1 stratum -- Part VI inventory (pairing+diagonal, naive) vs full brute force vs g-corrected ==")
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

def closure4(tup, rade):
    H = max(abs(t) for t in tup)
    Rl = math.log(rade[0]*rade[1]*rade[2]*rade[3])
    rc = {}
    def RR(v):
        if v in rc: return rc[v]
        r = rad(v)
        rc[v] = r
        return r
    A = set(tup)
    S = [tup[i]+tup[j] for i, j in itertools.combinations(range(4), 2)]
    V = set(A) | set(S); V.discard(0)
    V = set(V) | set(-v for v in V)
    vl = sorted(V); Vs = set(vl)
    lam_pd_n = None
    for (i, j) in itertools.combinations(range(4), 2):
        k, l = [m for m in range(4) if m not in (i, j)]
        s = tup[i]+tup[j]
        if max(abs(s), abs(tup[k]), abs(tup[l])) < H: continue
        lam = math.log(rade[k]*rade[l]*RR(s))/Rl
        if lam_pd_n is None or lam < lam_pd_n: lam_pd_n = lam
    for p in range(4):
        for j in range(4):
            if j == p: continue
            t = 2*tup[p] + tup[j]
            if t == 0: continue
            if not any(tup[m] == t for m in range(4) if m != p and m != j): continue
            s = tup[p]+tup[j]
            if s == 0: continue
            if max(abs(tup[p]), abs(t), abs(s)) < H: continue
            lam = math.log(rade[p]*RR(t)*RR(s))/Rl
            if lam < lam_pd_n: lam_pd_n = lam
    lam_n = None; lam_c = None; ntrip = 0; ngt1 = 0
    for ii in range(len(vl)):
        x = vl[ii]
        for jj in range(ii, len(vl)):
            y = vl[jj]
            z = -(x+y)
            if z < y or z not in Vs: continue
            if x*y*z == 0: continue
            if max(abs(x), abs(y), abs(z)) < H: continue
            ntrip += 1
            g = igcd(igcd(abs(x), abs(y)), abs(z))
            if g > 1: ngt1 += 1
            rho_n = RR(x)*RR(y)*RR(z)
            lT = math.log(rho_n)/Rl
            if lam_n is None or lT < lam_n: lam_n = lT
            rho_c = g*RR(x//g)*RR(y//g)*RR(z//g)
            lT = math.log(rho_c)/Rl
            if lam_c is None or lT < lam_c: lam_c = lT
    return lam_pd_n, lam_n, lam_c, ntrip, ngt1

def classify(lam, q4):
    if lam is None: return 'no-triple'
    eps = lam - 1
    if eps <= 0: return 'CASE-1'
    if eps < (q4-1)/2: return 'MIDDLE'
    return 'DEEP'

n_q = 0
cnt_pd = {}; cnt_nf = {}; cnt_cf = {}
changes = []
worst_c1 = None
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
            q4 = math.log(H)/math.log(R)
            lpd, ln, lc, ntrip, ng1 = closure4(tup, rade)
            c_pd, c_nf, c_cf = classify(lpd, q4), classify(ln, q4), classify(lc, q4)
            cnt_pd[c_pd] = cnt_pd.get(c_pd, 0)+1
            cnt_nf[c_nf] = cnt_nf.get(c_nf, 0)+1
            cnt_cf[c_cf] = cnt_cf.get(c_cf, 0)+1
            if c_cf != c_pd:
                changes.append((tup, q4, lpd, lc, c_pd, c_cf))
            if c_cf == 'CASE-1' and (worst_c1 is None or lc > worst_c1[2]):
                worst_c1 = (tup, q4, lc)
print(f"q>1 MITM tuples: {n_q}")
print(f"class counts, Part VI inventory (pairing+diagonal, naive): {cnt_pd}")
print(f"class counts, full C4 brute force (naive):                 {cnt_nf}")
print(f"class counts, full C4 brute force (g-corrected Lambda+):   {cnt_cf}")
print(f"tuples whose class changes under the corrected constant: {len(changes)}")
for (tup, q4, lpd, lc, c0, c1) in sorted(changes, key=lambda t: -t[1])[:12]:
    print(f"  {tup}: q4={q4:.4f}  Lam_PD={lpd:.4f} ({c0}) -> Lam+={lc:.4f} ({c1})")
if worst_c1:
    print(f"worst corrected Case-1 survivor: {worst_c1[0]} q4={worst_c1[1]:.4f} Lam+={worst_c1[2]:.4f}")

# =================== Test M2 (WP-2a): n=5 census B=40 under Lambda-plus ===================
print("== Test M2: n=5 census B=40, q5>1 tuples, g-corrected classification ==")
B = 40
odds = [v for v in range(-B, B+1) if v % 2 != 0 and v != 0]
evens = [v for v in range(-B, B+1) if v % 2 == 0 and v != 0]
def gen_c(pool, k, acc, out):
    if len(acc) == k:
        out.append(tuple(acc)); return
    start = pool.index(acc[-1]) if acc and acc[-1] in pool else 0
    for v in pool[start:]:
        acc.append(v); gen_c(pool, k, acc, out); acc.pop()
cand = []
listA = []; gen_c(odds, 4, [], listA); cand.extend(listA)
listO = []; gen_c(odds, 3, [], listO)
for ev in evens:
    for o3 in listO:
        cand.append(tuple(sorted(o3 + (ev,))))
n_par = len(cand)
n_pcnd = 0
qgt = []
for t4 in cand:
    a5 = -sum(t4)
    if a5 == 0 or abs(a5) > 4*B: continue
    tup = t4 + (a5,)
    if not all(igcd(tup[i], tup[j]) == 1 for i, j in itertools.combinations(range(5), 2)): continue
    if any(sum(tup[i] for i in S) == 0 for r_ in range(1, 5) for S in itertools.combinations(range(5), r_)): continue
    n_pcnd += 1
    H = max(abs(t) for t in tup)
    R = 1
    for t in tup: R *= rad(t)
    if R >= H: continue
    qgt.append(tup)
print(f"parity-legal candidates: {n_par}, PC+ND: {n_pcnd}, q5>1: {len(qgt)}")

def profile5_full(tup):
    H = max(abs(t) for t in tup)
    rc = {t: rad(t) for t in tup}
    def RR(v):
        if v in rc: return rc[v]
        r = rad(v)
        rc[v] = r
        return r
    R = 1
    for t in tup: R *= RR(t)
    Rl = math.log(R)
    qn = math.log(H)/Rl
    A = set(tup)
    Sv = [tup[i]+tup[j] for i, j in itertools.combinations(range(5), 2)]
    V = set(A) | set(Sv); V.discard(0)
    V = set(V) | set(-v for v in V)
    vl = sorted(V); Vs = set(vl)
    lam_n = None; lam_c = None
    for ii in range(len(vl)):
        x = vl[ii]
        for jj in range(ii, len(vl)):
            y = vl[jj]
            z = -(x+y)
            if z < y or z not in Vs: continue
            if x*y*z == 0: continue
            if max(abs(x), abs(y), abs(z)) < H: continue
            g = igcd(igcd(abs(x), abs(y)), abs(z))
            lT = math.log(RR(x)*RR(y)*RR(z))/Rl
            if lam_n is None or lT < lam_n: lam_n = lT
            lT = math.log(g*RR(x//g)*RR(y//g)*RR(z//g))/Rl
            if lam_c is None or lT < lam_c: lam_c = lT
    npc = 0
    evi = [i for i in range(5) if tup[i] % 2 == 0][0]
    for j in range(5):
        if j == evi: continue
        s = tup[evi]+tup[j]
        comp = [m for m in range(5) if m not in (evi, j)]
        if not all(igcd(s, tup[m]) == 1 for m in comp): continue
        t4 = (s,) + tuple(tup[m] for m in comp)
        H4 = max(abs(t) for t in t4)
        if H4 < H: continue
        npc += 1
        R4 = 1
        for t in t4: R4 *= RR(t)
        R4l = math.log(R4)
        V4 = set(t4) | set(t4[u]+t4[v] for u, v in itertools.combinations(range(4), 2))
        V4.discard(0); V4 = set(V4) | set(-v for v in V4)
        w4 = sorted(V4); Ws = set(w4)
        l4n = None; l4c = None
        for ii in range(len(w4)):
            x = w4[ii]
            for jj in range(ii, len(w4)):
                y = w4[jj]
                z = -(x+y)
                if z < y or z not in Ws: continue
                if x*y*z == 0: continue
                if max(abs(x), abs(y), abs(z)) < H4: continue
                g = igcd(igcd(abs(x), abs(y)), abs(z))
                lT = math.log(RR(x)*RR(y)*RR(z))/R4l
                if l4n is None or lT < l4n: l4n = lT
                lT = math.log(g*RR(x//g)*RR(y//g)*RR(z//g))/R4l
                if l4c is None or lT < l4c: l4c = lT
        if l4n is not None:
            eff = l4n*R4l/Rl
            if lam_n is None or eff < lam_n: lam_n = eff
        if l4c is not None:
            eff = l4c*R4l/Rl
            if lam_c is None or eff < lam_c: lam_c = eff
    return qn, lam_n, lam_c, npc

for tup in sorted(qgt, key=lambda t: -max(abs(x) for x in t)):
    qn, ln, lc, npc = profile5_full(tup)
    def cls(lam):
        eps = lam - 1
        if eps <= 0: return eps, 'CASE-1'
        if eps >= (qn-1)/2: return eps, 'DEEP'
        return eps, 'MIDDLE!'
    en, cn = cls(ln); ec, cc = cls(lc)
    print(f"  {tup}: q5={qn:.4f}  naive Lam={ln:.4f} ({cn})  Lambda+={lc:.4f} eps={ec:+.4f} ({cc})  PCmerges={npc}")

# =================== Test M3 (WP-2b): d-vector realizability -- normal forms at n=5 ===================
print("== Test M3: realizable d-vectors c - c5*1 for signed-subset vector triples ==")
vecs = []
for i in range(5):
    for sg in (1, -1):
        w = [0]*5; w[i] = sg
        vecs.append(tuple(w))
for i, j in itertools.combinations(range(5), 2):
    for sg in (1, -1):
        w = [0]*5; w[i] = sg; w[j] = sg
        vecs.append(tuple(w))
D = {}
for combo in itertools.combinations_with_replacement(range(len(vecs)), 3):
    c = [sum(vecs[t][k] for t in combo) for k in range(5)]
    c5 = c[4]
    d = tuple(c[k]-c5 for k in range(4))
    D.setdefault(d, 0)
    D[d] += 1
print(f"total realizable d-vectors (incl. d=0): {len(D)}")
sup = {}
for d in D:
    s = sum(1 for x in d if x != 0)
    sup[s] = sup.get(s, 0)+1
print(f"breakdown by support size: {dict(sorted(sup.items()))}")
d2 = sorted(d for d in D if sum(1 for x in d if x != 0) == 2)
print(f"support-2 d-vectors ({len(d2)}), each forcing |b_i|,|b_j| <= 6:")
for d in d2: print(f"   {d}")
d3 = sorted(d for d in D if sum(1 for x in d if x != 0) == 3)
print(f"support-3 count: {len(d3)}; support-4 count: {sup.get(4, 0)}")
