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

case1 = []      # eps_deg <= 0  (abc-effective)
middle = []     # 0 < eps_deg < (q4-1)/2  (problematic zone)
deep = []       # eps_deg >= (q4-1)/2  (Finiteness-A scope)
n_qgt1 = 0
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
            n_qgt1 += 1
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
            marg = eps - (q4-1)/2
            if eps <= 0: case1.append((q4, eps, tup))
            elif marg < 0: middle.append((q4, eps, tup))
            else: deep.append((q4, eps, tup))

print(f"q>1 MITM tuples: {n_qgt1}")
print(f"Case-1 (eps<=0, abc-effective): {len(case1)}")
print(f"middle zone (0 < eps < (q4-1)/2): {len(middle)}")
print(f"deep (eps >= (q4-1)/2): {len(deep)}")
case1.sort(key=lambda t: -t[1])
print("top Case-1 tuples by eps (closest to 0 from below):")
for (q4, eps, tup) in case1[:8]:
    print(f"  {tup}: q4={q4:.4f}  eps={eps:.4f}")
middle.sort(key=lambda t: -t[1])
print("middle-zone tuples (Dichotomy Law refuters), worst first:")
for (q4, eps, tup) in middle[:12]:
    print(f"  {tup}: q4={q4:.4f}  eps={eps:.4f}  gap to 0: {eps:.4f}")
deep.sort(key=lambda t: -t[0])
print("top deep tuples by q4:")
for (q4, eps, tup) in deep[:6]:
    print(f"  {tup}: q4={q4:.4f}  eps={eps:.4f}  half-margin={eps-(q4-1)/2:+.4f}")
