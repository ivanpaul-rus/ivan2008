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
def lam(t, R, cache):
    x, y, z = t
    g = igcd(igcd(abs(x), abs(y)), abs(z))
    rho = g * RR(abs(x)//g, cache) * RR(abs(y)//g, cache) * RR(abs(z)//g, cache)
    return math.log(rho)/math.log(R)
def abcq(t, cache):
    x, y, z = t
    g = igcd(igcd(abs(x), abs(y)), abs(z))
    rp = RR(abs(x)//g, cache) * RR(abs(y)//g, cache) * RR(abs(z)//g, cache)
    return math.log(max(abs(x), abs(y), abs(z)))/math.log(rp)

# =================== Q1: Manufacture audit over all known exceptional n=5 tuples ===================
print("== Q1: manufacture disjunction (DEEP or abc-hit triple) on all known exceptional n=5 tuples ==")
census = [(-25,-9,1,1,32), (-1,-1,9,25,-32), (-32,-1,-1,9,25), (-32,-1,-1,25,9),
          (-32,-1,9,25,-1), (-25,-9,1,32,1), (-25,1,1,32,-9), (-9,1,1,32,-25),
          (-1,-1,-1,-1,4), (1,1,1,1,-4), (-4,1,1,1,1), (-1,-1,-1,4,-1)]
family = []
for (p, q, r, k) in [(485,16,67,3), (20816,119,859,3), (19,8,4459,1), (125,8,19723,1)]:
    family.append((1, 1, p*p, q**4, -(r**k)))
allt = census + family
nok = 0
for tup in allt:
    H = max(abs(t) for t in tup)
    pc, nd = pc_nd(tup)
    cache = {}; R = 1
    for t in tup: R *= RR(t, cache)
    q5 = math.log(H)/math.log(R)
    tr = full_triples(tup)
    cache2 = {}
    lams = [lam(t, R, cache2) for t in tr]
    L5 = min(lams)
    eps = L5 - 1
    deep = eps >= (q5-1)/2
    qs = [abcq(t, cache2) for t in tr]
    qmax = max(qs)
    bound = 2*q5/(q5+1)
    ok = deep or (qmax > bound)
    nok += ok
    print(f"  {tup}: q5={q5:.4f} eps5={eps:.4f} DEEP={deep} maxq(T)={qmax:.4f} 2q5/(q5+1)={bound:.4f} disjunction={'OK' if ok else 'FAIL'}")
print(f"manufacture disjunction satisfied: {nok}/{len(allt)}")

# =================== Q2: extended family census + WP-14/WP-10 audit (r<=49999) ===================
print("== Q2: extended families r<=49999, k odd, non-PP, r^k<=1e18 ==")
LIM = 10**18; RMAX = 49999
def fam5_search():
    sols = []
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
                if p*p == t and p >= 2 and igcd(p, q) == 1 and igcd(p, r) == 1 and igcd(q, r) == 1:
                    sols.append((p, q, r))
                q += 1
            N *= r
    return sols
def fam6_search():
    sols = []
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
                if p*p == t and p >= 3 and igcd(p, q) == 1 and igcd(p, r) == 1 and igcd(q, r) == 1:
                    sols.append((p, q, r))
                q += 2
            N *= r
    return sols
s5 = fam5_search()
s6 = fam6_search()
print(f"n=5 family solutions: {len(s5)}; n=6 family solutions: {len(s6)}")
def audit5(sols):
    qbig = []; viol = []; violbig = 0
    for (p, q, r) in sols:
        k = 1
        while r**k < 2 + p*p + q**4: k += 1
        H = r**k
        tup = (1, 1, p*p, q**4, -H)
        pc, nd = pc_nd(tup)
        if not (pc and nd): continue
        cache = {}
        rr = RR(r, cache); rp = RR(p, cache); rq = RR(q, cache); rm1 = RR(H-1, cache)
        R = rp*rq*rr
        q5 = math.log(H)/math.log(R)
        ok = rr*rm1*rm1 >= rp*rq*H
        if q5 > 1:
            qbig.append((p, q, r, k, q5))
            if not ok:
                violbig += 1
                viol.append((p, q, r, k, q5))
        elif not ok:
            viol.append((p, q, r, k, q5))
    return qbig, viol, violbig
qb5, v5, vb5 = audit5(s5)
print(f"n=5: q5>1 members: {len(qb5)}: {[(p,q,r,k,round(q5,4)) for (p,q,r,k,q5) in qb5]}")
print(f"n=5: criterion violations among q5>1: {vb5}; all violations: {len(v5)}")
for (p, q, r, k, q5) in v5:
    print(f"  VIOLATION (n=5): 2 + {p}^2 + {q}^4 = {r}^{k}: q5={q5:.4f} (<1)")
def audit6(sols):
    qbig = []; violbig = 0
    for (p, q, r) in sols:
        k = 1
        while r**k < 3 + p*p + q**4: k += 1
        H = r**k
        tup = (1, 1, 1, p*p, q**4, -H)
        pc, nd = pc_nd(tup)
        if not (pc and nd): continue
        cache = {}
        rr = RR(r, cache); rp = RR(p, cache); rq = RR(q, cache); rm1 = RR(H-1, cache)
        R = rp*rq*rr
        q6 = math.log(H)/math.log(R)
        ok = rr*rm1*rm1 >= rp*rq*H
        if q6 > 1:
            qbig.append((p, q, r, k, q6))
            if not ok: violbig += 1
    return qbig, violbig
qb6, vb6 = audit6(s6)
print(f"n=6: q6>1 members: {len(qb6)}: {[(p,q,r,k,round(q6,4)) for (p,q,r,k,q6) in qb6]}")
print(f"n=6: criterion violations among q6>1: {vb6}")

v6list = []
for (p, q, r) in s6:
    k = 1
    while r**k < 3 + p*p + q**4: k += 1
    H = r**k
    cache = {}
    rr = RR(r, cache); rp = RR(p, cache); rq = RR(q, cache); rm1 = RR(H-1, cache)
    if not (rr*rm1*rm1 >= rp*rq*H):
        q6 = math.log(H)/math.log(rp*rq*rr)
        v6list.append((p, q, r, k, q6))
print(f"n=6: all criterion violations: {len(v6list)}")
for (p, q, r, k, q6) in v6list[:10]:
    print(f"  VIOLATION (n=6): 3 + {p}^2 + {q}^4 = {r}^{k}: q6={q6:.4f}")
for (p, q, r, k, q6) in qb6:
    H = r**k
    tup = (1, 1, 1, p*p, q**4, -H)
    cache = {}; R = 1
    for t in tup: R *= RR(t, cache)
    tr = full_triples(tup)
    cache2 = {}
    L6 = min(lam(t, R, cache2) for t in tr)
    eps = L6 - 1
    print(f"  3 + {p}^2 + {q}^4 = {r}^{k}: q6={q6:.4f} Lambda6={L6:.4f} eps6={eps:.4f} (q6-1)/2={(q6-1)/2:.4f} DEEP={eps >= (q6-1)/2}")

# =================== Q3: abc-hit prototype + embedding search (new avenue) ===================
print("== Q3: abc hits (a+b=c, c<=1e6, rad(a*b)<=100, q>1.25) and embedding into PC+ND 5-tuples ==")
N = 10**6; K = 100
A = []
for n in range(2, N+1):
    if rad(n) <= K: A.append(n)
print(f"|A| (n<=1e6, rad(n)<=100): {len(A)}")
As = set(A)
hits = []
ra = {n: rad(n) for n in A}
for i, a in enumerate(A):
    for b in A[i+1:]:
        c = a + b
        if c > N: break
        if igcd(a, b) != 1: continue
        rc = rad(c)
        qq = math.log(c)/math.log(ra[a]*ra[b]*rc)
        if qq > 1.25:
            hits.append((a, b, -c, qq))
print(f"abc hits found: {len(hits)}; top by quality:")
for h in sorted(hits, key=lambda t: -t[3])[:10]:
    print(f"  {h[0]} + {h[1]} + ({h[2]}) = 0: q = {h[3]:.4f}")
emb_ok = 0; emb_exc = []
for (x, y, z, qq) in hits:
    for (u, v, w) in itertools.permutations((x, y, z)):
        for t in (1, -1):
            for s in (1, -1):
                tup = (u, v-t, t, w-s, s)
                if 0 in tup: continue
                pc, nd = pc_nd(tup)
                if not (pc and nd): continue
                H = max(abs(m) for m in tup)
                if max(abs(u), abs(v), abs(w)) < H: continue
                emb_ok += 1
                cache = {}; R = 1
                for m in tup: R *= RR(m, cache)
                q5 = math.log(H)/math.log(R)
                if q5 > 1:
                    emb_exc.append((tup, qq, q5))
print(f"PC+ND usable embeddings: {emb_ok}; embeddings with q5>1: {len(emb_exc)}")
for (tup, qq, q5) in emb_exc[:10]:
    print(f"  EMBEDDED EXCEPTIONAL: {tup} from hit q={qq:.4f}: q5={q5:.4f}")
q5all = []
for (x, y, z, qq) in hits:
    for (u, v, w) in itertools.permutations((x, y, z)):
        for t in (1, -1):
            for s in (1, -1):
                tup = (u, v-t, t, w-s, s)
                if 0 in tup: continue
                pc, nd = pc_nd(tup)
                if not (pc and nd): continue
                H = max(abs(m) for m in tup)
                if max(abs(u), abs(v), abs(w)) < H: continue
                cache = {}; R = 1
                for m in tup: R *= RR(m, cache)
                q5all.append((math.log(H)/math.log(R), tup, qq))
q5all.sort(key=lambda e: -e[0])
print("top embedded q5 values (all < 1 expected):")
for (q5v, tup, qq) in q5all[:6]:
    print(f"  {tup} from hit q={qq:.4f}: q5={q5v:.4f}")
