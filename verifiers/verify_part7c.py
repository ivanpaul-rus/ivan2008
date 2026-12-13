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
def Rad(v, rv):
    if v in rv: return rv[v]
    r = rad_big(v) if abs(v) >= SB else rad(v)
    rv[v] = r
    return r

def profile5_corrected(tup, label, rv=None):
    H = max(abs(t) for t in tup)
    if rv is None: rv = {}
    rl = [Rad(t, rv) for t in tup]
    R = 1
    for t in rl: R *= t
    Rl = math.log(R)
    qn = math.log(H)/Rl
    pc = all(igcd(tup[i], tup[j]) == 1 for i, j in itertools.combinations(range(5), 2))
    nd = all(sum(tup[i] for i in S) != 0 for r_ in range(1, 5) for S in itertools.combinations(range(5), r_))
    A = set(tup)
    S = [tup[i]+tup[j] for i, j in itertools.combinations(range(5), 2)]
    V = set(A) | set(S); V.discard(0)
    V = set(V) | set(-v for v in V)
    vl = sorted(V)
    Vs = set(vl)
    lam_n = None; lam_c = None; bind_n = None; bind_c = None
    for ii in range(len(vl)):
        x = vl[ii]
        for jj in range(ii, len(vl)):
            y = vl[jj]
            z = -(x+y)
            if z < y or z not in Vs: continue
            if x*y*z == 0: continue
            if max(abs(x), abs(y), abs(z)) < H: continue
            g = igcd(igcd(abs(x), abs(y)), abs(z))
            rx, ry, rz = Rad(x, rv), Rad(y, rv), Rad(z, rv)
            rho_n = rx*ry*rz
            lT_n = math.log(rho_n)/Rl
            if lam_n is None or lT_n < lam_n: lam_n, bind_n = lT_n, ('direct', x, y, z, 'g=%d' % g)
            xp, yp, zp = x//g, y//g, z//g
            rho_c = g*Rad(xp, rv)*Rad(yp, rv)*Rad(zp, rv)
            lT_c = math.log(rho_c)/Rl
            if lam_c is None or lT_c < lam_c: lam_c, bind_c = lT_c, ('direct', x, y, z, 'g=%d' % g)
    for (i, j) in itertools.combinations(range(5), 2):
        comp = [m for m in range(5) if m not in (i, j)]
        s = tup[i]+tup[j]
        t4 = (s, tup[comp[0]], tup[comp[1]], tup[comp[2]])
        H4 = max(abs(t) for t in t4)
        if H4 < H: continue
        if not all(igcd(t4[u], t4[v]) == 1 for u, v in itertools.combinations(range(4), 2)): continue
        R4 = 1
        for t in t4: R4 *= Rad(t, rv)
        R4l = math.log(R4)
        V4 = set(t4) | set(t4[u]+t4[v] for u, v in itertools.combinations(range(4), 2))
        V4.discard(0); V4 = set(V4) | set(-v for v in V4)
        w4 = sorted(V4)
        l4n = None; l4c = None
        for ii in range(len(w4)):
            x = w4[ii]
            for jj in range(ii, len(w4)):
                y = w4[jj]
                z = -(x+y)
                if z < y or z not in V4: continue
                if x*y*z == 0: continue
                if max(abs(x), abs(y), abs(z)) < H4: continue
                g = igcd(igcd(abs(x), abs(y)), abs(z))
                rho_n = Rad(x, rv)*Rad(y, rv)*Rad(z, rv)
                lT = math.log(rho_n)/R4l
                if l4n is None or lT < l4n: l4n = lT
                rho_c = g*Rad(x//g, rv)*Rad(y//g, rv)*Rad(z//g, rv)
                lT = math.log(rho_c)/R4l
                if l4c is None or lT < l4c: l4c = lT
        if l4n is not None:
            eff = l4n*R4l/Rl
            if lam_n is None or eff < lam_n: lam_n, bind_n = eff, ('merge', i, j, s)
        if l4c is not None:
            eff = l4c*R4l/Rl
            if lam_c is None or eff < lam_c: lam_c, bind_c = eff, ('merge', i, j, s)
    def cls(lam):
        eps = lam - 1
        if eps <= 0: return eps, 'CASE-1'
        if eps >= (qn-1)/2: return eps, 'DEEP'
        return eps, 'MIDDLE!'
    en, cn = cls(lam_n); ec, cc = cls(lam_c)
    print(f"{label}: H={H} R={R} q5={qn:.4f} PC={pc} ND={nd}")
    print(f"   naive : Lam={lam_n:.4f} eps={en:+.4f} class={cn}  binding={bind_n}")
    print(f"   g-corr: Lam={lam_c:.4f} eps={ec:+.4f} class={cc}  binding={bind_c}")
    return qn, lam_n, lam_c, cn, cc

print("== Test N5a: n=5 census B=25, q5>1 tuples, naive vs g-corrected Lambda ==")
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
listA = []; gen_c(odds, 4, [], listA); cand.extend(listA)
listO = []; gen_c(odds, 3, [], listO)
for ev in evens:
    for o3 in listO:
        cand.append(tuple(sorted(o3 + (ev,))))
n_par = len(cand)
n_pcnd = 0
qgt = []
rv_shared = {}
for t4 in cand:
    a5 = -sum(t4)
    if a5 == 0 or abs(a5) > 4*B: continue
    tup = t4 + (a5,)
    if not all(igcd(tup[i], tup[j]) == 1 for i, j in itertools.combinations(range(5), 2)): continue
    if any(sum(tup[i] for i in S) == 0 for r_ in range(1, 5) for S in itertools.combinations(range(5), r_)): continue
    n_pcnd += 1
    H = max(abs(t) for t in tup)
    R = 1
    for t in tup: R *= Rad(t, rv_shared)
    if R >= H: continue
    qgt.append(tup)
print(f"parity-legal candidates: {n_par}, PC+ND: {n_pcnd}, q5>1 (H>R): {len(qgt)}")
for tup in sorted(qgt, key=lambda t: -max(abs(x) for x in t)):
    profile5_corrected(tup, f"census {tup}", rv_shared)

print("== Test N5b: both orphans, naive vs g-corrected ==")
profile5_corrected((1, 1, 235225, 65536, -300763), "orphan-1 (1,1,485^2,16^4,-67^3)")
profile5_corrected((1, 1, 20816**2, 119**4, -(859**3)), "orphan-2 (1,1,20816^2,119^4,-859^3)")

print("== Test N6: n=4 flagships, naive vs g-corrected closure constant ==")
def profile4(tup, label):
    H = max(abs(t) for t in tup)
    rv = {}
    R = 1
    for t in tup: R *= Rad(t, rv)
    Rl = math.log(R)
    qn = math.log(H)/Rl
    A = set(tup)
    S = [tup[i]+tup[j] for i, j in itertools.combinations(range(4), 2)]
    V = set(A) | set(S); V.discard(0)
    V = set(V) | set(-v for v in V)
    vl = sorted(V)
    lam_n = None; lam_c = None; bn = None; bc = None
    for ii in range(len(vl)):
        x = vl[ii]
        for jj in range(ii, len(vl)):
            y = vl[jj]
            z = -(x+y)
            if z < y or z not in V: continue
            if x*y*z == 0: continue
            if max(abs(x), abs(y), abs(z)) < H: continue
            g = igcd(igcd(abs(x), abs(y)), abs(z))
            rho_n = Rad(x, rv)*Rad(y, rv)*Rad(z, rv)
            lT = math.log(rho_n)/Rl
            if lam_n is None or lT < lam_n: lam_n, bn = lT, (x, y, z, 'g=%d' % g)
            rho_c = g*Rad(x//g, rv)*Rad(y//g, rv)*Rad(z//g, rv)
            lT = math.log(rho_c)/Rl
            if lam_c is None or lT < lam_c: lam_c, bc = lT, (x, y, z, 'g=%d' % g)
    def cls(lam):
        eps = lam - 1
        if eps <= 0: return eps, 'CASE-1'
        if eps >= (qn-1)/2: return eps, 'DEEP'
        return eps, 'MIDDLE!'
    en, cn = cls(lam_n); ec, cc = cls(lam_c)
    print(f"{label}: H={H} q4={qn:.4f}")
    print(f"   naive : Lam0={lam_n:.4f} eps0={en:+.4f} class={cn}  binding={bn}")
    print(f"   g-corr: Lam0={lam_c:.4f} eps0={ec:+.4f} class={cc}  binding={bc}")

profile4((-27, 1, 1, 25), "n=4 record (-27,1,1,25)")
profile4((1, 5041, 14641, -19683), "n=4 deep Nagell (1,71^2,11^4,-3^9)")
profile4((343, 58081, 625, -59049), "n=4 Case-1 flagship (7^3,241^2,5^4,-3^10)")
profile4((-245, 1, 1, 243), "Depth-Law refuter (-245,1,1,243)")
profile4((1, 50653, -50625, -29), "Half-Depth worst (1,37^3,-15^4,-29)")
