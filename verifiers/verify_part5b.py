import math, itertools

def rad(m):
    m = abs(m); r = 1; d = 2
    while d*d <= m:
        if m % d == 0:
            r *= d
            while m % d == 0: m //= d
        d += 1
    if m > 1: r *= m
    return r

def igcd(a, b):
    while b: a, b = b, a % b
    return abs(a)

# Test K5: integral points on  1 + p^2 + q^4 = r^k  (odd p,q; r odd; k odd)
print("== Test K5: surface 1 + p^2 + q^4 = r^k, r odd in [3,99], q <= 3e6 ==")
sols = []
QCAP = 3_000_000
PMAX = 10**16
for r in range(3, 100, 2):
    k = 3
    while r**k <= PMAX:
        if r**k > 1:
            qmax = min(QCAP, int((r**k)**0.25) + 2)
            rq4 = r**k
            for q in range(1, qmax+2, 2):
                v = rq4 - q**4 - 1
                if v <= 0: break
                p = math.isqrt(v)
                if p*p == v and p % 2 == 1 and p > 0:
                    if igcd(p, q) == 1 and igcd(p, r) == 1 and igcd(q, r) == 1:
                        H = rq4
                        R = rad(1)*rad(p*p)*rad(q*q*q*q)*rad(rq4)
                        q4 = math.log(H)/math.log(R)
                        tup = (1, p*p, q**4, -rq4)
                        pc = all(igcd(tup[i], tup[j]) == 1 for i, j in itertools.combinations(range(4), 2))
                        nd = all(sum(tup[i] for i in S) != 0
                                 for rr in range(1, 4) for S in itertools.combinations(range(4), rr))
                        rade = [rad(t) for t in tup]
                        ninfl = sum(1 for (i, j) in itertools.combinations(range(4), 2)
                                    if rade[i]*rade[j] < rad(tup[i]+tup[j]))
                        sols.append((r, k, p, q, round(q4, 4), pc, nd, ninfl))
        k += 2
sols.sort(key=lambda t: -t[4])
print(f"solutions found: {len(sols)}")
for s in sols:
    r, k, p, q, q4, pc, nd, ninfl = s
    print(f"  1 + {p}^2 + {q}^4 = {r}^{k}:  tuple (1, {p*p}, {q**4}, -{r**k})  "
          f"q4={q4}  PC={pc} ND={nd} inflationary merges: {ninfl}/6")
