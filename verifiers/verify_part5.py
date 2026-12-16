import itertools, math

SB = 800010
sieve = list(range(SB))
for i in range(2, SB):
    if sieve[i] == i:
        for j in range(2*i, SB, i):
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

def merge_data(tup, r, U, L, q4, i, j):
    k, l = [x for x in range(4) if x not in (i, j)]
    s = tup[i]+tup[j]
    rs = rad(s); w = math.log(rs); u = r[i]+r[j]
    HT = max(abs(s), abs(tup[k]), abs(tup[l]))
    return s, rs, w, u, HT

# ---------- Test K1: deflation toolkit + inflationary-merge statistics, census |a_i| <= 100 ----------
print("== Test K1: toolkit on census |a_i| <= 100 ==")
B = 100
cnt = 0; sf_pair_defl_viol = 0; lem252_viol = 0
infl_hist = {}; max_infl = 0; arg_max_infl = None
for a1 in range(-B, B+1):
    if a1 == 0: continue
    for a2 in range(a1+1, B+1):
        if a2 == 0 or igcd(a1, a2) != 1: continue
        for a3 in range(-B, B+1):
            if a3 == 0 or igcd(a1, a3) != 1 or igcd(a2, a3) != 1: continue
            a4 = -(a1+a2+a3)
            if a4 == 0 or abs(a4) > 3*B: continue
            if igcd(a1, a4) != 1 or igcd(a2, a4) != 1 or igcd(a3, a4) != 1: continue
            tup = (a1, a2, a3, a4)
            if any(sum(tup[i] for i in S) == 0
                   for r_ in range(1, 4) for S in itertools.combinations(range(4), r_)):
                continue
            cnt += 1
            H = max(abs(x) for x in tup); L = math.log(H)
            rade = [rad(x) for x in tup]
            r = [math.log(x) for x in rade]
            U = sum(r); q4 = L/U
            n_infl = 0
            for (i, j) in itertools.combinations(range(4), 2):
                s, rs, w, u, HT = merge_data(tup, r, U, L, q4, i, j)
                sqfree_pair = (rade[i] == abs(tup[i]) and abs(tup[i]) >= 2 and
                               rade[j] == abs(tup[j]) and abs(tup[j]) >= 2)
                infl = rade[i]*rade[j] < rs
                if sqfree_pair and not (rade[i]*rade[j] >= rs):
                    sf_pair_defl_viol += 1
                if infl:
                    n_infl += 1
                    hi, hj = math.log(abs(tup[i])), math.log(abs(tup[j]))
                    ki, kj = hi - r[i], hj - r[j]
                    if not (ki + kj > hi + hj - math.log(math.exp(hi)+math.exp(hj)) - 1e-9):
                        lem252_viol += 1
            infl_hist[n_infl] = infl_hist.get(n_infl, 0) + 1
            if n_infl > max_infl: max_infl, arg_max_infl = n_infl, tup
print(f"tuples: {cnt}")
print(f"Cor 25.1.1 (squarefree pair => deflationary) violations: {sf_pair_defl_viol}")
print(f"Lemma 25.2 (defect cost of inflationarity) violations: {lem252_viol}")
print(f"max #inflationary merges per tuple: {max_infl} of 6 at {arg_max_infl}")
print(f"distribution of #inflationary merges: {dict(sorted(infl_hist.items()))}")

# ---------- Test K2: case-(b) census, |a_i| <= 300 ----------
print("== Test K2: case-(b) census |a_i| <= 300 ==")
B = 300
cnt = 0; caseb = 0; maxq_caseb = 0.0; arg_caseb = None
allinf = 0; qgt1_caseb = 0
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
            if any(sum(tup[i] for i in S) == 0
                   for r_ in range(1, 4) for S in itertools.combinations(range(4), r_)):
                continue
            cnt += 1
            H = max(abs(x) for x in tup); L = math.log(H)
            rade = [rad(x) for x in tup]
            r = [math.log(x) for x in rade]
            U = sum(r); q4 = L/U
            imax = max(range(4), key=lambda i: abs(tup[i]))
            frozen = False; vis_all_inf = True
            all_inf = True
            for (i, j) in itertools.combinations(range(4), 2):
                k, l = [x for x in range(4) if x not in (i, j)]
                s = tup[i]+tup[j]; rs = rad(s)
                HT = max(abs(s), abs(tup[k]), abs(tup[l]))
                infl = rade[i]*rade[j] < rs
                if not infl: all_inf = False
                if HT <= 3: frozen = True
                visible = (imax in (k, l)) or (abs(s) >= H)
                if visible and HT > 3 and not infl: vis_all_inf = False
            if all_inf: allinf += 1
            if (not frozen) and vis_all_inf:
                caseb += 1
                if q4 > maxq_caseb: maxq_caseb, arg_caseb = q4, tup
                if q4 > 1: qgt1_caseb += 1
print(f"PC+ND 4-tuples (all odd): {cnt}")
print(f"all-inflationary tuples (Conjecture A'): {allinf}")
print(f"case-(b) tuples: {caseb}, max q = {maxq_caseb:.4f} at {arg_caseb}, with q>1: {qgt1_caseb}")

# ---------- Test K3: witness (-1, -9, 59, -49) ----------
print("== Test K3: witness anatomy (-1, -9, 59, -49) ==")
tup = (-1, -9, 59, -49)
H = 59; L = math.log(H)
rade = [rad(x) for x in tup]
r = [math.log(x) for x in rade]
U = sum(r)
print(f"R = {rade[0]*rade[1]*rade[2]*rade[3]}, q4 = {L/U:.4f}")
frozen = False; visinf = []
for (i, j) in itertools.combinations(range(4), 2):
    k, l = [x for x in range(4) if x not in (i, j)]
    s = tup[i]+tup[j]; rs = rad(s)
    HT = max(abs(s), abs(tup[k]), abs(tup[l]))
    infl = rade[i]*rade[j] < rs
    imax = 2
    visible = (imax in (k, l)) or (abs(s) >= H)
    kind = "FROZEN" if HT <= 3 else ("visible" if visible else "hidden")
    if HT <= 3: frozen = True
    if visible and HT > 3: visinf.append(infl)
    print(f"  merge {{{i+1},{j+1}}}: pair=({tup[i]},{tup[j]}) s={s:4d} rad(s)={rs:3d} rad(pair)={rade[i]*rade[j]:4d} "
          f"H_M={HT:3d} {kind:8s} {'inflationary' if infl else 'DEFLATIONARY'}")
print(f"frozen merge exists: {frozen}; all visible-applicable merges inflationary: {all(visinf)}")
print(f"=> case-(b) tuple with q4 = {L/U:.4f} <= 1 (Conjecture A consistent)")

# ---------- Test K4: adversarial MITM search for all-inflationary tuples ----------
print("== Test K4: MITM search for all-6-inflationary tuples ==")
N_POWER = 100000   # powerful-half entries up to here
N_PRIME = 50000    # primes (with smooth-neighbour test) up to here
pool_pos = set([1])
for m in range(3, N_POWER+1, 2):
    if rad(m)*rad(m) <= m:
        pool_pos.add(m)
for p in range(3, N_PRIME+1, 2):
    if sieve[p] == p and (rad(p+1) > p or rad(p-1) > p):
        pool_pos.add(p)
signed = sorted(pool_pos) + sorted(-m for m in pool_pos)
print(f"pool size (positive entries): {len(pool_pos)}, signed: {len(signed)}")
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
        if rx*radx[y] >= abs(x)+abs(y): continue      # Lemma 25.1 necessary condition
        rs = rad(s)
        if rx*radx[y] >= rs: continue                 # not inflationary
        pairs_kept += 1
        buckets.setdefault(s, []).append((x, y))
print(f"inflationary pairs kept: {pairs_kept}, distinct sums: {len(buckets)}")
found = []; near_miss = 0; best_partial = 0; best_tup = None
maxq_found = 0.0; argq_found = None; found_frozen = 0; found_caseb = 0; maxq_caseb_found = 0.0; found_qgt1 = 0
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
            rade = [rad(t) for t in tup]
            n_infl = 0
            for (i, j) in itertools.combinations(range(4), 2):
                if rade[i]*rade[j] < rad(tup[i]+tup[j]): n_infl += 1
            if n_infl == 6:
                found.append(tup)
                H = max(abs(t) for t in tup); U = sum(math.log(t) for t in rade)
                q = math.log(H)/U
                frozen = any(max(abs(tup[i]+tup[j]), abs(tup[k]), abs(tup[l])) <= 3
                             for (i, j) in itertools.combinations(range(4), 2)
                             for (k, l) in [tuple(x for x in range(4) if x not in (i, j))])
                if frozen:
                    found_frozen += 1
                else:
                    found_caseb += 1
                    if q > maxq_caseb_found: maxq_caseb_found = q
                    if q > 1: found_qgt1 += 1
                if q > maxq_found: maxq_found, argq_found = q, tup
            elif n_infl > best_partial:
                best_partial, best_tup = n_infl, tup
                if n_infl == 5: near_miss += 1
print(f"all-6-inflationary tuples found: {len(found)}; sample: {found[:5]}")
print(f"max q among them: {maxq_found:.4f} at {argq_found}")
print(f"of them: frozen-merge tuples: {found_frozen}; case-(b): {found_caseb}; case-(b) max q: {maxq_caseb_found:.4f}; case-(b) with q>1: {found_qgt1}")
print(f"best partial: {best_partial} of 6 inflationary at {best_tup} (5-of-6 near-misses: {near_miss})")
