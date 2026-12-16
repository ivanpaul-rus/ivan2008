from fractions import Fraction as F
import itertools, math, random

# ---------- helpers (same conventions as verify_part2.py) ----------
SB = 400010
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

# ---------- Test A: Prop 13.1 (pair-sum rigidity + total coprimality), census |a_i| <= 60 ----------
print("== Test A: Prop 13.1 pair-sum rigidity and coprimality, census |a_i| <= 60 ==")
B = 60
checked = 0; fail = 0
for a1 in range(-B, B+1):
    if a1 == 0: continue
    for a2 in range(a1+1, B+1):
        if a2 == 0 or igcd(a1, a2) != 1: continue
        for a3 in range(-B, B+1):
            if a3 == 0 or igcd(a1, a3) != 1 or igcd(a2, a3) != 1: continue
            a4 = -(a1+a2+a3)
            if a4 == 0 or abs(a4) > 4*B: continue
            if any(igcd(x, a4) != 1 for x in (a1, a2, a3)): continue
            tup = (a1, a2, a3, a4)
            if any(sum(tup[i] for i in S) == 0
                   for r_ in range(1, 4) for S in itertools.combinations(range(4), r_)):
                continue
            checked += 1
            for (i, j, k, l) in [(0,1,2,3), (0,2,1,3), (0,3,1,2)]:
                s = tup[i] + tup[j]
                if s == 0: fail += 1; break
                if s != -(tup[k] + tup[l]): fail += 1; break          # collapse
                if igcd(s, tup[k]) != 1 or igcd(s, tup[l]) != 1:      # coprimality
                    fail += 1; break
                if igcd(abs(s), tup[k]*tup[l]) != 1: fail += 1; break
print(f"PC+ND 4-tuples checked: {checked}, violations of Prop 13.1: {fail}")

# ---------- Test B: Lemma 13.2 defect characterization, same census ----------
print("== Test B: Lemma 13.2  Delta > R_log  <=>  sum(kappa_i) > h_min + h_max ==")
mismatch = 0; exc_cnt = 0; checked2 = 0
for a1 in range(-B, B+1):
    if a1 == 0: continue
    for a2 in range(a1+1, B+1):
        if a2 == 0 or igcd(a1, a2) != 1: continue
        for a3 in range(-B, B+1):
            if a3 == 0 or igcd(a1, a3) != 1 or igcd(a2, a3) != 1: continue
            a4 = -(a1+a2+a3)
            if a4 == 0 or abs(a4) > 4*B: continue
            if any(igcd(x, a4) != 1 for x in (a1, a2, a3)): continue
            tup = (a1, a2, a3, a4)
            if any(sum(tup[i] for i in S) == 0
                   for r_ in range(1, 4) for S in itertools.combinations(range(4), r_)):
                continue
            checked2 += 1
            hs = sorted(math.log(abs(x)) for x in tup)
            Delta = hs[1] + hs[2]
            Rl = sum(math.log(rad(x)) for x in tup)
            Ksum = sum(math.log(abs(x)/rad(x)) for x in tup)
            direct = Delta > Rl
            defect = Ksum > hs[0] + hs[3]
            if direct != defect: mismatch += 1
            if direct: exc_cnt += 1
print(f"checked: {checked2}, mismatches: {mismatch}, exceptional-stratum size: {exc_cnt}")

# ---------- Test C: Lemma 13.8 identity  s12*s13*s14 = a1*sigma2' + sigma3' ----------
print("== Test C: identity (a1+a2)(a1+a3)(a1+a4) = a1*(a2a3+a2a4+a3a4) + a2a3a4 ==")
random.seed(7)
bad = 0
for _ in range(10000):
    x, y, z = (random.randint(-10**6, 10**6) or 1 for _ in range(3))
    t = (x, y, z, -(x+y+z))
    if 0 in t: continue
    lhs = (t[0]+t[1])*(t[0]+t[2])*(t[0]+t[3])
    rhs = t[0]*(t[1]*t[2] + t[1]*t[3] + t[2]*t[3]) + t[1]*t[2]*t[3]
    if lhs != rhs: bad += 1
print(f"random 4-tuples tested: 10000, identity failures: {bad}")

# ---------- Test D: three-pairing PR'' profile, census |a_i| <= 100 ----------
print("== Test D: census |a_i| <= 100 -- three-pairing delta_min, strata, induced-triple quality ==")
B = 100
cnt = 0; exc = 0; bal = 0
maxq = 0.0; bestq = None
maxq_bal = 0.0; best_bal = None
maxq_bal_mid = 0.0              # within {Delta<=R} and {H <= |a2|*|a3|}: Prop 13.3 predicts <= 1
min_dmin = None; arg_dmin = None
min_dmin_exc = None             # within regime R <= H
maxq_dmin_le = {}               # Pareto: max quality per delta_min bucket of width 0.1
max_qtri = 0.0; arg_qtri = None
max_qtri_big = 0.0; arg_qtri_big = None
escape = 0                      # H > |a2|*|a3| (middle product smaller than max)
qgt1 = []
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
            nd = True
            for r_ in range(1, 4):
                for S in itertools.combinations(range(4), r_):
                    if sum(tup[i] for i in S) == 0: nd = False; break
                if not nd: break
            if not nd: continue
            cnt += 1
            H = max(abs(x) for x in tup); Hl = math.log(H)
            Rl = sum(math.log(rad(x)) for x in tup)
            R = math.exp(Rl) if Rl < 700 else float('inf')
            q = Hl/Rl
            hs = sorted(abs(x) for x in tup)
            mid_prod = hs[1]*hs[2]
            Delta = math.log(hs[1]) + math.log(hs[2])
            is_exc = Delta > Rl
            if is_exc: exc += 1
            else: bal += 1
            if H > mid_prod: escape += 1
            # three pairings
            sums = [tup[0]+tup[1], tup[0]+tup[2], tup[0]+tup[3]]
            rads = [rad(s) for s in sums]
            dmin = min(math.log(rr) for rr in rads)/Hl
            # induced triple quality, best pairing: (s_ij, a_k, a_l), rad = rad(s)*rad(a_k)*rad(a_l)
            qt_best = None
            for (i, j, k, l) in [(0,1,2,3), (0,2,1,3), (0,3,1,2)]:
                s = tup[i]+tup[j]
                rtri = rad(s)*rad(tup[k])*rad(tup[l])
                qt = Hl/math.log(rtri)
                if qt_best is None or qt < qt_best: qt_best = qt
            if qt_best > max_qtri: max_qtri, arg_qtri = qt_best, tup
            if H >= 100 and qt_best > max_qtri_big: max_qtri_big, arg_qtri_big = qt_best, tup
            if q > maxq: maxq, bestq = q, tup
            if not is_exc and q > maxq_bal: maxq_bal, best_bal = q, tup
            if not is_exc and H <= mid_prod and q > maxq_bal_mid: maxq_bal_mid = q
            if min_dmin is None or dmin < min_dmin: min_dmin, arg_dmin = dmin, tup
            if R <= H and (min_dmin_exc is None or dmin < min_dmin_exc): min_dmin_exc = dmin
            bkt = math.floor(dmin*10)/10
            if bkt not in maxq_dmin_le or q > maxq_dmin_le[bkt]:
                maxq_dmin_le[bkt] = q
            if q > 1: qgt1.append((tup, round(q, 4), round(dmin, 4)))
print(f"PC+ND 4-tuples: {cnt}")
print(f"strata: exceptional (Delta>R_log): {exc}, balanced: {bal}; escape hatch (H>|a2||a3|): {escape}")
print(f"max quality: {maxq:.4f} at {bestq}  (delta_min there: {min(math.log(rad(tup[0]+tup[1])),math.log(rad(tup[0]+tup[2])),math.log(rad(tup[0]+tup[3])))/math.log(max(abs(x) for x in bestq)):.4f})")
print(f"max quality in balanced stratum: {maxq_bal:.4f} at {best_bal}")
print(f"max quality in balanced stratum AND H<=|a2||a3| (Prop 13.3 predicts <=1): {maxq_bal_mid:.6f}")
print(f"min delta_min (all tuples): {min_dmin:.4f} at {arg_dmin}")
print(f"min delta_min within regime R<=H: {min_dmin_exc if min_dmin_exc is None else round(min_dmin_exc,4)}")
print(f"max over tuples of best-pairing induced-triple quality logH/log(rad(s)rad(a_k)rad(a_l)): {max_qtri:.4f} at {arg_qtri}")
print(f"same statistic restricted to H >= 100: {max_qtri_big:.4f} at {arg_qtri_big}")
print("Pareto frontier (delta_min bucket -> max quality):")
for bkt in sorted(maxq_dmin_le):
    print(f"  delta_min in [{bkt:.1f},{bkt+0.1:.1f}): max q = {maxq_dmin_le[bkt]:.4f}")
print(f"tuples with q > 1: {len(qgt1)}; sample (tuple, q, delta_min): {qgt1[:6]}")

# ---------- Test E: n = 5 breaks coprimality ----------
print("== Test E: n=5 -- Prop 13.1's coprimality fails ==")
t5 = (1, 3, 2, 5, -11)
pc5 = all(igcd(t5[i], t5[j]) == 1 for i, j in itertools.combinations(range(5), 2))
nd5 = all(sum(t5[i] for i in S) != 0 for r_ in range(1, 5) for S in itertools.combinations(range(5), r_))
print(f"(1,3,2,5,-11): sum={sum(t5)}, PC={pc5}, ND={nd5}, gcd(a1+a2,a3)=gcd(4,2)={igcd(4,2)}")
random.seed(11)
tot = 0; badcop = 0
for _ in range(20000):
    a = [random.randint(-15, 15) or 1 for _ in range(4)]
    a5 = -(a[0]+a[1]+a[2]+a[3])
    if a5 == 0 or abs(a5) > 30: continue
    t = tuple(a+[a5])
    if any(x == 0 for x in t): continue
    if any(igcd(t[i], t[j]) != 1 for i, j in itertools.combinations(range(5), 2)): continue
    if any(sum(t[i] for i in S) == 0 for r_ in range(1, 5) for S in itertools.combinations(range(5), r_)): continue
    tot += 1
    found = False
    for i, j in itertools.combinations(range(5), 2):
        s = t[i]+t[j]
        if s == 0: continue
        for k in range(5):
            if k not in (i, j) and igcd(s, t[k]) != 1: found = True; break
        if found: break
    if found: badcop += 1
print(f"random PC+ND 5-tuples: {tot}; violating n=4-style coprimality: {badcop} ({100.0*badcop/max(tot,1):.1f}%)")

# ---------- Test F: family (1, 3, M, -M-4), M = 1 mod 6 ----------
print("== Test F: family (1,3,M,-M-4), M=1 mod 6: strata, quality, delta_min ==")
excF = []; qgt1F = []; mindF = float('inf'); argF = None; maxqF = 0; argqF = None
for M in range(7, 200000, 6):
    if M % 3 != 1: continue
    tup = (1, 3, M, -M-4)
    H = M+4
    rM, rM4 = rad(M), rad(M+4)
    R = 3*rM*rM4
    q = math.log(H)/math.log(R)
    if q > maxqF: maxqF, argqF = q, tup
    # pair-sum values: 4 (rad 2), M+1, M+3 (from s12=4, s13=M+1, s14=-(M+3))
    dmin = min(math.log(2), math.log(rad(M+1)), math.log(rad(M+3)))/math.log(H)
    if dmin < mindF or mindF is None: mindF, argF = dmin, tup
    # Delta = log3 + logM ; R_log = log(3 radM radM4);  Delta>R_log <=> M > radM*radM4
    if M > rM*rM4:
        excF.append((M, round(q, 4), rM, rM4))
    if R < H:
        qgt1F.append((M, round(q, 4)))
print(f"exceptional-stratum members (M > rad(M)rad(M+4)): {excF if excF else 'none below 200000'}")
print(f"members with q > 1 (3 radM radM4 < M+4): {qgt1F if qgt1F else 'none below 200000'}")
print(f"family min delta_min: {mindF:.4f} at {argF}; family max q: {maxqF:.4f} at {argqF}")
M = 7
print("sanity: pair-sum collapse for (1,3,7,-11): s12=", 1+3, " s34=", 7+(-11))
