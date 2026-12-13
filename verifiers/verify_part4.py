import itertools, math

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

B = 100
cnt = 0
bicond_viol = 0          # Lemma 21.3 violations (must be 0)
pointwise_viol = 0       # pointwise split-deficit theorem violations on visible merges (must be 0)
maxq = 0.0; bestq = None
all6_inf = 0; maxq_all6 = 0.0            # Conjecture A stratum: all six merges inflationary
frozen_cnt = 0; maxq_frozen = 0.0        # tuples with a frozen merge (t3 = 3)
caseb = 0; maxq_caseb = 0.0              # no frozen merge AND all visible applicable merges inflationary
qgt1 = 0; qgt1_frozen_ok = 0; qgt1_visinf_ok = 0
dplus_pos = 0; max_eps_eff = 0.0; arg_eps = None   # empirical abc exponent needed when D+>0
maxgap = 0.0                                              # max q4 over (1 - D+/logR) among D+>0 tuples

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
            H = max(abs(x) for x in tup); L = math.log(H)
            rads_e = [rad(x) for x in tup]
            r = [math.log(x) for x in rads_e]
            U = sum(r)
            q4 = L/U
            imax = max(range(4), key=lambda i: abs(tup[i]))
            frozen_exists = False
            all_inf = True
            vis_app_all_inf = True
            has_vis_app = False
            Dplus = None
            for (i, j) in itertools.combinations(range(4), 2):
                k, l = [x for x in range(4) if x not in (i, j)]
                s = tup[i] + tup[j]
                rs = rad(s); w = math.log(rs)
                u = r[i] + r[j]
                HT = max(abs(s), abs(tup[k]), abs(tup[l]))
                e = math.log(HT) - L
                logrho = w + (U - u)
                qT = math.log(HT)/logrho
                # Lemma 21.3 biconditional
                lhs = q4 > qT
                rhs = (w - u - e/q4) > 0
                if lhs != rhs and abs(w - u - e/q4) > 1e-9 and abs(q4 - qT) > 1e-9:
                    bicond_viol += 1
                visible = (imax in (k, l)) or (abs(s) >= H)
                frozen = HT <= 3
                if frozen: frozen_exists = True
                infl = rads_e[i]*rads_e[j] < rs
                if not infl: all_inf = False
                if visible:
                    epsM = max(0.0, math.log(HT)/logrho - 1.0)
                    bound = (1.0 + epsM)*(1.0 - (u - w)/U)
                    if q4 > bound + 1e-9:
                        pointwise_viol += 1
                    if HT > 3:
                        has_vis_app = True
                        d = u - w
                        if Dplus is None or d > Dplus: Dplus = d
                        if not infl: vis_app_all_inf = False
            if frozen_exists:
                frozen_cnt += 1
                if q4 > maxq_frozen: maxq_frozen = q4
            if all_inf:
                all6_inf += 1
                if q4 > maxq_all6: maxq_all6 = q4
            if q4 > maxq: maxq, bestq = q4, tup
            if q4 > 1:
                qgt1 += 1
                if frozen_exists: qgt1_frozen_ok += 1
                if vis_app_all_inf: qgt1_visinf_ok += 1
            if (not frozen_exists) and vis_app_all_inf:
                caseb += 1
                if q4 > maxq_caseb: maxq_caseb = q4
            if Dplus is not None and Dplus > 0:
                dplus_pos += 1
                eff = q4/(1.0 - Dplus/U)
                if eff > max_eps_eff: max_eps_eff, arg_eps = eff, tup
                if q4 > maxgap: maxgap = q4

print(f"PC+ND 4-tuples (|a_i|<=100): {cnt}")
print(f"Lemma 21.3 biconditional violations: {bicond_viol}")
print(f"pointwise split-deficit theorem violations (visible merges): {pointwise_viol}")
print(f"max quality: {maxq:.4f} at {bestq}")
print(f"Conjecture A stratum (all 6 merges inflationary): {all6_inf} tuples, max q = {maxq_all6:.4f}")
print(f"tuples with a frozen merge (t3=3): {frozen_cnt}, max q among them: {maxq_frozen:.4f}")
print(f"case-(b) tuples (no frozen, all visible-applicable inflationary): {caseb}, max q = {maxq_caseb:.4f}")
print(f"tuples with q>1: {qgt1};  of them with frozen merge: {qgt1_frozen_ok};  with all visible-applicable inflationary: {qgt1_visinf_ok}")
print(f"tuples with D+>0 (visible deflationary merge): {dplus_pos}; max empirical exponent q4/(1-D+/logR): {max_eps_eff:.4f} at {arg_eps}")

print("\n-- champion anatomy: (-27, 1, 1, 25) --")
tup = (-27, 1, 1, 25)
H = 27; L = math.log(H)
r = [math.log(rad(x)) for x in tup]
U = sum(r)
print(f"R = {rad(-27)*rad(1)*rad(1)*rad(25)}, logR = {U:.4f}, q4 = {L/U:.4f}")
for (i, j) in itertools.combinations(range(4), 2):
    k, l = [x for x in range(4) if x not in (i, j)]
    s = tup[i]+tup[j]; rs = rad(s); w = math.log(rs); u = r[i]+r[j]
    HT = max(abs(s), abs(tup[k]), abs(tup[l]))
    kind = "FROZEN" if HT <= 3 else ("visible" if (0 in (k,l) or abs(s) >= H) else "hidden")
    infl = rad(tup[i])*rad(tup[j]) < rs
    print(f"  merge {{{i+1},{j+1}}}: s={s:4d} rad(s)={rs:3d} rad(pair)={rad(tup[i])*rad(tup[j]):3d} "
          f"H_M={HT:3d} {kind:8s} {'inflationary' if infl else 'DEFLATIONARY'} (D={u-w:+.3f})")
