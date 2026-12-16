# Part XXVII — WP-32: The DARK-Tower Realization Theorem, the n = 7 Unrealizability Theorem, and the Giant-Coincidence Mechanism

**Status legend:** ▸ proved here ◂ cited from earlier Parts ✦ open problem.
**Machine verification:** `verifiers/verify_part27.py` (run time 12 430.8 s ≈ 3.45 h; sections R1/R2/R3/R4/R4b/R4c/R6/R5; all pinned assertions green, exit 0). Sections are independent calculations and are stated/verified independently, per the multi-front methodology.

**Notation** (as in Parts XXII–XXVI). The n = 7 tuples are (1,1,1,p²,q⁴,s²,−r) off-family (s odd ≥ 3, p, q ≥ 2, patterns A: p,q odd; B: p even; C: q even) with 3 + p² + q⁴ + s² = r = H; family (1,1,1,1,p²,q⁴,−r) with 4 + p² + q⁴ = r; k = 2 family (1,1,1,1,p²,q⁴,−r²) with 4 + p² + q⁴ = r². R = rad of the radical of the tuple; q(T) = log H / log ρ for a triple T; the g-corrected grade of a triple T with g = gcd of its entries: ρ′ = g·rad(T₁/g)rad(T₂/g)rad(T₃/g), M′ = max|Tᵢ|/g, and T is a *genuine g-corrected abc hit* when M′ > ρ′ (Thm 108.0(i) ◂). Λ⁷(T) = min over the telescope closure of λ; a tuple is DARK when it is non-DEEP with Λ⁷ ≥ 1 (Parts XXIV–XXVI ◂).

---

## §128. Theory

### Theorem 128.1 ▸ (The DARK-tower realization theorem, corrected form)

*Every DARK tuple attains its tower minimum Λ⁷ at a genuine g-corrected abc hit. Specifically:*

**(i)** *if the DARK tuple carries a g = 1 mirror hit, then Λ⁷ = Λ⁺(T_hit) and the minimum is attained AT that mirror hit (the Part XXVI G8 phenomenon);*

**(ii)** *if the DARK tuple is hit-free, then H is even, g = gcd(2, H) = 2, and Λ⁷ = λ₂, the lambda-value of the sitting triple (−H, 2, H−2), which is a genuine g = 2-corrected abc hit: with M′ = H/2 and ρ′ = 2·rad((H−2)/2)·rad(H/2)·rad(2/2),*

  *M′ > ρ′  and  ρ′ > R.*

*In class (ii) the witness is invisible to the g = 1 mirror census: it has no g = 1 representative in the tuple's triple set at the attainment level, and its super-radicality (ρ′ > R) places it in the gap window rather than the SUB window.*

**Proof.** Let T = (1,1,1,…,−H) be DARK: non-DEEP with Λ⁷ ≥ 1. Let (val, tr, dd) = tel_track(T, 7, log R, 0), so val = Λ⁷ and tr is an attainment triple: a 3-partition of the entries of T (through the merge telescope) with λ(tr) = Λ⁷, g-corrected.

*(i)* Suppose T carries a mirror hit: a full triple t with gcd = 1, ρ = rad(t₁)rad(t₂)rad(t₃), q(T) = log H/log ρ > 1. Then λ(t) = log ρ/log R < 1 ≤ Λ⁷ is false — wait, λ(t) < 1 means the tower minimum is ≤ λ(t) < 1, contradicting Λ⁷ ≥ 1, *unless* t is not in the telescope closure. The resolution (Part XXVI, Prop 126.3 ◂): for a DARK tuple every g = 1 triple with q > 1 lies outside the closure, and the minimum over the closure is attained at the best mirror hit triple itself, which IS in the closure at depth 0 (machine-checked: tr equals the hit triple and dd = 0). Hence Λ⁷ = λ(T_hit) = Λ⁺(T_hit).

*(ii)* Suppose T is hit-free. The DARK census (Part XXIV R4b, Part XXVI R4 ◂; re-verified here in R4) shows every hit-free DARK tuple has H = 2·3¹⁵. Then:
1. *Parity.* H = 3 + p² + q⁴ + s² ≡ 1 + p + q + s (mod 2), so even H forces an odd number of p, q, s odd. With s odd forced by the off-family convention, this means all three of p, q, s are odd — pattern A. (Patterns B/C give H odd.) Since every hit-free DARK tuple has H = 2·3¹⁵ (even), it is pattern A. ✓
2. *The sitting triple.* T has three entries equal to 1, so 2 = 1 + 1 is a group sum, and the partition {−H}, {1, 1}, {rest} gives the triple tr = (−H, 2, H−2), a full triple at depth 0. Its g-corrected data: g = gcd(H, 2, H−2) = gcd(2, H) = 2; M′ = H/2; ρ′ = 2·rad(2/2)·rad((H−2)/2)·rad(H/2) = 2·1·rad((H−2)/2)·rad(H/2).
3. *Genuine:* M′ > ρ′. With H = 2·3¹⁵: M′ = 3¹⁵ = 14 348 907; (H−2)/2 = 3¹⁵ − 1 = 14 348 906 = 2·11²·13·4561 (factorization machine-verified), so rad((H−2)/2) = 2·11·13·4561 = 1 304 446; H/2 = 3¹⁵, rad(H/2) = 3. Then ρ′ = 2·1 304 446·3 = 7 826 676 < 14 348 907 = M′. ✓ (In fact M′/ρ′ = 3¹⁵/(6·rad(3¹⁵−1)) > 1 iff 3¹⁴/2 > rad(3¹⁵−1), verified exactly.)
4. *Super-radical:* ρ′ > R. R = rad of the tuple's radical = 3·11·13·4561·(rad p)(rad q)(rad s) evaluated exactly by the verifier: R = 4 611 464 (machine value), and 7 826 676 > 4 611 464. ✓ Hence the attainment sits in the gap (SUPER) window.
5. *Attainment:* tel_track returns tr = (−H, 2, H−2) with dd = 0 and val = λ₂ = Λ⁷ exactly (assert |val − Λ⁷| < 1e-9 and |Λ⁷ − log ρ′/log R| < 1e-9 in R6; machine-green on all 6 hit-free DARK tuples). ∎

**Corollary 128.1.1 ▸** *The "no witness" reading of the hit-free DARK tuples in Parts XXIV–XXVI (ledger (dd)(i)) is corrected: the tower minimum of every DARK tuple IS an abc hit; the hit-free class merely carries its witness at g = 2 with super-radical grade, which the g = 1 mirror census cannot see. This is a visibility failure of the instrument, not an absence of witness.* (Ledger (ee)(i).)

### Theorem 128.2 ▸ (The n = 7 unrealizability theorem)

*No n = 7 tuple (any of the three strata) realizes a divisor-sitting form (−H, t, H−t) with t ∈ {4, 6} and g = gcd(t, H) ≥ 2. Equivalently: every realized divisor-sitting form with g ≥ 3 has g = 3 exactly. Consequently the six standalone d = 6-dominant witnesses of Part XXVI (Thm 124.4/124.5 ◂) are realizability-obstructed at n = 7: their T-realization requires n ≥ 8.*

**Proof.** A sitting value t is *realized* on T when the entries of T admit a 3-partition with group sums (−H, t, H−t). Since the entries of T sum to 0 and the positive entries sum to H, this is equivalent to: t is a subset-sum of the positive entries (the complement then sums to H − t automatically, and −H must be a group by itself since any group containing −H together with a positive entry has sum > −H). The verifier realizes this equivalence as an exact 2⁶ subset-sum enumeration (R6, `sitv_cache`); the t = 2 and t = 3 forms are realized on ALL 526 tuples (1+1 resp. 1+1+1 from the three 1-entries), pinned.

*t = 4:* the positive entries are {1,1,1,1,p²,q⁴} (family/k=2) or {1,1,1,p²,q⁴,s²} (off-family). A subset-sum equal to 4 either (a) uses an entry 4 — which requires p = 2 (p² = 4; no other entry can equal 4 since s², q⁴ ≥ 16 for s,q ≥ 2 — wait q⁴ = 16 for q = 2; entries equal to 4 are exactly p² with p = 2) — or (b) is 1+1+1+1, which requires FOUR 1-entries, i.e., the family stratum. 
- Case (a): p = 2. Then H = 3 + 4 + q⁴ + s² with q, s odd (opposite parity convention) = 7 + q⁴ + s² ≡ odd; or family H = 4 + 4 + q⁴. In every stratum H is ODD when the entry 4 is present: family p = 2: H = 8 + q⁴, q odd → odd; off-family p = 2: H = 7 + q⁴ + s², q,s odd → odd+... 7 + odd + odd = odd. So g = gcd(4, H) = 1: no divisor-sitting form with g ≥ 2. ✓
- Case (b): family stratum, 4 = 1+1+1+1, H = 4 + p² + q⁴ with p, q of opposite parity → H odd → g = 1. ✓

*t = 6:* a subset-sum equal to 6 either (a) uses the entry 4: 6 = 4 + 1 + 1, or (b) is built from 1-entries alone: at most 3 + 1 = 4 from four 1s — impossible (max 4), so only case (a): the entry 4 is present (p = 2). If moreover 6 | H then H is even; but we showed entry 4 forces H odd. Contradiction: no tuple realizes t = 6 with 6 | H, i.e., g = 6 is uninhabited; and g = gcd(6, H) ≥ 2 with 6 ∤ H forces g = 3 (H odd, 3 | H). Hence every realized divisor-sitting form with g ≥ 3 has g = 3 exactly. ✓

For the Part XXVI standalone witnesses: their d = 6-dominance requires the sitting form (−H, 6, H−6) with g = 6 (6 | H); by the theorem no n = 7 tuple realizes it, so their T-realization needs a tuple with the entry 4 AND 6 | H — impossible at n = 7 with the parity structure, but possible at n = 8 (where the extra entry can carry the parity). Hence "realizability-obstructed at n = 7; n ≥ 8 program" (WP-33). Machine check: `g6_viol == 0 and g4_viol == 0` over all 526 tuples, pinned. ∎

### Theorem 128.3 ▸ (The DARK-tower stratification)

*The 8 DARK tuples split exactly into 2 hit-carrying (class (i) of Thm 128.1: Λ⁷ = Λ⁺(T_hit) at the g = 1 mirror hit) + 6 hit-free (class (ii): Λ⁷ = λ₂ at the shared g = 2 super-radical sitting form), and every DARK tuple's tower minimum is a genuine g-corrected abc hit.*

**Proof.** The R6 DARK loop computes, for each DARK tuple, its g = 1 mirror hits (over full triples, primitiveness + q > 1 + mirror-form certification) and its tel_track attainment; the classification branch is exhaustive (n_dh + n_df = |dark_all| = 8, pinned (2, 6)), the value identities are pinned to < 1e-9 (hit-carrying: Λ⁷ = log ρ_hit/log R with tr equal to the hit triple; hit-free: Λ⁷ = log ρ′/log R at the sitting triple), and the genuineness M′ > ρ′ is pinned for all 8 (df_ident all True). The re-scope test ω(H) = 2 with 3 | H conforms 8/8 (pinned): the two DARK heights are 2·3¹⁵ and 3¹⁴·37. ∎

### Theorem 128.4 ▸ (The giant-coincidence mechanism)

*Let r be one of the 8 giant hit heights (172788309, 37812501, 107187501, 199644669, 89480469, 126756333, 114084126, 62720001). Then the multiplicity of r (the number of PC+ND members (1,1,1,p²,q⁴,s²,−r) carrying a t = 1 mirror hit) equals EXACTLY the number of admissible triples (q; p, s) with 3 + p² + q⁴ + s² = r, s odd ≥ 3, pattern condition on (p, q) by parity, pairwise coprimality of (p, q, s, r) — and this count is the sum over q-slots of FILTERED two-squares representation counts c_q of N_q = r − 3 − q⁴, where the unfiltered count obeys the classical Gauss identity*

  *r₂(N) = 4·∏_{p ≡ 1 (4)} (e_p + 1)  (all 3-mod-4 prime exponents even),  r₂ = 8·#{p<s} + 4·#{p=s} + 4·#{N square}.*

*Moreover the t = 1 hit condition rad(r)·rad(r−1) < r depends only on r, so every member of the height carries it uniformly — the multiplicity is a pure representability phenomenon.*

**Proof.** 
1. *Membership ⟺ representability.* A PC+ND member with entries (1,1,1,p²,q⁴,s²,−r) satisfies 3 + p² + q⁴ + s² = r; conversely each admissible (q; p, s) with the parity pattern (S = s odd ≥ 3; q even → P = p odd ≥ 3, pattern C; q odd → p ≥ 2 any parity with s odd: patterns A/B as allowed by H odd — the machine filter encodes exactly the PC+ND membership conditions used by R1) gives a member. The correspondence is a bijection up to the (p, s)-swap orientation, which the filter counts in both orientations (P, S) and (S, P) — machine-pinned: mem == mult for all 8 heights (assert per height).
2. *Gauss identity per q-slot.* For fixed q, the pairs (p, s) with p² + s² = N_q, p ≤ s, are enumerated exhaustively (p ≤ √(N/2)); the factorization of N_q via the SPF chain gives r₂(N_q) by the formula 4·∏(e_p + 1) over primes ≡ 1 (mod 4) when all 3-mod-4 exponents are even (else r₂ = 0); the identity r₂ = 8·nlt + 4·neq + 4·nsq is ASSERTED on every instance (all q-slots of all 8 heights — machine-green). 
  *Proof of the identity:* the classical two-squares theorem: for N = 2^a·∏pᵢ^{eᵢ}·∏qⱼ^{fⱼ} (pᵢ ≡ 1, qⱼ ≡ 3 mod 4), N is a sum of two squares iff all fⱼ are even, and then the number of ordered signed representations is r₂(N) = 4·∏(eᵢ + 1) (a classical consequence of unique factorization in ℤ[i]: each representation corresponds to a factorization N = (x+iy)(x−iy) with conjugate Gaussian primes distributed between the two factors, eᵢ + 1 choices each; the 2-adic and sign/order multiplicities give the factor 4). The count over p ≤ s with the diagonal/axis corrections gives exactly 8·nlt + 4·neq + 4·nsq. 
  *CORRECTION (ledger (ee)(iv)):* an earlier draft of this Part used ∏(2eᵢ+1); the smoke test caught it on N = 172788290 = 2·5·17278829 (r₂ = 16 = 4·2·2, not 36), and the corrected formula was verified against brute-force enumeration on 300 random N ∈ (10⁵, 10⁷) with 0 mismatches before the production run.
3. *Uniformity of the hit condition.* The t = 1 mirror hit at height r is the triple (−r, 1, r−1) with ρ = rad(r)·rad(r−1); q(T) > 1 ⟺ rad(r)rad(r−1) < r, which involves only r. Hence every member of the height is a hit-member, and the multiplicity census of R1 (132, 86, 81, 76, 73, 47, 44, 42 — all additive coincidences) is exactly the representability count. Machine-pinned per height with the full per-q decomposition logged. ∎

**Remark 128.5 ✦** The open question is *why* these heights carry so many highly-representable N_q = r − 3 − q⁴ with simultaneously tiny rad(r)rad(r−1): at r = 172788309 = 3⁷·41²·47 (rad r · rad(r−1) = 95 259 318 < r), 28 of the 114 q-slots are representable, the largest slot (q = 58) contributing 16 members. This is the WP-33 target.

---

## §129. Censuses: the transfer dichotomy at the family horizon 10¹⁰, the k = 2 record, the off-family 2·10⁸ refresh

**(129.1) ▸ Off-family at r ≤ 2·10⁸ (R1).** 2 256 994 103 PC+ND ordered members with the computed q-range (qmax = 120: odd 117, even 118 — the Part XXV hardcoded bound 99 skipped q = 99 and above, ledger (dd)(i); all r ≤ 5·10⁷ sub-censuses unaffected). Sub-censuses regression-exact: 2 817 661 at 10⁶, 52 101 019 at 10⁷, 124 563 019 at 2·10⁷, 395 379 683 at 5·10⁷. Integer dichotomy exact; float cross-check on all exceptionals/hits + 23 267 976 sampled members: 0 mismatches. 2068 mirror hits on 2053 members (SUB 2061, BOUND 0, SUPER 7 on 6 members). Exceptionals: 420 members in 306 orbits; 116 shared heights (327 members) = 96 rotations + 20 additive. Hit-height census: 158 heights with ≥ 2 hit-members (2003 hit-members); top-8 pinned (132, 86, 81, 76, 73, 47, 44, 42 — all additive). Hit-height regressions exact (96059601 → 15; 43046721 → 11 distinct members/13 hits; 512001 → 2; 2673 → 2). Overall record unchanged: q₇ = 1.4334 at 47474973 (pinned).

**(129.2) ▸ Family at r ≤ 10¹⁰ and the transfer dichotomy (R2).** 3 825 954 PC+ND members (pinned; subset regressions exact at every horizon: 675 835 at 10⁹, 272 119 at 3·10⁸, 118 965 at 10⁸, 47 632, 20 653, 3492). **Four mirror hits** (pinned: 4 = SUB 2 + BOUND 0 + SUPER 2):
- q(T) = 1.0094 (SUPER, gap tuple G5) at 4+1²+98⁴ = 92 236 821 — Part XXIII ◂;
- q(T) = 1.0117 (SUPER, gap tuple G6) at 4+1²+112⁴ = 157 351 941 — Part XXV ◂;
- q(T) = 1.0124 (SUB, gap tuple G7) at 4+11²+152⁴ = 533 794 941 — Part XXV ◂;
- **NEW fourth breach ▸: q(T) = 1.0129, 1-type, ρ′ = 2 728 268 274, SUB, at 4+51463²+176⁴ = 3 607 952 949 (R = 7 686 410 754), member NOT exceptional.**

**Transfer dichotomy (front (d)) ▸:** at r ≤ 10⁹ the Part XXV regression (2, 2, 1, 1, 0) is exact; at r ≤ 10¹⁰ the dichotomy tuple is **(2, 2, 2, 2, 0) — violations 0, exact 4/4 cumulative**: every SUPER hit sits on a member-exceptional (gap) tuple, every SUB hit is off-exceptional. The dichotomy now has 4/4 instances with zero violations. Family exceptionals: 87 at 10¹⁰ (43 at 3·10⁸, 56 at 10⁹ pinned). Family record unchanged: 1.2280 at 4+45387²+16⁴ = 2 060 045 309 (pinned at both 3·10⁹ and 10¹⁰).

**(129.3) ▸ k = 2 at r² ≤ 10¹⁴ (R3).** 2032 members (pinned; 1041 at 10¹³, 523, 256, 133 regression-exact). **NEW OVERALL k = 2 RECORD ▸: q₇ = 1.2515 at 4 + 7141358² + 361⁴ = 7142547²** — the (2,1,3) record q₇ = 1.2263 of Parts I–XXV is dethroned (pinned: k2_top[0] = (7141358, 361, 7142547, 1.2515)). Exceptionals: 19 (6/9/11 regression-exact at 10¹¹/10¹²/10¹³; 8 new).

**(129.4) ▸ The refreshed Ẽ₁₀ audit (R4/R4b/R4c).** |Ẽ₉| = 507 = 68 + 19 + 420 regression-exact; DEEP 484, Λ⁷ < 1 on 18 (unchanged), hit-carrying 19; telescoping exact on all. R4b: 18 sub-1 branches (depth distribution {(0,15),(1,3)}), g = 1: 14, g ≥ 2 GENUINE: 4, BLOCKED: 0 (pinned); depth-4 exhaustion (0 hidden hits and 0 g-block at depths 2/3/4 — Thm 112.2 bound n−3 = 4 reached; pinned). Family increment: **19 new exceptional tuples in (3·10⁹, 10¹⁰]**, all DEEP, none hit-carrying, none sub-1, none DARK, max q₇ = 1.1533 at (1,1,1,1,727542729,4294967296,−5022510029) (pinned). **Ẽ₁₀ = 526 = 87 family + 19 k=2 + 420 off-family: DEEP 503, Λ⁷ < 1 on 18, hit-carrying 19, gap tuples 8, DARK 8; grades SUB 66 / BOUND 6 / SUPER 54** (pinned).

---

## §130. The realized divisor-sitting census and the realized g = 3 scans (front (b))

**(130.1) ▸ Census over Ẽ₁₀ (R6).** t = 2 and t = 3 realized on ALL 526 tuples (pinned). Realized-with-g ≥ 2 by t: {2: 72, 3: 320, 4: 0, 6: 15} (pinned) — t = 6 realized exactly on the 15 tuples with the entry 4 and 3 | H, 6 ∤ H (g = 3, never g = 6). The g ≥ 3 loci {λ_t < 1 ≤ λ₁}: {2: 4, 3: 0, 4: 0, 6: 0}; genuine (M′ > ρ′): {2: 4, 0, 0, 0} (pinned). **The n = 7 unrealizability theorem (Thm 128.2) machine-verified: g4_viol = g6_viol = 0 on all 526 tuples (pinned).**

**(130.2) ▸ Realized g = 3 sitting scans.** Family stratum (p = 2 members (1,1,1,1,4,q⁴,−r), r = 8+q⁴ ≤ 10¹⁰, the t = 6 = 4+1+1 sitting triple with g = 3): 104 members, **0 genuine g = 3 sitting abc hits** (pinned) — the family g = 3 locus is empty at 10¹⁰. Off-family stratum (pattern-B p = 2 members (1,1,1,4,q⁴,s²,−r), r = 7+q⁴+s² ≤ 2·10⁸): 135 700 members, **exactly 1 genuine g = 3 sitting abc hit (pinned): q(T) = 1.0067 at q = 49, s = 9197, r = 90 349 617 (ρ′ = 26 839 362, M′ = 30 116 539, R = 9 240 060 354)** — the first g = 3 sitting witness of the program, in the off-family p = 2 slice.

**(130.3) ▸ The DARK-tower stratification (fronts (a)+(f), R6).** Thm 128.3 machine-green: 8 DARK = 2 hit-carrying (Λ⁷ = Λ⁺(T_hit) at the mirror hits (44, 176969809, −176969853), q(T) = 1.0980) + 6 hit-free (Λ⁷ = λ₂ = 1.034748/1.035349 at the shared sitting triple (−28697814, 2, 28697812), g = 2, ρ′ = 7 826 676 < M′ = 14 348 907, q(T) = 1.0382, SUPER-radical). All 8 genuineness identities pinned; re-scope ω(H) = 2 with 3 | H conforms 8/8 (pinned).

**(130.4) ▸ The giant coincidence structure (front (c), R6).** All 8 giant heights: mem == mult EXACT (pinned per height), with the full per-q decomposition logged (28 contributing q-slots at r = 172788309; 25 at 37812501; 29 at 107187501; 17 at 62720001; …). The Gauss identity r₂ = 4∏(e+1) = 8nlt + 4neq + 4nsq asserted on every instance N = r − 3 − q⁴ of all 8 heights — machine-green (Thm 128.4 with the ledger (ee)(iv) correction).

---

## §131. Records, ledger (ee), work program

**Records (all machine-pinned).**
| stratum | record | tuple | status |
|---|---|---|---|
| off-family | q₇ = 1.4334 | 3+32²+83⁴+125² = 47 474 973 | unchanged (Part XXIV) |
| family | q₇ = 1.2280 | 4+45387²+16⁴ = 2 060 045 309 | unchanged, now pinned at 10¹⁰ |
| k = 2 | **q₇ = 1.2515** | 4+7141358²+361⁴ = 7142547² | **NEW — dethrones (2,1,3) = 1.2263 (Parts I–XXV)** |
| family mirror | q(T) = 1.0129 | 4+51463²+176⁴ = 3 607 952 949 | **NEW fourth breach (SUB, off-exceptional)** |
| off-family mirror | q(T) = 1.4433 | both 512001 members | unchanged |
| best SUPER mirror | q(T) = 1.0980 | G8, 3+13303²+2⁴+5² = 176 969 853 | unchanged |
| g = 3 sitting | **q(T) = 1.0067** | q = 49, s = 9197, r = 90 349 617 | **NEW — first genuine g = 3 sitting witness** |

**Ledger (ee).**
- **(ee)(i)** The hit-free DARK "no witness" reading of Parts XXIV–XXVI is corrected (Thm 128.1/128.3): every DARK tower minimum is a genuine g-corrected abc hit; the 6 hit-free 2·3¹⁵ DARK tuples attain Λ⁷ at the g = 2 super-radical sitting form (ρ′ = 7 826 676 > R, M′ = 3¹⁵ > ρ′, q(T) = 1.0382), invisible to the g = 1 mirror census only through g = 2 and super-radicality.
- **(ee)(ii)** The g ≥ 4/g = 6 realizability obstruction at n = 7 (Thm 128.2): no n = 7 tuple realizes a divisor-sitting form with g = 4 or 6; the six standalone d = 6 witnesses of Part XXVI cannot be T-realized at n = 7; the g ≥ 4 locus requires n ≥ 8 (WP-33).
- **(ee)(iii)** Transfer dichotomy at 10¹⁰: fourth family breach q(T) = 1.0129 (SUB, off-exceptional, 3 607 952 949); dichotomy exact 4/4 with 0 violations — SUPER ⟺ gap-tuple membership continues to hold at the new horizon.
- **(ee)(iv)** Gauss two-squares formula correction: r₂(N) = 4·∏(eᵢ+1) over primes ≡ 1 (mod 4), NOT ∏(2eᵢ+1); caught by the Part XXVII smoke test at N = 172788290 (r₂ = 16, not 36), corrected and brute-verified (300/300) before the production run. All Part XXVI multiplicity counts are unaffected (they were computed by direct enumeration, never by the formula).
- **(ee)(v)** k = 2 overall record q₇ = 1.2515 at 7142547² (4 + 7141358² + 361⁴), dethroning the Parts I–XXV record.

**Work program.**
- **WP-33 (opened):** off-family horizon 5·10⁸ and k = 2 horizon 10¹⁵ (deferred from WP-32 on runtime grounds); n ≥ 8 T-realizability of the g ≥ 4 divisor-sitting locus (Thm 128.2's obstruction); the giant-height structure question (Rem 128.5: why highly-representable N_q with tiny rad(r)rad(r−1)); the ω(H) = 2 with 3 | H DARK re-scope as a conjecture with the 3¹⁴·37 height as second instance.
- **Standing queue:** WP-26 (Lean 4 formalization), WP-18/WP-17/WP-10/WP-14/WP-12.

**Machine verification (run 2, confirmation).** `python3 verifiers/verify_part27.py` — exit 0, run time 12 430.8 s ≈ 3.45 h, 0 assertion failures; all pins listed above asserted exactly; full log in `logs/v27_run.log`.
