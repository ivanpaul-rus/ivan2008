# n-conjecture

A research program toward the **generalized abc conjecture for n variables**: methodologies
for the *simultaneous* investigation of new avenues, with machine-verified rigorous proofs.

The reference preprint studied for methodology is
[The abc conjecture (preprint)](https://github.com/openai/math/blob/main/preprints/The-abc-conjecture-December-11-2026/paper.pdf);
the program adopts its probe-and-saving / transport methodology and extends it to the
n-term setting (n = 3, 4, 5, with n ≥ 6 reconnaissance queued).

## Conventions

- Tuple: (a₁, …, a_n) ∈ (ℤ∖{0})ⁿ, Σaᵢ = 0. **PC** = pairwise coprime, **ND** = no vanishing proper subsum.
- H = max|aᵢ|, R = rad(∏|aᵢ|), quality **q = log H / log R**.
- Heights hᵢ = log|aᵢ| (sorted x₁ ≤ … ≤ x_n), rᵢ = log rad|aᵢ|, defect κᵢ = hᵢ − rᵢ.
- Merge M = {i,j}, s = aᵢ+aⱼ: u_M = rᵢ+rⱼ, w_M = log rad|s|, **D_M = u_M − w_M**;
  inflationary ⟺ D_M < 0; visible ⟺ log H_M ≥ log H; frozen ⟺ H_M ≤ 3.
- Transfer constant Λ⁺(T) = log(g·rad(x′)rad(y′)rad(z′))/log R for a vanishing triple T = (x,y,z)
  with g = gcd(x,y,z), (x′,y′,z′) = T/g — the **g-corrected** (primitivity-safe) constant.

## The conjecture ladder

- **N(n)** (Browkin–Brzeziński-type n-conjecture): q_n bounded (exponent 2n−5 variants).
- **S(n)**: sup q_n < ∞ over PC+ND n-tuples.
- **Finiteness-A(δ)** / **A₅(δ)**: finitely many PC+ND tuples with q > 1+δ and ε ≥ δ
  (ε = transfer surplus), the hypothesis of the Master Reductions.
- Literature anchors: Ramaekers' strong n-conjecture; Hölzl–Kleine–Stephan 2025
  (limsup q ≥ 5/3 odd n ≥ 5, ≥ 5/4 even n ≥ 5 — refutes the strong n-conjecture for n ≥ 5);
  Vojta IMRN 1998; Brownawell–Masser; Voloch; Pasten–Sepúlveda-Manzo arXiv:2406.05083.

## Main results (by part)

| Part | Highlights |
|---|---|
| 0–I | Methodology inventory from the reference preprint; formal framework (§§0–6); function-field Wronskian layer; deg(K+D)=0 constraint; 7 new avenues |
| II | Function-field master bound D_max ≤ r − #nonconst + d_rest − 1 (Thm 7.1); abc + PR″(n,δ) ⟹ H ≤ CR^γ (Thm 9.1); Master Reduction (Thm 11.1) |
| III | n = 4 decisive case: pair-sum rigidity; defect characterization; sharp single-pair reduction (Thm 17.1); parity theorem (all-odd) |
| IV | Split calculus: biconditional Lemma 21.3; trichotomy Thm 22.3; abc + Conjecture A ⟹ S(4) (Thm 22.5) |
| V | Orphan stratum; Silence Theorem (abc provably silent on the record, ε* = 0.4158 > q−1); Nagell structural theorem; abc + Finiteness-A ⟺ S(4) modulo abc |
| VI | Closure-triple completeness (Lemma 30.0, (B)⟺(C)); transfer classification; convex optimality (Thm 30.2); Depth Dichotomy (0 middle-zone on 147 436 + 4 190 102 tuples); corrected Master Reduction Thm 31.6; new Nagell orphans (1+1501²+31⁴=147³) |
| VII | **n = 5 transfer calculus**: parity theorem (exactly one even entry); PC-merges-contain-even-entry; 25 identity triples; unconditionality (Lemma 36.2, verified); enumerability replaces Lemma 30.0; **primitivity correction (d)** with g-corrected Λ⁺; Master Reduction Thm 37.4 (abc + {A₅(δ)} ⟹ S(5)); both n = 5 orphans DEEP |
| VIII | Λ⁺ audit of the n = 4 MITM stratum (24/112/0 invariant under all three inventories); n = 5 census B = 40 (12 q>1, all DEEP, all merge-frozen); d-vector realizability classification (781 shapes: 1 + 24 vacuous + 144 + 336 + 276) |
| IX | **Family-level classification** for the add-lift template (1,1,p²,q⁴,−r^k): usable triples = exactly 5 pairs (Thm 45.1); explicit Λ⁵ formula (Thm 45.2); conditional silence along the family; companion family absent on the MITM stratum (WP-4 closed); add-lift search to r ≤ 4999: exactly 2 solutions |
| X | **Parity program, second-order lifting, deepness audit**: general parity theorem (Thm 49.1); n = 6 merge inventory (≤ 15 PC merges, disjointness refuted); template (1,1,1,p²,q⁴,−r^k): original inventory = 3, full inventory = L₆ (7), **5 new q₆ > 1 tuples all DEEP** (record q₆ = 1.3339 at 3+281²+37⁴ = 5⁹); n = 5 family audit: **2 new k = 1 exceptional tuples** (4459 = 7³·13, 19723 = 11²·163), 0 criterion violations among q₅ > 1 |
| XI | **The Manufacture Theorem (Thm 53.1)**: a non-DEEP exceptional 5-tuple manufactures a primitive abc hit with q > 2q₅/(q₅+1) > 1; quantitative silence transfer (Thm 53.2/53.3); auxiliary-hit theorem (Thm 53.4) merges WP-10 with WP-14; manufacture disjunction 16/16 on the known exceptional set; exceptional sets stable to r ≤ 49 999 (4 q>1 members n = 5, 5 n = 6, all DEEP); all 4 criterion violations have q < 1; hit census (33 hits, q > 1.25, c ≤ 10⁶) and first inverse-manufacture scan: 60 admissible embeddings, **0 exceptional** (max q₅ = 0.7398) |
| XII | **Census-gap repair (ledger (q))**: Prop 45.0(i)/(iv) circular and false — sub-family (γ) (p, q both odd) is inhabited with k ∈ {1, 2} (counterexample 2+313²+5⁴ = 314²); corrected trichotomy (Prop 57.1); **infinite k = 2 identity family** (Thm 57.2); c-vector sitting trichotomy (Thm 58.1) after refuting the coincidence conjecture (ledger (r)); **26 new exceptional tuples, all DEEP** (n = 5: 23 incl. 18 at k = 2; n = 6: 3), k = 1 record q₅ = 1.1496 at 2+125²+14⁴ = 54043 (11·17³), Ljunggren tuple 2+239²+13⁸ = 28562² (q₅ = 1.1212); k = 1 squarefree exclusion (Thm 60.1); inverse manufacture to 97 832 embeddings, 0 exceptional |
| XIII | **Radical-collapse dichotomy (Thm 62.1)**: qₙ > 1 ⟺ rad(p)rad(q) < r/rad(r) for every k = 1 member — the powerful-r phenomenon proved (WP-20 core), verified exactly on 90 190 members, sharp (margin 1.002); (γ2) census scaled 13× to q ≤ 9999 (21 747 members, d = 1 family = 3332 exactly, **15 new exceptional**), k = 1 census scaled 10× to r ≤ 10⁷ (**11 new exceptional**, **new overall record q₆ = 1.4305** at 3+2187²+25⁴ = 5173597 = 11³·13²·23, both p, q powerful); 61 exceptional tuples total, 36 audited DEEP, 0 failures; 18 criterion violations all q < 1; inversion at splits ≤ 256 (170 596 embeddings, 0 exceptional); **type-III hit-free phenomenon**: 0/564 accidental-type abc triples (Conjecture 66.2, WP-19 sharpened) |
| XIV | **Unitary-divisor parametrization (Thm 68.1)**: (γ2) members ⟺ odd unitary divisors d of q⁴+2 with condition (c) (d² ≢ ±2 mod t for t \| q) — parity and (γ2) automatic; d = 1 strand ⟺ Thm 57.2 (10540 = 10540 exact), **d = 3 strand** (5474 = 5474, q ≢ ±2 mod 9, 7∤q, 11∤q); **Conjecture 66.2 REFUTED (ledger (s))**: 84 coprime type-III hits at \|a\| ≤ 60 (max q(T) = 1.292), 252 at n = 6 (max 1.4266) — refined to 66.2′ (exceptional tuples are hit-free in type III; quality collapses with height); WP-17a closed: census q ≤ 31623 (76 439 members, 0 failures, 50 exceptional); inversion at splits ≤ 512 saturates at q₅ = 0.9360 (37.7 M candidates, 0 exceptional) |
| XV | **k = 2 stratum classified (Prop 73.1)**: k = 2 ⟺ (γ2) at n = 5 only, and (γ2) ⟹ p ≡ ±1 (mod 8) (Cor 73.2); **exact strand theory (Thm 74.1)**: all d-histogram counts derived from local conditions — 15/15 exact matches across q ≤ 31623 and q ≤ 10⁵, Euler-product densities; **total sitting silence**: 0 coprime abc hits of ANY type on all 78 exceptional tuples (2532 triples; independent triple-level proof of 0 criterion violations via Thm 53.4); census q ≤ 10⁵: 267 162 members, 67 exceptional, 0 violations, (γ2) runner-up q₅ = 1.1012 (d > 10⁹), d = 1 exceptional density ≤ 3·10⁻⁵ |
| XVI | **Family inventories proved**: n = 5 usable triples = exactly 10 signed multisets (5 pairs, **zero type III — structural 66.2′**, Thm 78.2); n = 6 = exactly 14 signed multisets (**no type I**; 3 merge + 4 orphan, Thm 79.3), both member-independent via the value bound (Lemma 78.1) and the unit-merge dichotomy (never PC at n = 5, always PC at n = 6, Prop 79.1); **sitting silence as 9 explicit radical inequalities** (5 at n = 5 Thm 80.3, 4 at n = 6 Thm 80.1/80.2 — 0 failures in 1 808 785 checks); **first sitting hit** at the new exceptional (22, 59) — also the **first non-DEEP exceptional** (Λ = 0.9055, its Λ-attaining triple IS the hit, q(T) = 1.3101; ledger (t)); k = 1 census r ≤ 10⁸ (391 787 members, 9 new exceptionals → **87 total**, new k = 1 record q₅ = 1.1863, all 32 violations q < 1); (γ2) census q ≤ 10⁶ |
| XVII | **Hit–transfer equivalence (Thm 83.1)**: for height-dominant tuples (all family tuples, Lemma 78.1) "carries a sitting hit" ⟺ min ρ′ < h ⟺ **Λ < 1 ⟹ a sitting abc hit, unconditionally**; Part XVI's nine silence inequalities are exactly the ρ′ ≥ h half of the transfer calculus (Cor 83.2); **closed-form transfer constants for all twelve family multisets** (Prop 84.1) with **shift-radical readings** λ(E₂) < 1 ⟺ rad(p²+2) < rad(p) etc. (Cor 84.2 — WP-18 instantiated); **full Λ-audit of the exceptional set**: 118 exceptionals, **117 DEEP**, Manufacture disjunction 118/118, WP-21 exact (117 silent + 1 hit, 0 mismatches), **0 super-radical hits (WP-22)**, Λ-attainment inside the inventory 118/118; k = 1 census r ≤ 10⁹ (2 238 736 members, 31 new exceptionals incl. **6 power-swap pairs** → **118 total / 112 underlying**, new k = 1 record **q₅ = 1.2241** at 2+5¹²+2⁸, all 56 violations q < 1, 10 334 418 sitting checks, 0 new failures); strand theory **6/6 exact at two new horizons**, forward predictions d = 11/19/27/33 |
| XVIII | **The tower of transfer constants + n = 6 Master Reduction (Thm 90.1: abc + {A₆(δ)} ⟹ S(6) — WP-15 core)**: tower {Λⁿ} with base the abc ceiling Λ³ = 1, chain formula valid for any sign of D_M (Lemma 89.1), **telescoping** (Prop 89.5 — merge tree constants re-express against the original radical exactly); **proof repair (ledger (v))**: the recorded Λ_M ≤ 1 step of Thm 37.3 is false (adversary Λ_M = 1.4973; every n = 5 family unit merge has Λ_M = log 2R/log R > 1; 349/1483 + 116/259 sampled PC merges) — statements stand (orphan/Λ₆ regressions exact), proofs repaired by absorbing Λ_M; **identity-triple census 6/25/30 at n = 4/5/6** (B-type iff n = 5, C-type iff n = 6; machine-exact on 160 + 92 samples); transfer theorem at n = 6 (Thm 89.4); **Manufacture is n-free** (Prop 91.1) + β-silence transfer at n = 6; n = 6 exceptionals: tower telescopes 30/30, DEEP 30/30 both senses, min A₆-margin 0.0882, q₆ ≤ Λ⁶ on all 30 |
| XIX | **The universal identity census at all n + the n = 7 Master Reduction (Thm 96.2: abc + {A₇(δ)} ⟹ S(7) — WP-23 core)**: complete census by the coefficient calculus (Thm 94.1) — A-type C(n, 2) always, **D-type (2,1,1 full-sum) iff n = 4**, B-type iff n = 5, C-type iff n = 6, **identity vacuum at n ≥ 7** (Cor 94.3; brute-force signed enumeration ≡ constructive at n = 4..10, intersections exact on 63+92+160+86+227 samples); **proof repair (ledger (w))**: Prop 89.3's n = 4 total is **12, not 6** (the (2,1,1) family omitted; n = 5/6 counts and all downstream conclusions stand); odd-level merge structure (Cor 95.2: PC merges consume the even entry, ≤ n − 1 branches; Prop 95.3 alternation); **tower Λ⁷ with full telescoping proved and machine-exact** (Prop 96.1: recursive ≡ fully telescoped chains, 130/130, any sign of D_M); enumerability through the tower at all n (Cor 96.3 — WP-24 core closed); first n = 7 data: family 3 492 members at r ≤ 10⁶, **3 with q₇ > 1** (record q₇ = 1.0786), D_M < 0 on 235/377 odd-level merges (stronger than n = 5/6), liveness 31/86 |
| XX | **The n = 7 exceptional census (WP-25) + the A-type hit stratum (the n = 7 gap)**: family (1,1,1,1,p²,q⁴,−r) to r ≤ 10⁷ — 20 653 members, 12 with q₇ > 1, family record **q₇ = 1.0979** at 4+2327²+34⁴ = 6751269 = 3⁹·7³; **level-free radical-collapse dichotomy** (Prop 99.1: q₇ > 1 ⟺ rad(p)rad(q) < r/rad(r), a formal identity — 0 mismatches on all 20 653), k-stratum analogue (k = 2 record **q₇ = 1.2263** at 4+2²+1⁴ = 3²), off-family (1,1,1,p²,q⁴,s²,−r) at r ≤ 10⁶ — 2 817 661 members, dichotomy exact on all, 39 exceptionals (29 underlying after the p ↔ s power-swap symmetry), **overall n = 7 record q₇ = 1.2503** at 3+125²+8⁴+7² = 19773 = 3²·13³ with 3¹² = 531441 embedded at q₇ = 1.1920; **tower audit of all 52 exceptionals**: telescoping 52/52 exact (< 10⁻⁹), DEEP 46/52, Λ⁷ < 1 set = non-DEEP set exactly, min margin −0.1695; **sitting hits on 8/52, all A-type**: the proved direction of the hit–transfer equivalence extends (Λ⁷ < 1 ⟹ hit, 6/6), and the **converse fails for the first time — the n = 7 gap phenomenon (Thm 102.4, ledger (x))**: exactly 2 counterexamples, both mirror-form abc hits {tᵢ, tⱼ, −(tᵢ+tⱼ)} (531441 = 1 + 531440, q(T) = 1.0804; 390625 + 848 = 391473 = 3⁷·179, q(T) = 1.0254) — structurally explained by the identity vacuum (Cor 94.3): at n ≥ 7 mirror hits decouple from the merge tree, and WP-21 is re-scoped to non-A hits (Conjecture 102.5) |
| XXI | **The A-type mirror stratum (WP-27) + the gap window (ledger (y))**: mirror-hit classification on height-dominant census tuples — A-type sitting triples = exactly the mirror triples T_j = (−H, t_j, H−t_j) (Thm 104.1; the non-A pair-sum stratum carries 3-partition labels and 0 hits on E₇); **level-free mirror dichotomy** q(T_j) > 1 ⟺ rad(t_j)rad(H−t_j) < H/rad(H) (Cor 104.2 — 0 mismatches on 61 959 + 11 270 644 mirror triples) with **shift-radical readings** T₁/T_{p²}/T_{q⁴}/T_{s²} (Prop 104.3, the n = 7 Cor 84.2); **the gap window (Thm 104.4)**: transfer ⟺ sub-radicality (Λ⁺ = log ρ/log R level-free), the failure locus of the hit–transfer converse is exactly the super-radical window R ≤ ρ′ < H, and on DEEP exceptionals every mirror hit is **deep-window**, ρ > √(HR) (Cor 104.5) — grade is a property of the pair (ρ, R), exhibited by identical hit values (−531441, 1, 531440) at SUPER (R = 63 570, gap tuple) vs SUB (R = 387 114); **family mirror-silence** (Thm 105.1: 0 mirror hits on all 61 959 triples at r ≤ 10⁷ — the 12 exceptional family members carry no sitting hit at all); **off-family mirror census** (Prop 105.2: 181 hits at r ≤ 10⁶ — t = 1: 145, t = p²: 1, t = q⁴: 35, t = s²: 0 — all in parity patterns B/C, none in A, pattern-aware power-swap symmetry exact; mirror record q(T) = 1.2353 at 3+2²+5⁴+77² = 6561 = 3⁸); **full E₇ grade audit (Prop 106.1)**: 54 ordered hits = 30 sub-radical + 6 boundary (ρ = R = 6, the k = 2 record tuple, whose tower Λ⁷ < 1 beats the direct branch via merges) + **18 strictly super-radical on exactly the 2 gap tuples**; on both gap tuples the tower minimum is attained AT the mirror hit, Λ⁷ = Λ_d = Λ⁺(T_hit) exact (< 10⁻⁹, Cor 106.2); 0 non-A hits (Conj 102.5(ii) vacuous on E₇) — **WP-22 re-scoped (ledger (y))**: "every sitting hit on an exceptional is sub-radical" (118/118 at n = 5/6) fails at n = 7 with 24 hits in R ≤ ρ′ < H |
| XXII | **WP-27 refinement: the 10× mirror scale-up + the collapse realization (ledger (z))**: off-family mirror census at r ≤ 10⁷ — 52 101 019 members, dichotomy exact with 537 122-point float cross-check, **492 mirror hits on 483 members, pattern A now inhabited** (18 hits), swap symmetry exact, **new overall n = 7 record q₇ = 1.3004** at 3+256²+43⁴+343² = 3 601 989 = 3¹⁰·61 realized in 3 ordered members by the **power-role rotation** (Prop 108.1: entries {2¹⁶, 43⁴, 7⁶} re-slotted across p²/q⁴/s² — 3 of 4 rotations, the 4th blocked by s-odd), and **new mirror-hit record q(T) = 1.4433** at 512 001 = 3⁵·7²·43 — on a *non-exceptional* member, shared by an additive-coincidence twin; **family mirror-silence persists at r ≤ 3·10⁷** (0 hits on 47 632 members; family record q₇ = 1.1682 at 4+4489²+26⁴ = 20 608 101 = 3¹⁰·349); k = 2 at r² ≤ 10¹⁰: 133 members, **2 new exceptional identities** (14282, 13, 14283) q₇ = 1.1691 and (1922, 43, 2667) q₇ ≈ 1.0000; **the extended exceptional set Ẽ₇ (153 = 20 + 3 + 130)**: telescoping 153/153, DEEP 145, **78 ordered hits = 42 SUB + 6 BOUND + 30 SUPER on 12 tuples, 4 gap tuples** (G1/G2 + new G3 = 3⁵·11²·13², G4 = 3¹⁴) with **Λ⁷ = Λ⁺(T_hit) on 4/4**, deep window **30/30, 0 violations**, 0 non-A hits; **the g-corrected sitting criterion (Thm 108.0)** with its g-block locus uninhabited (all sub-1 branches g = 1); **the collapse realization (Thm 108.2, ledger (z))**: the 3 **merge-rescued** DEEP tuples (Λ_d = 1.2522 > 1 > Λ⁷ = 0.999252) carry no sitting hit — the first counterexamples to the tower form of Prop 102.3 — but attain Λ⁷ at the **full-collapse abc hit 3 + 2·773² = 7²·29³** (q(T) = 1.0173, SUB, ρ′ = 941 514 < R), invisible to the one-level sitting scan (3 = 1+1+1 absent from V₁, the {1,1}→2 merge PC-blocked by gcd(2, 4096) = 2, delivered one level down via the PC chain {4096,5041}→9137, {1185921,9137}→1195058 with pairwise −3): **every sub-1 tower branch on Ẽ₇ is realized by a genuine g = 1 hit (11/11 = 8 sitting + 3 collapse)** — the tower form repaired at collapse depth, the Depth Dichotomy converse failing for the first time with every failure witnessed |
| XXIII | **WP-28: the horizon push + the depth-stratified collapse census + the g-block hunt (ledger (aa))**: off-family mirror census at r ≤ 2·10⁷ — 124 563 019 members, dichotomy exact with 1 284 153-point float cross-check, **669 mirror hits on 660 members, pattern A at 22 hits with the q⁴-slot newly inhabited** (A/1: 16, A/p²: 1, A/q⁴: 4, A/s²: 1), swap symmetry exact, grades SUB 664 / BOUND 0 / SUPER 5 on the same 4 members, exceptionals 169 in 127 orbits, **record q₇ = 1.3004 and mirror record q(T) = 1.4433 unreached**; new sub-record hits q(T) = 1.3607 (t = 5⁴) at 2673 = 3⁵·11, 1.3235 at 59 049 = 3¹⁰, 1.2837, 1.2818 (t = 29⁴); **coincidence census: 51 multi-member heights (133 members) = 40 rotations + 11 additive coincidences**; **family census to r ≤ 10⁸ — the mirror-silence breaks with exactly one hit**: q(T) = 1.0094, SUPER-radical, at 4 + 1² + 98⁴ = 92 236 821 = 3·83²·4463, on the new gap tuple G5 (Λ⁷ = 1.0972, attained AT the hit — the transfer criterion vindicated, not violated; silence endpoint exactly 3·10⁷); k = 2 at r² ≤ 10¹¹: 256 members, 6 exceptionals, **new #2 record q₇ = 1.2238** at 4 + 24482² + 323⁴ = 107163² = (3⁷·7²)²; **refreshed Ẽ₇ = 204 = 29 + 6 + 169**: telescoping 204/204, DEEP 195, Λ⁷ < 1 on 12 = 9 non-DEEP + 3 merge-rescued, non-DEEP ⊆ sub-1 9/9, **90 ordered hits = 48 SUB + 6 BOUND + 36 SUPER, 5 gap tuples (G5 joins), attainment at best hit 5/5, deep window 36/36, 0 non-A hits**; **the depth-stratified collapse census (Thm 112.2: depth ≤ n − 3 = 4)**: attainment depths [(0, 9), (1, 3)], g = 1 and H > ρ′ on all 12, hidden-hit census **36 g = 1 q > 1 triples at depth ≤ 1 on exactly the 3 merge-rescued tuples**; **the g-block hunt: 22 sub-radical triples in the depth ≤ 1 closure, all g = 1 — the Thm 108.0(iii) locus stays uninhabited**; **ledger (aa): the t = 1 sitting form of Thm 108.2(i) is census-accidental** — the new non-DEEP sub-1 tuple (1, 1, 1, 4, 65⁴, 43², −3⁹·907) attains at the sitting mirror triple (−H, 1856, H − 1856), t = 1856 = 2⁶·29, q(T) = 1.0343 (repaired: sitting attainment in mirror form (−H, t, H − t), t a positive group-sum, 9/9) |

## Headline theorems (proved + machine-verified)

1. **Parity structure of PC n-tuples**: n even ⟹ all entries odd; n odd ⟹ exactly one even entry.
2. **n = 4**: S(4) ⟺ Finiteness-A(δ), δ>0, modulo abc (Thm 31.6); Depth Dichotomy verified on
   ~4.3M tuples + adversarial strata (0 middle-zone).
3. **n = 5**: abc + {A₅(δ): δ>0} ⟹ S(5) (Thm 37.4); the transfer inventory is *finitely
   enumerable* (no completeness lemma needed); every q₅ > 1 tuple found (census B = 25/40 +
   2 orphans) is DEEP — abc silent on the entire known n = 5 exceptional set.
4. **Add-lift family** (1,1,p²,q⁴,−r^k), 2+p²+q⁴ = r^k: complete 5-triple classification,
   explicit Λ⁵, conditional silence; exactly two solutions to 10¹⁸ (67³ and 859³, both k = 3).

## Corrections ledger (self-auditing)

- (a) PR′ → PR″ (single-pair); (b) example family replaced by (1,3,M,−M−4), M ≡ 1 mod 6;
- (c) single-threshold A(ε₀/2) → family {A(δ)};
- (d) **primitivity gap**: direct-triple transfer valid only for primitive triples; all constants
  use g-corrected Λ⁺; verified *inert* on every tested stratum (Part VIII M1);
- (e) R₅ = rad(p)rad(q)rad(r) — no factor 2 for unit entries; (f) N1 classifier bugs fixed;
- (g) two census tuples reclassified naive-CASE-1 → DEEP under Λ⁺; (h) WP-1 closed, inert;
- (i) census extended to B = 40: the q₅ > 1 stratum is merge-frozen (0 visible PC merges) and entirely DEEP;
- (j) family-level classification supersedes per-tuple brute force; (k) WP-4 closed;
- (l) n = 5 merge-stability upgraded to a lemma (V(merged) ⊆ V(original)); (m) at n = 6 merge-stability fails — full inventory is exactly L₆ (7 multisets); (n) n = 6 PC-merge disjointness refuted (up to 15 = C(6,2) merges, attained);
- (o) Part X Cor 51.1: q₅(95, 8, 13123, 1) = **0.6438**, not 0.768 (transcription; margin −1.6635 re-verifies); (p) the embedding "inversion bound q₅ < q/(2−q)" downgraded from claim to open hypothesis — Q3 measures max embedded q₅ = 0.7398 against source hits ≥ 1.25;
- (q) **Part IX Prop 45.0(i)/(iv) circular and false as stated** — sub-family (γ) (p, q both odd, r even, k ∈ {1,2}) missed by every prior search; corrected by Prop 57.1 + censuses of Part XII (26 new exceptional tuples, all DEEP); (r) Part XII's sitting-conjecture (type III ⟹ entry coincidences) refuted — replaced by the c-vector trichotomy (Thm 58.1); (s) **Part XIII's Conjecture 66.2 (type-III silence) refuted** — 84 coprime accidental-type abc hits at small entries (max q(T) = 1.292) and 252 at n = 6 (max 1.4266); replaced by 66.2′ (exceptional tuples are hit-free in type III — Part XV strengthens to total sitting silence on the 78 then-known exceptionals: 0 hits of any type; Part XVI (ledger (t)) finds the boundary: first hit at (22, 59)). (t) **Part XV's total sitting silence is not a general phenomenon** — the first sitting hit on an exceptional tuple occurs at (22, 59) (E₂-type, q(T) = 1.3101), which is also the first non-DEEP exceptional (Λ = 0.9055 < 1; its Λ-attaining triple is the hit, as Manufacture demands); 66.2′ survives (structural at n = 5 via Thm 78.2, reduced to inequalities S1–S4 at n = 6 via Thm 80.1/80.2, 0 failures in 600 600 checks). (u) **Part XVI §80.3 doc typo** — the (1501, 31) height printed as 3 176 525; correct value 2+1501²+31⁴ = 3 176 524 (the inequality claim and both sitting-hit identifications are correct; only the arithmetic value was mistyped; the census itself registered 3176524). (v) **Part VII Thm 37.3 proof repair (statements unchanged)** — the merge-branch step Λ_M ≤ 1 is false in general: adversary (1, 5, 1024, 3, −1033) has Λ_M = 1.4973 > 1, and every n = 5 family tuple's unit merge {1, 1} has Λ_M = log 2R/log R > 1 (349/1483 n = 6 and 116/259 n = 5 sampled PC merges); repaired by absorbing Λ_M into the branch value (error exactly O(1/log R), Lemma 89.2 of Part XVIII); all recorded constants stand (orphan Λ⁵ 1.2429/1.3364 and the five k ≥ 2 Λ₆ values re-verified exactly). (w) **Part XVIII Prop 89.3's n = 4 identity census undercounts: the total is 12, not 6** — its λ = 1 (full-sum) case enumerated only weight shapes (2,2,·) and omitted (2,1,1), which covers all 4 coordinates exactly once (the 6 universal labels (eₘ, eᵢ, χⱼₖ), {j,k} = [4] ∖ {m,i} — the identities aₘ + aᵢ + aⱼ + aₖ = 0); corrected census 12/25/30 at n = 4/5/6 and **exactly C(n, 2) A-type for all n ≥ 7** (Thm 94.1 of Part XIX, brute-force ≡ constructive at n = 4..10, intersections machine-exact); the n = 5/6 counts, the B-iff-n=5 / C-iff-n=6 dichotomy, and every downstream application are unaffected. (x) **The WP-21 hit–transfer equivalence ("exceptional carries a sitting hit ⟺ Λ < 1") is false as an unscoped statement at n = 7** — Part XX finds exactly 2 counterexamples among the 52 n = 7 exceptionals, both A-type mirror-form abc hits {tᵢ, tⱼ, −(tᵢ+tⱼ)} with Λ⁷ > 1 (531441 = 1 + 531440, q(T) = 1.0804; 390625 + 848 = 391473 = 3⁷·179, q(T) = 1.0254); scope repair (Conjecture 102.5): the proved direction (Λⁿ < 1 ⟹ hit) stands level-free and extends 6/6 at n = 7, the transfer direction is re-scoped to non-A hits (0 counterexamples on E₇), and A-type mirror hits are tower-independent — explained by the identity vacuum (Cor 94.3: at n ≥ 7 only the trivial A-type triples are universal, so mirror hits decouple from the merge tree); the n = 5/6 exactness 118/118 is unharmed and now explained by the B-/C-type universal structure coupling hits to branches. (y) **WP-22 ("every sitting hit on an exceptional tuple is sub-radical", ρ′ < R — exact 118/118 at n = 5/6) is false as an unscoped statement at n = 7** — the Part XXI E₇ grade audit finds 24 sitting hits in the super-radical range R ≤ ρ′ < H: 18 strictly super-radical (ρ′ > R) on exactly the two gap tuples G1, G2 (ρ = 199 290 resp. 284 610, q(T) = 1.0804 resp. 1.0254) and 6 boundary hits (ρ′ = R = 6) on the k = 2 record tuple (1, 1, 1, 1, 4, 1, −9); scope repair (Thm 104.4/Cor 104.5 of Part XXI): per triple, sub-radicality ⟺ Λ⁺(T) < 1 is level-free and exact; per tuple, "hit ⟺ Λ⁷ < 1" holds iff the hit set avoids the gap window [R, H); on DEEP exceptionals every mirror hit is deep-window super-radical (ρ > √(HR)) — and on both gap tuples the tower minimum is attained at the window hit itself (Λ⁷ = Λ_d = Λ⁺(T_hit), < 10⁻⁹); super-radicality is the quantitative signature of the vacuum decoupling, and the n = 5/6 exactness is unharmed (all 118 hits sub-radical — the transfer direction never faced the window). (z) **The tower form of Prop 102.3 ("Λ⁷ < 1 ⟹ a sitting hit", proved 6/6 on E₇) is false as stated at n = 7 scale** — Part XXII finds 3 counterexamples among the 153 exceptionals of Ẽ₇: the merge-rescued DEEP tuples (rotations of (1, 1, 1, 4096, 1185921, 5041, −1195061), 1195061 = 7²·29³) have Λ_d = 1.2522 > 1 but Λ⁷ = 0.999252 < 1 and carry no sitting hit; the failure is one of visibility, not validity — each sub-1 branch is attained at a genuine g = 1 abc hit one merge level down, the full-collapse reading 3 + 2·773² = 7²·29³ (q(T) = 1.0173, sub-radical, ρ′ = 941 514 < R = 951 258), invisible to the one-level sitting scan because the collapse value 3 = 1 + 1 + 1 is a three-entry sum (absent from V₁, with the {1, 1} → 2 merge PC-blocked at level 7 by gcd(2, 4096) = 2) and is delivered only through the PC chain {4096, 5041} → 9137, {1185921, 9137} → 1195058 with pairwise 1195058 − 1195061 = −3; scope repair (Thm 108.2 of Part XXII): **Λ⁷ < 1 ⟹ a genuine g = 1 abc hit at merge depth ≤ 4**, realized 11/11 on Ẽ₇ (8 sitting mirror-form + 3 collapse) — the tower never certifies a sub-1 value without a witnessing hit; the Depth Dichotomy direction non-DEEP ⊆ {Λ⁷ < 1} stands (8/8 + 6/6 on E₇ + 30/30 at n = 6) while its converse fails for the first time, every failure witnessed; the g-block locus of Thm 108.0(iii) (sub-1 branches with g ≥ 2) is so far uninhabited. (aa) **Two scope repairs at the WP-28 horizons, both machine-witnessed**: (i) the t = 1 sitting form of Thm 108.2(i) ("the mirror triple (−H, 1, H−1)") is census-accidental — the new non-DEEP sub-1 tuple (1, 1, 1, 4, 65⁴, 43², −3⁹·907) (off-family, q₇ = 1.0097, Λ_d = Λ⁷ = 0.976181) attains its tower minimum at the sitting mirror triple (−17 852 481, 1856, 17 850 625) with t = 1856 = 1 + 1 + 1 + 2² + 43² = 2⁶·29 ≠ 1, a genuine g = 1 sub-radical hit (ρ′ = 2·29·5·13·3·907 = 10 258 170 < R = 15 210 390, q(T) = 1.0343); repaired statement: every non-DEEP sub-1 tuple attains at a sitting MIRROR-FORM triple (−H, t, H − t) with t a positive group-sum of entries (9/9 on the refreshed Ẽ₇; the realization theorem Λ⁷ < 1 ⟹ genuine g = 1 hit is unaffected); (ii) the family mirror-silence of Thm 109.2 has the exact endpoint r ≤ 3·10⁷ — at r ≤ 10⁸ there is exactly one family mirror hit (q(T) = 1.0094, SUPER-radical, at 92 236 821 = 3·83²·4463), sitting on the new gap tuple G5 whose tower minimum it attains (Λ⁷ = Λ⁺(T_hit)): the transfer criterion predicts precisely this shape, so the breach confirms rather than wounds the theory; no ledger entry for the depth census ([(0, 9), (1, 3)], bound 4 intact) or the g-block hunt (22 sub-1 triples, all g = 1) — both confirm the standing repaired statements.

## Verifiers

Pure-Python, exact integer arithmetic (SPF sieve + deterministic Miller–Rabin + Pollard rho);
no third-party dependencies.

```bash
python3 verifiers/verify_part2.py   # Part II harness
python3 verifiers/verify_part3.py   # Part III: Tests A–F
python3 verifiers/verify_part4.py   # Part IV: split calculus
python3 verifiers/verify_part5.py   # Part V: K1–K4
python3 verifiers/verify_part5b.py  # Part V: K5 Nagell enumeration (r ≤ 99)
python3 verifiers/verify_part6.py   # Part VI: L2a/L2b/L4
python3 verifiers/verify_part6b.py  # Part VI: L1/L2c/L2d/L4b
python3 verifiers/verify_part6c.py  # Part VI: Dichotomy classification (24/112/0)
python3 verifiers/verify_part7.py   # Part VII: N0/N1/N3/N4/N2
python3 verifiers/verify_part7b.py  # Part VII: N2b/N1b/N3b/N4b
python3 verifiers/verify_part7c.py  # Part VII: N5a/N5b/N6 (naive vs Λ⁺)
python3 verifiers/verify_part8.py   # Part VIII: M1/M2/M3
python3 verifiers/verify_part9.py   # Part IX: T9a/T9b/T9c
python3 verifiers/verify_part10.py  # Part X: P1/P2/P3
python3 verifiers/verify_part11.py  # Part XI: Q1/Q2/Q3
python3 verifiers/verify_part12.py  # Part XII: R1/R2/R3/R3b/R5/R5b/R4
python3 verifiers/verify_part13.py  # Part XIII: R1/R2/R2b/R3/R4/R5
python3 verifiers/verify_part14.py  # Part XIV: R1/R2/R3/R4
python3 verifiers/verify_part15.py  # Part XV: R1/R2/R3/R4
python3 verifiers/verify_part16.py  # Part XVI: R1/R2/R3/R4
python3 verifiers/verify_part17.py  # Part XVII: R1/R2/R3/R4
python3 verifiers/verify_part18.py  # Part XVIII: R1/R2/R3/R4
python3 verifiers/verify_part19.py  # Part XIX: R1/R2/R3/R4
python3 verifiers/verify_part20.py  # Part XX: R1/R2/R3/R4
python3 verifiers/verify_part21.py  # Part XXI: R1/R2/R3/R4
python3 verifiers/verify_part22.py  # Part XXII: R1/R2/R3/R4/R4b/R5
python3 verifiers/verify_part23.py  # Part XXIII: R1/R2/R3/R4/R4b/R5
```

Run logs for Parts VII–XIX are in `logs/`. Runtime: seconds to a few minutes each;
the MITM stratum (verify_part8.py M1, verify_part9.py T9b) takes ~2–3 minutes,
verify_part11.py Q2 (census to r ≤ 49 999) and verify_part12.py R3/R5 (~4–6 minutes);
verify_part13.py runs in ~50 s (SPF sieve to 10⁷ + 13× (γ2) scale-up + 10⁷ k = 1 census);
verify_part14.py runs in ~9 min (18× (γ2) scale-up to q ≤ 31623 via unitary divisors,
30× four-corpus sitting catalogue incl. n = 6, inversion at splits ≤ 512);
verify_part15.py runs in ~12 min (78-tuple exceptional audit, exact strand theory,
(γ2) census to q ≤ 10⁵ with q⁴ + 2 ≤ 10²⁰);
verify_part16.py runs in ~2.5 h (k = 1 census to r ≤ 10⁸ with sitting-inequality blocks,
inventories on 2115 samples, (γ2) census to q ≤ 10⁶ with q⁴ + 2 ≤ 10²⁶ — R4 dominates);
verify_part17.py runs in ~16 min (k = 1 census to r ≤ 10⁹ with sitting-inequality blocks,
full Λ-audit of all 118 exceptionals, strand snapshots + forward predictions, closed-form
transfer constants on 1650 tuples — R2 dominates);
verify_part18.py runs in ~3 s (identity-triple census 30/25, full tower on the 30 n = 6
exceptionals with recorded-value regressions, the Λ_M > 1 census, abc-shadow);
verify_part19.py runs in ~8 s (universal census 12/25/30/C(n,2) with brute-force cross-check,
parity + odd-level merge structure with exact D_M replication, tower Λ⁷ vs fully telescoped
chains 130/130, n = 7 family census 3 492 members);
verify_part20.py runs in ~12 s (n = 7 family census to r ≤ 10⁷ — 20 653 members with the
level-free dichotomy exact, k ≥ 2 strata, off-family census to r ≤ 10⁶ — 2 817 661 members
with the generalized dichotomy exact, full tower + sitting-hit audit of all 52 exceptionals
with A-type certification and the two n = 7 gap counterexamples, record/regression block);
verify_part21.py runs in ~11 s (mirror censuses of both n = 7 families — family mirror-silence
on 61 959 triples at r ≤ 10⁷, off-family 181 mirror hits on 11 270 644 triples at r ≤ 10⁶ —
the full hit-grade audit of all 52 exceptionals with 18 super-radical hits on the gap tuples,
Λ⁷ = Λ⁺(T_hit) attained on both, and record/regression blocks);
verify_part22.py runs in ~2.5 min (the 10× mirror scale-up: off-family census to r ≤ 10⁷ —
52 101 019 members, 492 mirror hits, pattern A inhabited, records q₇ = 1.3004 and q(T) = 1.4433 —
family silence to r ≤ 3·10⁷, k = 2 to r² ≤ 10¹⁰, the Ẽ₇ audit of 153 exceptionals with 4 gap
tuples, the deep window 30/30, and the sub-1 tower realization R4b: 8 sitting + 3 collapse hits
with the Lemma-108.2 delivery mechanism asserted);
verify_part23.py runs in ~6 min (the horizon push: off-family census to r ≤ 2·10⁷ — 124 563 019
members, 669 mirror hits, pattern A at 22 hits with the q⁴-slot newly inhabited — family census
to r ≤ 10⁸ where the mirror-silence breaks with exactly one super-radical hit on a gap tuple,
k = 2 to r² ≤ 10¹¹ with the new #2 record q₇ = 1.2238, the refreshed Ẽ₇ = 204 audit with 5 gap
tuples, the depth-stratified collapse census [(0, 9), (1, 3)] against the bound 4, the hidden-hit
census (36 hits on exactly the 3 merge-rescued tuples), and the g-block hunt (22 sub-1 triples,
all g = 1 — the locus stays uninhabited)).

## Documents

- `docs/PART_VII.md` — the n = 5 transfer calculus (§35–§40)
- `docs/PART_VIII.md` — invariance audit, deeper census, shape classification (§41–§44)
- `docs/PART_IX.md` — add-lift template classification (§45–§48)
- `docs/PART_X.md` — parity program, second-order lifting, deepness audit (§49–§52)
- `docs/PART_XI.md` — the Manufacture Theorem, extended census, hit-driven avenue (§53–§56)
- `docs/PART_XII.md` — census-gap repair, sitting classification, 26 new exceptional tuples (§57–§61)
- `docs/PART_XIII.md` — radical-collapse dichotomy, scaled censuses, type-III hit-free phenomenon (§62–§67)
- `docs/PART_XIV.md` — unitary-divisor parametrization, closed WP-17a census, refutation of type-III silence (§68–§72)
- `docs/PART_XV.md` — k = 2 stratum, exact strand theory, total silence on the exceptional set, census q ≤ 10⁵ (§73–§77)
- `docs/PART_XVI.md` — family inventories proved, sitting silence as radical inequalities, first sitting hit, censuses r ≤ 10⁸ / q ≤ 10⁶ (§78–§82)
- `docs/PART_XVII.md` — hit–transfer equivalence, closed-form transfer constants, full Λ-audit of 118 exceptionals, census r ≤ 10⁹ (§83–§88)
- `docs/PART_XVIII.md` — tower of transfer constants, identity census, Λ_M > 1 proof repair, n = 6 Master Reduction (§89–§93)
- `docs/PART_XIX.md` — universal identity census at all n, vacuum at n ≥ 7, odd-level merge structure, tower Λ⁷ with full telescoping, n = 7 Master Reduction (§94–§98)
- `docs/PART_XX.md` — the n = 7 exceptional census (WP-25): family to r ≤ 10⁷, k ≥ 2 stratum, off-family census, level-free radical-collapse dichotomy, tower audit of 52 exceptionals, the A-type hit stratum and the n = 7 gap phenomenon (§99–§103)
- `docs/PART_XXI.md` — the A-type mirror stratum (WP-27): mirror-hit classification, level-free mirror dichotomy, shift-radical readings, the gap window, family mirror-silence, the off-family mirror census, and the full E₇ hit-grade audit with 18 super-radical hits (§104–§107)
- `docs/PART_XXII.md` — WP-27 refinement: the 10× mirror scale-up, the power-role rotation, the g-corrected sitting criterion, the Ẽ₇ grade audit with 4 gap tuples, and the collapse realization of sub-1 tower branches (§108–§111)
- `docs/PART_XXIII.md` — WP-28: the horizon push (off-family r ≤ 2·10⁷, family r ≤ 10⁸, k = 2 at r² ≤ 10¹¹), the attainment-depth hierarchy, the t-generalized sitting form, the refreshed Ẽ₇ = 204 audit with 5 gap tuples, the depth-stratified collapse census, and the g-block hunt (§112–§115)
- `docs/PARTS_0-VI_SUMMARY.md` — distilled summary of Parts 0–VI

## Status legend

▸ proved here ◂ cited ✦ open
