# PART XXV — WP-30: The Decade Horizon Push (off-family r ≤ 10⁸, family r ≤ 10⁹, k = 2 at r² ≤ 10¹³), the Third Family Breach, and the g-2 Dominance Locus (§§120–123)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XXIV. WP-30 executes the decade horizon push on four simultaneous fronts. **(1) Scale-ups:** the off-family mirror census doubles to r ≤ 10⁸ — **943 467 414 PC+ND members, 1387 mirror hits on 1372 members, pattern A grows to 94 hits**, the overall record q₇ = 1.4334 and the mirror record q(T) = 1.4433 both UNREACHED, and a **NEW sub-record mirror hit q(T) = 1.3439 carried by ALL 15 ordered members of the height 99⁴ = 3⁸·11⁴** — the first fifteen-fold additive-coincidence height (Prop 121.1) — the family census grows 3.33× to r ≤ 10⁹ where **a THIRD mirror-silence breach appears**, and it is qualitatively new: **q(T) = 1.0124, SUB-radical, at 4 + 11² + 152⁴ = 533 794 941 = 3⁶·732 229, a member with q₇ < 1** — the first breach OFF the exceptional set, refining the transfer theory into a clean dichotomy (Prop 121.2) — and the k = 2 stratum grows 10× to r² ≤ 10¹³ with **two new exceptionals** (Prop 121.3). **(2) The refreshed exceptional set Ẽ₈ = 403 = 56 family + 11 k = 2 + 336 off-family** receives the full audit: **every Part XXIV census is stable** — DEEP 382, Λ⁷ < 1 on 18 = 15 non-DEEP + 3 merge-rescued, 114 ordered hits = 66 SUB + 6 BOUND + 42 SUPER on exactly the same 6 gap tuples, deep window 42/42, attainment 6/6, best per-tuple hit quality 1.3418, DARK exactly 6, hidden census 36 on 3, g-block 28/12 all genuine, attainment depth [(0, 15), (1, 3)] (Prop 122.1). **(3) The pattern-A g-structure census (new theory):** on the 68 even-H tuples of Ẽ₈, the sitting comparison λ(t = 2) < λ(t = 1) holds on 62; the **g-2 DOMINANCE locus {λ(t = 2) < 1 ≤ λ(t = 1)} is inhabited by EXACTLY the four sub-1 tuples of the 2·3¹⁵ cluster** — the g-corrected realization of Thm 116.2 is not an accident of the audit horizon but the exact footprint of the dominance locus (Prop 120.1). **(4) Depth-3 exhaustion:** the hidden-hit census and the g-block hunt, extended one PC-merge level deeper, both return **0 at depth 3** — the collapse phenomena of Parts XXII–XXIV are fully visible at depth ≤ 2 against the theoretical bound n − 3 = 4 (Prop 120.3). **(5) Ledger (cc):** the third breach forces the transfer dichotomy (i); the g-2 dominance locus closes the gap between the even-H structure and the g-corrected realization (ii); depth-3 exhaustion sharpens the depth census (iii).

---

## §120. Theory: the g-2 dominance locus, the DARK structure, the depth-3 exhaustion ▸

**Setting.** As in Part XXIV §116 ▸: census tuples **a** = (1, 1, 1, 1, p², q⁴, −r) (family) or (1, 1, 1, p², q⁴, s², −r) (off-family), PC+ND, height-dominant with H = r; R = rad(**a**); the full tower Λ⁷ = min λ over the PC-merge closure with λ(T) = log ρ′(T)/log R, ρ′ = g·rad(T/g) for g = gcd(T); the hit test M′ > ρ′ with M′ = max|T|/g (Thm 108.0(i) ▸, level-free); grades SUB/BOUND/SUPER by ρ′ vs R. For a pattern-A tuple (p, q, s all odd), H = 3 + p² + q⁴ + s² is even (Prop 116.1 ▸), so the two candidate sitting triples are (−H, 1, H − 1) with g = 1, ρ′₁ = rad(H)·rad(H − 1), and (−H, 2, H − 2) with g = 2, ρ′₂ = 2·rad(H/2)·rad((H − 2)/2), M′₂ = H/2.

**Definition (the g-2 dominance locus). ▸** For an even-H tuple write λ₁ = log ρ′₁/log R and λ₂ = log ρ′₂/log R. The tuple lies in the **g-2 dominance locus** when λ₂ < 1 ≤ λ₁: the t = 2 sitting triple is sub-radical relative to the parent while the t = 1 triple is blocked.

**Proposition 120.1 (the g-2 dominance locus is exactly the 2·3¹⁵ sub-1 cluster). ▸** *On the refreshed Ẽ₈ = 403 (§122), exactly 68 of the audited tuples have even H. On these 68: λ₂ < λ₁ on 62; the t = 1 form is already sub-radical (λ₁ < 1) on 0; both forms are blocked (λ₁ ≥ 1 and λ₂ ≥ 1) on 64; and the g-2 dominance locus {λ₂ < 1 ≤ λ₁} is inhabited by EXACTLY 4 tuples — the four sub-1 non-DEEP tuples of the 2·3¹⁵ cluster (rotations of (1, 1, 1, 11⁶, 53⁴, 4363², −2·3¹⁵) and of (1, 1, 1, 83², 73⁴, 541², −2·3¹⁵)). In particular the four g = 2 attainments of Thm 116.2 ▸ are precisely the tuples where the sitting min λ(T) equals λ₂ < 1 while the g = 1 alternative is blocked — the g-corrected realization is the exact footprint of the dominance locus.*

*Proof (machine, R4). The census loops over rows_all, selects H even, computes ρ′₁, ρ′₂ from rad_s factorizations exactly, and classifies; the counters (68, 62, 4, 0, 64) are pinned as asserts. The 4 dominance examples are logged with λ₁ = 1.1465 > 1 ≥ λ₂ = 0.9596 (two tuples) and λ₁ = 1.1292 > 1 ≥ λ₂ = 0.9451 (two tuples), and the assert `len(ge2_dom_examples) == 4 and all(H == 28697814)` pins the cluster membership. The R4b attainment logs show each of the four attains at (−28 697 814, 2, 28 697 812) with g = 2, ρ′ = 7 826 676, M′ = 3¹⁵ (pinned). ∎*

*Remark.* λ₂ < λ₁ on 62/68 even-H tuples: the g = 2 division almost always lowers the sitting radical pair, but only on 2·3¹⁵ does the drop cross the radical boundary of the parent. The locus is a measure-zero resonance in the census — and every genuine g ≥ 2 abc hit found so far lives on it. ✦ Whether g ≥ 3 attainments exist (needing H divisible by 3 with the right co-divisors) is open (§123, WP-31).

**Proposition 120.2 (DARK structure: the 2·3^k profile). ▸** *The 6 DARK tuples of Prop 116.3 ▸ persist unchanged at the Ẽ₈ = 403 horizon — exactly 6 non-DEEP tuples with Λ⁷ ≥ 1, no mirror hits, no hidden hits at depth ≤ 3 — and the NEW factorization audit shows every DARK height factors as H = 2·3¹⁵ = 2·3^k with the cofactor entries absorbing all other primes: pf(28 697 814) = {2: 1, 3: 15} on 6/6, and all 6 DARK heights are even.*

*Proof (machine, R4). The dark list (`not r[4] and r[3] >= 1`) has length 6 (pinned, equality); the membership regression against the six Part XXIV DARK tuples passes (`_missing` empty, asserted); `_all_even` is asserted True; pfactor_fast(H) is logged per tuple and shows {2: 1, 3: 15} on all six. ∎*

*Consequence.* The corrected Depth Dichotomy of Part XXIV (Λ⁷ < 1 ⟹ non-DEEP; non-DEEP + not-DARK ⟺ Λ⁷ < 1) is stable through the decade push, and the DARK phenomenon remains confined to the single height 2·3¹⁵. The natural conjecture — **DARK tuples can only occur at even heights H = 2·3^k** — is now supported at every audited horizon; its mechanism would run through the same sitting-pair arithmetic as Prop 120.1 (the t = 2 triple inherits g = 2 and the 3-power tower of H/2), and is WP-31's first target. ✦

**Proposition 120.3 (depth-3 exhaustion of the hidden and g-block phenomena). ▸** *Extending the depth-stratified instruments of Parts XXIII–XXIV one PC-merge level deeper on all 403 tuples of Ẽ₈:*

*(i) the depth-3 hidden-hit census (g = 1, q > 1, non-sitting triples first visible only at merge depth 3) returns **0 hits on 0 of 403 tuples** — the entire hidden phenomenon remains the 36 depth-1 hits on the 3 merge-rescued rotations (regression exact), with nothing new at depth 2 (0, regression exact) or depth 3;*

*(ii) the depth-3 g-block extension returns **0 new λ < 1 triples at either g** — the g-block census stays 28 g = 1 + 12 g ≥ 2 (all genuine, 0 blocked) at depth ≤ 1, with 0 additions at depth 2 and 0 at depth 3.*

*Proof (machine, R4b). The depth-3 pass computes W2 = height-keeping PC-merges of the depth-1 merges W1, then W3-triples = full_triples of height-keeping merges of W2, dedups against the seen-set of all shallower triples, and applies the same g = 1, q > 1 (resp. λ < 1) filters; counters (0, 0) and (0, 0, 0, 0) are pinned as asserts, as are the depth-1/2 regressions (36, 3), (0, 0), (28, 12, 12, 0), (0, 0, 0, 0). The attainment-depth distribution [(0, 15), (1, 3)] against the bound n − 3 = 4 (Thm 112.2 ▸) is re-pinned. ∎*

*Consequence (ledger (cc)(iii)).* Through 10⁸/10⁹/10¹³, every collapse-type phenomenon on Ẽ₈ is exhausted by depth 2 — max observed depth 1 against the theoretical ceiling 4. Either deeper phenomena require larger exceptional sets, or the true bound is far below n − 3 on this census. ✦

---

## §121. The censuses at 10⁸, 10⁹, 10¹³ ▸

**Proposition 121.1 (the off-family mirror census at r ≤ 10⁸; the 99⁴ fifteen-fold coincidence). ▸** *On the off-family (1, 1, 1, p², q⁴, s², −r), s odd, at r ≤ 10⁸ — all 943 467 414 PC+ND ordered members (2 817 661 at 10⁶, 52 101 019 at 10⁷, 124 563 019 at 2·10⁷, 395 379 683 at 5·10⁷, all exact ▸):*

| quantity | value |
|---|---|
| integer dichotomy (q₇ > 1 ⟺ rad-criterion) | **exact, 0 mismatches**; float cross-check on all exceptionals/hits + 9 726 464 sampled members: 0 mismatches |
| mirror hits (g = 1, q(T) > 1, ρ′ < r) | **1387 on 1372 members** — t = 1: 1214, t = p²: 14, t = q⁴: 155, t = s²: 4 (at 5·10⁷: 938/13/118/2 exact ▸) |
| pattern hits | **A: 94** (A/1: 80, A/p²: 2, A/q⁴: 10, A/s²: 2); B: 1033 (902/12/117/2); C: 260 (232/0/28/0) |
| pattern-aware power-swap symmetry | **exact** (A: p² = 2 vs s² = 2; C: p² = 0 vs s² = 0) |
| grades | **SUB 1382, BOUND 0, SUPER 5 on the same 4 members** as Parts XXII–XXIV ▸ |
| exceptionals (q₇ > 1) | **336 in 246 swap orbits** (270 in 196 at 5·10⁷, exact ▸); **overall record q₇ = 1.4334 at 47 474 973 = 3²·7⁴·13³ UNREACHED**; new #3: **q₇ = 1.2733 at 3 + 6962² + 7⁴ + 1331² = 50 243 409 = 3⁶·41³** (R = 1 117 578) — a second pure prime-power height in the top tier; then 1.2503 (19 773), 1.2346 (5 491 557) |
| NEW sub-record mirror hit | **q(T) = 1.3439 (t = 1, ρ′ = 870 870, SUB) at ALL 15 ordered members of 3 + 9374² + 7⁴ + 2861² = … = 96 059 601 = 99⁴ = 3⁸·11⁴** — q ∈ {7, 13, 17, 19, 35, 41, 53, 59, 79, 89, 91 (×3), 95, 97}, all with the same radical product ρ′ = 870 870; the first FIFTEEN-fold additive-coincidence height (Part XXIII census: max multiplicity 4, at 21 141; the previous record height 3¹⁶ carried 13 hits on 13 members) |
| mirror records | q(T) = 1.4433 (512 001, both members, regression exact ▸) and 1.3607 (2673) unreached; then 1.3439 (NEW), 1.3418 (3¹⁶, 13 hits, regression exact ▸), 1.3235 (59 049) |
| coincidence census | **91 multi-member heights (264 members): 74 rotations + 17 additive coincidences** (at 5·10⁷: 73 heights, 217 members — exact ▸) |

*Proof (machine, R1). Exact-integer dichotomy with float cross-check as in Parts XXII–XXIV ▸; all counts pinned as asserts (the full table above is assert-covered); the 15 members of 99⁴ are pinned with type, q(T) and ρ′ uniformity. ∎*

**Proposition 121.2 (family at r ≤ 10⁹ — the third breach, the first SUB-radical, the first off the exceptional set). ▸** *On the family (1, 1, 1, 1, p², q⁴, −r) at r ≤ 10⁹ — all 675 835 PC+ND members (272 119 at 3·10⁸, 118 965 at 10⁸, 47 632 at 3·10⁷, 20 653 at 10⁷, 3492 at 10⁶, all exact ▸), g = 1 on all mirror triples:*

| quantity | value |
|---|---|
| mirror hits at r ≤ 10⁹ | **3** (2 at 3·10⁸ exact ▸; 1 at 10⁸ exact ▸; 0 at 3·10⁷ — silence regression exact ▸) |
| the breaches | **NEW: q(T) = 1.0124, q⁴-type (t = 152⁴), ρ′ = 417 370 530, SUB-radical, at 4 + 11² + 152⁴ = 533 794 941 = 3⁶·732 229** (R = 918 215 166 = rad(11)·rad(152)·rad(r) = 11·2·19·3·732 229); regressions: 1.0117 SUPER at 157 351 941 (G6 ▸), 1.0094 SUPER at 92 236 821 (G5 ▸) |
| exceptionals (q₇ > 1) | **56** (43 at 3·10⁸, 29 at 10⁸, exact ▸); record q₇ = 1.1682 at 20 608 101 unreached |

*Proof (machine, R2). Counts and grades pinned; the new breach pinned with type, ρ′, grade and value. ∎*

*Consequence (ledger (cc)(i) — the transfer dichotomy). ▸* The third breach has a different logical status from the first two: its member has **q₇ < 1** (533 794 941 vs R = 918 215 166 — not exceptional), so no gap-tuple machinery is involved, and its grade is **SUB** (ρ′ < R), so λ(T_hit) < 1 holds automatically — the hit is tower-certifiable by the realization direction (Thm 108.0(iii)/Thm 116.2 ▸), and indeed sits at the tower's own minimum semantics. The dichotomy now reads: **at every audited horizon, every SUPER-radical family breach sits on an exceptional member carried by a gap tuple with Λ⁷ = Λ⁺(T_hit) attained AT the hit (2/2: G5, G6 — the tower cannot certify what it cannot see below 1), while every SUB-radical breach is tower-certified and lives off the exceptional set (1/1: the 3⁶·732 229 member)** — 3/3 overall, with the off-family picture (sub-radical hits abound on non-exceptional members, e.g. 512 001) matching. The family mirror-silence of Thm 109.2 ▸ is now breached at three heights, all q⁴-type, with grades tracking exactly the transfer criterion. ✦ Whether a fourth breach appears before 10¹⁰, and whether every SUPER breach must be gap-carried (the 2/2 pattern), is open (§123, WP-31).

**Proposition 121.3 (the k = 2 stratum at r² ≤ 10¹³). ▸** *On the k = 2 tuples (1, 1, 1, 1, p², q⁴, −r²), 4 + p² + q⁴ = r², r² ≤ 10¹³ — all 1041 PC+ND members (523 at 10¹², 256 at 10¹¹, 133 at 10¹⁰, exact ▸):* **exceptionals q₇ > 1: 11** (9 at 10¹², 6 at 10¹¹, exact ▸) — the two new: q₇ = 1.0457 at 4 + 1 399 058² + 797⁴ = 1 536 507²; q₇ = 1.0201 at 4 + 286 894² + 1381⁴ = 1 928 619². *Record q₇ = 1.2263 (2, 1, 3) UNREACHED; the regression set (1.2263/1.2238/1.1691/1.0000) exact ▸.*

*Proof (machine, R3). Counters and top-of-list pinned; membership of the Part XXII–XXIV exceptional set asserted. ∎*

---

## §122. The refreshed exceptional set Ẽ₈ = 403: audit and Part XXIV stability ▸

**Proposition 122.1 (the audit). ▸** *Ẽ₈ = 403 = 56 family + 11 k = 2 + 336 off-family. All 403 tuples: PC+ND asserted; tower telescoping exact (< 10⁻⁹); **DEEP 382, Λ⁷ < 1 on 18, hit-carrying 17**; the sub-1 set = 18 = 15 non-DEEP + 3 DEEP (the 1 195 061 merge-rescued rotations ▸); **114 ordered hits = SUB 66 + BOUND 6 (on the k = 2 record tuple ▸) + SUPER 42 (on 6 tuples)**; 0 non-A hits and 0 A-certified non-mirror (Thm 104.1 ▸ vindicated at the new horizon); the deep window verified 42/42 with 0 violations (Cor 104.5 ▸); **6 gap tuples (G1–G6, unchanged — the third family breach adds NO gap tuple**, being SUB-radical on a non-exceptional member) with Λ⁷ = Λ⁺(T_hit) attained AT the best hit on 6/6; best per-tuple hit quality **1.3418** at (1, 1, 1, 42 954 916, 83 521, 8281, −43 046 721) (Λ⁷ = 0.7603, SUB) — unreached.*

*Proof (machine, R4). Every count is an assert; the grade triple (66, 6, 42), the gap pair (6, 6), the bestq tuple identity and the DARK/hidden/g-block censuses below are all pinned. ∎*

**Proposition 122.2 (Part XXIV stability). ▸** *Every Part XXIV census reproduces exactly at the doubled/expanded horizons:*

| census | Part XXIV (Ẽ₇ = 322) | Part XXV (Ẽ₈ = 403) |
|---|---|---|
| DEEP / Λ⁷<1 / hit-carrying | 301 / 18 / 17 | 382 / 18 / 17 (sub-censuses stable) |
| sub-1 = non-DEEP + DEEP | 18 = 15 + 3 | 18 = 15 + 3 |
| DARK (non-DEEP, Λ⁷ ≥ 1) | 6, all H = 2·3¹⁵, even | **6, unchanged**, pf = {2: 1, 3: 15} on 6/6 |
| hit grades | 66 SUB + 6 BOUND + 42 SUPER | same |
| gap tuples / attainment | 6 / 6 | 6 / 6 |
| best per-tuple hit quality | 1.3418 at 3¹⁶ | 1.3418 (unreached) |
| attainment depth | [(0, 15), (1, 3)] | [(0, 15), (1, 3)] |
| g-split of sub-1 branches | 14 g = 1 + 4 g ≥ 2 genuine, 0 blocked | same |
| repair check (g = 1 alternatives in depth ≤ 2 closures) | 0 on 4/4 | 0 on 4/4 |
| hidden hits (depth ≤ 1) | 36 on 3 of 322 | 36 on 3 of 403 |
| hidden hits (depth 2 / depth 3) | 0 / — | 0 / 0 |
| g-block (depth ≤ 1) | 28 g = 1 + 12 g ≥ 2 (12 genuine, 0 blocked) | same |
| g-block (depth 2 / depth 3) | 0 / — | 0 / 0 |
| pattern-A g-census | — (instrument new) | 68 even-H; λ₂ < λ₁ on 62; dominance locus 4 (the 2·3¹⁵ sub-1 cluster); λ₁ < 1 on 0; both blocked 64 |

*Proof (machine, R4/R4b). The right column is assert-covered in full; the left column is the Part XXIV pinned values ▸. ∎*

---

## §123. Records, ledger (cc), work program

**Records after WP-30** (all machine-pinned):
- Overall n = 7 record: **q₇ = 1.4334** at 3 + 32² + 83⁴ + 125² = 47 474 973 = 3²·7⁴·13³ (R = 226 590) — Part XXIV ▸, unreached at 10⁸.
- Mirror-hit record: q(T) = 1.4433 at both 512 001 members — Part XXII ▸, unreached. Sub-records: 1.3607 (2673), **1.3439 (NEW, ×15 at 99⁴)**, 1.3418 (3¹⁶).
- Family: record q₇ = 1.1682 unreached; mirror-silence breached at 3 heights (92 236 821 SUPER/G5, 157 351 941 SUPER/G6, **533 794 941 SUB/NEW**).
- k = 2: record q₇ = 1.2263 unreached; 11 exceptionals at 10¹³.
- Best SUPER-radical mirror hit (off-family): 1.0804 at 531 441 ▸.
- n = 5/n = 6 regressions: Λ₅(67³) = 1.2429, Λ₅(859³) = 1.3364, 5⁹ tuple q₆ = 1.3339/Λ₆ = 1.4183, k = 1 record q₆ = 1.4305 — all exact ▸.

**Ledger (cc).**
- **(i) The family transfer dichotomy (refines ledger (bb)(iii)).** The third family breach is SUB-radical on a non-exceptional member — the first breach the tower certifies. Corrected statement: SUPER-radical breaches ⟺ gap-tuple members with attainment at the hit (2/2); SUB-radical breaches are tower-certified and occur off the exceptional set (1/1, plus the entire off-family hit census). The silence endpoint 3·10⁷ (Part XXII ▸) and the breach list are exact.
- **(ii) The g-2 dominance locus (closes (bb)(i)).** The four g = 2 attainments of Thm 116.2 ▸ are exactly the tuples in the locus {λ(t = 2) < 1 ≤ λ(t = 1)} on even-H tuples (Prop 120.1) — the g-corrected realization is the footprint of a checkable sitting-pair inequality, not an audit accident. The locus had 4 inhabitants on 68 even-H tuples at 10⁸.
- **(iii) Depth-3 exhaustion (sharpens Thm 112.2 ▸).** Hidden-hit and g-block phenomena return 0 at depth 3 on Ẽ₈; max observed attainment depth 1 against the ceiling n − 3 = 4. No ledger correction — the bound stands; the observed gap widens.

**Machine verification.** `verifiers/verify_part25.py` (pure Python, exact integer arithmetic, SPF sieve to 10⁸ + 2 with radtab DP, deterministic Miller–Rabin/Pollard fallbacks, ~110 pinned asserts): R1 (off-family 10⁸: dichotomy, hits, patterns, orbits, coincidence census, 99⁴ ×15), R2 (family 10⁹: silence regressions, the three breaches), R3 (k = 2 10¹³), R4 (Ẽ₈ = 403 audit, DARK structure, pattern-A g-census), R4b (attainment depths, repair check, hidden/g-block to depth 3), R5 (records/regressions). Self-tests: rad_s vs rad_big on 60 values in (10⁸, 10⁹) and vs the small sieve on 60 in (10⁶, 2·10⁶), seed 21. Runtime ≈ 61 min (R1 scan ≈ 44 min dominates).

**Work program WP-31** (opened): (a) the DARK conjecture — no DARK tuples off heights 2·3^k; theory of the t = 2 sitting pair at 2·3^k; (b) g ≥ 3 attainments and the k-divisibility hierarchy of the dominance locus; (c) horizons 2·10⁸ / 3·10⁹ / 10¹⁴ and the fourth family breach; (d) the 99⁴-type multiply-coincident heights: classify heights r with ≥ 5 additive decompositions 3 + p² + q⁴ + s²; (e) the transfer dichotomy at the family horizon 10¹⁰; (f) depth-4 probes on any new exceptional set growth.
