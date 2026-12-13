# PART XXII — WP-27 Refinement: The 10× Mirror Scale-Up, the Power-Role Rotation, the Extended Exceptional Set Ẽ₇, and the Collapse Realization of Sub-1 Tower Branches (§§108–111)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XXI. WP-27's refinement front (Part XXI §107) is executed on four simultaneous fronts. **(1) Scale-ups:** the off-family mirror census grows 10× to r ≤ 10⁷ — **52 101 019 PC+ND members, 492 mirror hits on 483 members, pattern A now inhabited** (Prop 109.1) — the family mirror-silence extends 3× to r ≤ 3·10⁷ with **0 hits on all members** (Thm 109.2), and the k = 2 stratum grows 10× to r² ≤ 10¹⁰ with **two new exceptional identities** (Prop 109.3). **(2) Records:** the overall n = 7 record rises to **q₇ = 1.3004** at 3 + 256² + 43⁴ + 343² = 3 601 989 = 3¹⁰·61, realized in 3 ordered members by the **power-role rotation** (Prop 108.1), and the mirror-hit record rises to **q(T) = 1.4433** at 512 001 = 3⁵·7²·43 — a hit on a *non-exceptional* member (Prop 109.1). **(3) The extended exceptional set Ẽ₇** (153 = 20 family + 3 k = 2 + 130 off-family exceptionals) receives the full grade audit: **78 ordered sitting hits = 42 SUB + 6 BOUND + 30 SUPER; 4 gap tuples; the deep window verified 30/30; 0 non-A hits** (Prop 110.1, Cor 110.2). **(4) The collapse realization (ledger (z)):** the three **merge-rescued** DEEP tuples (Λ_d > 1 but Λ⁷ < 1) attain their tower minimum at the **full-collapse abc hit** 3 + 2·773² = 7²·29³ (q(T) = 1.0173, sub-radical) — a genuine g = 1 hit invisible to the one-level sitting scan; **every sub-1 tower branch on Ẽ₇ is realized by a genuine abc hit** (11/11: 8 sitting + 3 collapse), so the tower form of Prop 102.3 ◂ is *repaired at collapse depth*, not falsified (Thm 108.2).

---

## §108. Theory: the g-corrected sitting criterion, the power-role rotation, the collapse realization ▸

**Setting.** As in Part XXI §104 ◂: census tuples **a** = (1, 1, 1, 1, p², q⁴, −r) (family) or (1, 1, 1, p², q⁴, s², −r) (off-family), PC+ND, height-dominant with dominant entry −H, H = r; R = rad(**a**) (family convention of Prop 99.1 ◂: R = rad(p)rad(q)rad(r), the fixed entry 4 = 2² excluded; off-family: R = rad(p)rad(q)rad(s)rad(r)); exceptional iff q₇ > 1 iff R < H. Vanishing triples T with g = gcd(T), ρ′(T) = g·rad(T′), q(T) = log max|T′|/log ρ′, λ(T) = Λ⁺(T) = log ρ′/log R; grades SUB/BOUND/SUPER according as ρ′ < R, = R, > R. Λ_d the direct minimum, Λ⁷ the full tower (Thm 95.4 ◂, telescoping Prop 96.1 ◂), V = V(**a**) ∪ V(PC merges) the one-level sitting closure, *sitting*: max|x| ≥ H.

**Theorem 108.0 (the g-corrected sitting criterion). ▸** *Let T = (x, y, z) be a vanishing triple, g = gcd(x, y, z), T′ = T/g, ρ′ = g·rad(x′)rad(y′)rad(z′), M′ = max|x′, y′, z′|. Then:*

*(i) q(T) > 1 ⟺ M′ > ρ′, and λ(T) < 1 ⟺ ρ′ < R — both level-free;*

*(ii) hence λ(T) < 1 ⟹ q(T) > 1 whenever M′ ≥ max(H/g, …) is forced; in particular for a sitting triple on a height-dominant tuple with g = 1: M′ = H and λ(T) < 1 combined with R < H (exceptionality) forces q(T) > 1 — Thm 83.1 ◂ recovered;*

*(iii) the implication can fail only through the g-correction: at g ≥ 2 the hit test reads H/g > ρ′(T) while λ(T) < 1 reads ρ′(T) < R, and H/g < H — a sub-1 branch with g ≥ 2 need not be a hit (the "g-block" locus).*

*Proof.* (i) q(T) > 1 ⟺ log M′ > log ρ′ ⟺ M′ > ρ′ by definition; λ(T) = log ρ′/log R < 1 ⟺ ρ′ < R since R > 1. (ii) Sitting: max|T| = H; at g = 1, M′ = H, so λ < 1 gives ρ′ < R < H = M′, i.e. q(T) > 1. (iii) At g ≥ 2, M′ = max|T|/g ≤ H/g with equality iff the dominant entry is in T; λ < 1 gives ρ′ < R but the hit test needs M′ > ρ′, and H/g ≤ H/2 < H — the transfer no longer reaches the height. ∎

*Machine.* On Ẽ₇ every sub-1 tower branch has **g = 1** (11/11, asserted in R4b) — the g-block locus is uninhabited at n = 7 scale; the three tower-form failures of Prop 102.3 ◂ at sitting level are *visibility* failures (collapse depth, Thm 108.2), not g-blocks.

**Proposition 108.1 (the power-role rotation). ▸** *Let v be a value appearing as an entry of a census tuple, v a perfect k-th power for more than one exponent (e.g. v = 2¹⁶ = 256² = 16⁴, or v = 43⁴ = 1849²). Re-slotting v across the roles p², q⁴, s² preserves rad(v), hence R, r = 3 + p² + q⁴ + s², q₇, PC and ND: all rotated presentations are census members with identical quality — one underlying Ẽ-member, several ordered representatives. The rotation is distinct from an additive coincidence (two decompositions of the same r with different entry values); it is constrained by (a) role exponents — a value that is a square but not a fourth power (7⁶ = 343²) cannot occupy the q⁴ slot — and (b) the parity patterns of the scan (s odd in all patterns; p, q parity selecting A/B/C).* *Proof.* rad(p²) = rad(p), rad(q⁴) = rad(q), rad(s²) = rad(s): the radical of a prime-power entry depends only on its prime support, which re-slotting does not touch; r is role-invariant; PC/ND are properties of the entry integers, not of their role labels. ∎

*Machine instance (R1).* r = 3 601 989 = 3¹⁰·61 with entries {2¹⁶, 43⁴, 7⁶}: 3 of the 4 role assignments are inhabited ordered members —

| presentation | (p², q⁴, s²) | pattern |
|---|---|---|
| (256², 43⁴, 343²) | (2¹⁶, 43⁴, 7⁶) | B (p even) |
| (343², 16⁴, 1849²) | (7⁶, 2¹⁶, 43⁴) | C (q even) |
| (1849², 16⁴, 343²) | (43⁴, 2¹⁶, 7⁶) | C (q even) |

*the fourth, (7⁶, 43⁴, 2¹⁶), has s = 256 even and is represented, by the power-swap symmetry (Prop 100.3 ◂), through its pattern-C re-slotting (q⁴ = 2¹⁶) — the underlying member is counted with q₇ = 1.3004 in all inhabited presentations. Contrast the additive coincidence at r = 512 001 (Prop 109.1): two decompositions with different entry values {638², 5⁴, 323²} vs {454², 19⁴, 419²} — same height, different supports, no rotation.*

**Lemma 108.2 (collapse delivery). ▸** *Let a = (1, 1, 1, 4096, 1185921, 5041, −1195061) (the merge-rescued tuple; 1185921 = 33⁴, 5041 = 71², 1195061 = 7²·29³, H = 1 195 061, R = rad(**a**) = 2·33·71·203 = 951 258). Then:*

*(i) the collapse reading T\* = (3, 1195058, −1195061), i.e. 3 + 2·773² = 7²·29³ (1195058 = 2·773², 773 prime, 1185921 + 4096 + 5041 + 3 = 1195061), is a PC triple with g = 1, ρ′(T\*) = 3·2·773·7·29 = 941 514 < R, max|T\*| = H > ρ′ — a genuine sub-radical abc hit with q(T\*) = log 1195061/log 941514 = 1.0173;*

*(ii) T\* is NOT a sitting triple of a: 3 ∉ V₁(a). Indeed 3 is a three-entry sum (1 + 1 + 1), no entry equals ±3, and no pairwise sum of entries equals ±3 (the small sums are 1 + 1 = 2, 1 + 4096, 1 + 5041, 4096 + 5041 = 9137, …, and the pairs against −H give −1195060, −1190965, −1190020, −9140); moreover the merge route {1, 1} → 2 that would start building 3 is PC-blocked at level 7 — the rest (2, 1, 4096, 1185921, 5041, −1195061) has gcd(2, 4096) = 2;*

*(iii) T\* IS a full triple of the one-level PC merge w = (9137, 1, 1, 1185921, −1195061) (merge {4096, 5041} → 9137, itself PC): the inner merge {1185921, 9137} → 1195058 has PC rest (1195058, 1, 1, −1195061), whose pairwise value 1195058 + (−1195061) = −3 delivers ±3 into the closure; with 1195058 and −1195061 entries of that rest, the vanishing triple (3, 1195058, −1195061) with max ≥ H enters full_triples(w).*

*Proof. (i) Coprimality: gcd(3, 1195058) = 1 (digit sum 29), gcd(3, 1195061) = 1 (digit sum 23), gcd(1195058, 1195061) = gcd(1195058, 3) = 1; rad(1195058) = 2·773 (773² = 597 529), rad(1195061) = 7·29; ρ′ = 3·1546·203 = 941 514; ρ′ < R = 951 258 (sub-radical) and H = 1 195 061 > 941 514 (Thm 108.0(i) ⟹ q > 1). (ii) Enumeration of V₁(a) as stated — entries ±a_i and pairwise sums ±(a_i + a_j); the merge PC-block is gcd(2, 4096) = 2 (machine-asserted). (iii) PC of w and of the inner rest, the value −3, and membership of T\* in full_triples(w) are machine-asserted (R4b). ∎*

**Theorem 108.2 (sub-1 tower realization on Ẽ₇). ▸** *Every tuple a ∈ Ẽ₇ with Λ⁷(a) < 1 attains its tower minimum at a triple T with g(T) = 1, λ(T) = Λ⁷(a) < 1, and max|T| = H > ρ′(T) — a genuine sub-radical abc hit:*

*(i) on the 8 non-DEEP sub-1 tuples, T is SITTING — the mirror triple (−H, 1, H − 1) (Thm 104.1(i) ◂ form), with q(T) = 1.2263, 1.2353, 1.0804, 1.2117 (×3), 1.0191 (×2);*

*(ii) on the 3 DEEP merge-rescued tuples (the rotations of the tuple of Lemma 108.2: Λ_d = 1.2522 > 1 > Λ⁷ = 0.999252), T is the COLLAPSE triple T\* = (3, 1195058, −1195061) of Lemma 108.2, identical for all three rotations, q(T\*) = 1.0173;*

*(iii) consequently the tower form of Prop 102.3 ◂ ("Λ⁷ < 1 ⟹ sitting hit"), false as stated at sitting level on the 3 merge-rescued tuples, is repaired at collapse depth: **Λ⁷ < 1 ⟹ a genuine g = 1 abc hit in the merge closure**, realized 11/11 on Ẽ₇ — the tower never certifies a sub-1 value without a witnessing hit.*

*Proof (machine, R4b). tel_track descends the tower's PC-merge tree, at each level taking the best λ over full_triples (relative to the original R, legitimate by the telescoping Prop 96.1 ◂: nested branch values telescope to log ρ′/log R) and at the 4-level the 3-tuple merges; it returns the attaining triple and merge depth. For all 11 sub-1 tuples: |tel_track − tower7| < 10⁻⁹ (asserted); g = 1, H > ρ′ (asserted); non-DEEP ⟹ sitting with |T| sorted = {1, H − 1, H} (asserted); DEEP ⟹ not sitting and |T| sorted = {3, 1195058, 1195061} (asserted). Lemma 108.2 supplies the mechanism. ∎*

---

## §109. The censuses at 10× and 3×: off-family r ≤ 10⁷, family r ≤ 3·10⁷, k = 2 at r² ≤ 10¹⁰ ▸

**Proposition 109.1 (the off-family mirror census at r ≤ 10⁷). ▸** *On the off-family (1, 1, 1, p², q⁴, s², −r) at r ≤ 10⁷ — all 52 101 019 PC+ND ordered members (2 817 661 at r ≤ 10⁶, Part XXI ◂ reproduced exactly):*

*(i) the integer dichotomy q₇ > 1 ⟺ R < r is exact on every member, with float cross-check on all exceptionals and hits plus every 97th non-exceptional member (537 122 sampled): **0 mismatches**;*

*(ii) there are **492 mirror hits on 483 members**: by type t = 1: 412, t = p²: 10, t = q⁴: 69, t = s²: 1 (at r ≤ 10⁶: 145/1/35/0 — Part XXI ◂ exact); by (pattern, type): A/1: 16, A/p²: 1, A/s²: 1, B/1: 350, B/p²: 9, B/q⁴: 49, C/1: 46, C/q⁴: 20 — **pattern A is now inhabited** (18 hits; 0 at r ≤ 10⁶);*

*(iii) the pattern-aware power-swap symmetry remains exact (A: p²-hits 1 = s²-hits 1; C: 0 = 0);*

*(iv) grades on the 130 exceptional members (98 swap orbits; at r ≤ 10⁶: 39/29 ◂ exact): **SUB 487, BOUND 0, SUPER 5** (the 5 super-radical mirror hits sit on 4 of the 130 members — the gap tuples of §110);*

*(v) **records:** the overall n = 7 record is q₇ = 1.3004 at 3 + 256² + 43⁴ + 343² = 3 601 989 = 3¹⁰·61 (R = 110 166; the power-role rotation of Prop 108.1 — 3 ordered members), and the mirror-hit record is q(T) = 1.4433 (1-type, SUB, ρ = 9 030) at 3 + 638² + 5⁴ + 323² = 512 001 = 3⁵·7²·43 (R = 930 424 110) — **a hit on a non-exceptional member** — shared by the additive-coincidence member 3 + 454² + 19⁴ + 419² = 512 001 (R = 3 263 707 482, same mirror triple (−512001, 1, 512000), ρ = rad(512001)·rad(512000) = 903·2·5 = 9 030).*

*Proof (machine, R1). SPF sieve to 3·10⁷ + 2; DP radical table to 10⁷ + 2; per-member integer tests (the integer-exact dichotomy of §108 conventions) with the sampled float cross-check; hits by t ∈ {1, p², q⁴, s²} with ρ = rad(r)rad(t)rad(r − t) and both sides of Cor 104.2 ◂ computed independently; every count pinned by an assert (including the swap-orbit key regression (8, 19773, (7, 125)) of multiplicity 2). ∎*

*Top mirror hits (ordered):*

| q(T) | type | ρ | grade | member |
|---|---|---|---|---|
| **1.4433** | t = 1 | 9 030 | SUB | 3 + 638² + 5⁴ + 323² = 512 001 = 3⁵·7²·43 (R = 930 424 110) |
| 1.4433 | t = 1 | 9 030 | SUB | 3 + 454² + 19⁴ + 419² = 512 001 (R = 3 263 707 482) — additive coincidence |
| 1.3607 | t = q⁴ | 330 | SUB | 3 + 26² + 5⁴ + 37² = 2 673 (R = 158 730) |
| 1.3607 | t = q⁴ | 330 | SUB | 3 + 14² + 5⁴ + 43² = 2 673 (R = 99 330) — power-swap twin |
| 1.3235 | t = 1 | 4 026 | SUB | 3 + 142² + 7⁴ + 191² = 59 049 = 3¹⁰ (R = 569 562) |
| 1.2837 | t = q⁴ | 247 470 | SUB | 3 + 2794² + 5⁴ + 763² = 8 389 233 (R = 263 780 995 170) |

**Theorem 109.2 (family mirror-silence persists at r ≤ 3·10⁷). ▸** *On the k = 1 family (1, 1, 1, 1, p², q⁴, −r) at r ≤ 3·10⁷ — all 47 632 PC+ND members (20 653 at r ≤ 10⁷ and 3 492 at r ≤ 10⁶, Part XX ◂ exact) — there are **0 mirror abc hits** (sub-radical 0, boundary 0, super-radical 0): each reading of Prop 104.3 ◂ fails on every member, g = 1 on all mirror triples (0 failures), and the dichotomy is float/integer consistent throughout. The 20 exceptional family members (12 at r ≤ 10⁷ ◂) carry no sitting hit at all; the family record rises to q₇ = 1.1682 at 4 + 4489² + 26⁴ = 20 608 101 = 3¹⁰·349 (R = 1 823 874 in the Prop 99.1 ◂ convention; note 4489 = 67²).* *Proof (machine, R2). All three mirror readings per member, g checked, ρ computed on the SPF sieve, grades evaluated; 0 hits asserted; the count regressions and the 10⁷-record regression 1.0979 pinned. ∎*

**Proposition 109.3 (the k = 2 stratum at r² ≤ 10¹⁰). ▸** *On the k = 2 family (1, 1, 1, 1, p², q⁴, −r²) with 4 + p² + q⁴ = r², r ≤ 10⁵ (r² ≤ 10¹⁰): there are 133 PC+ND members (Part XX ◂ reproduced), with exactly 3 exceptional (q₇ > 1):*

*the record (2, 1, 3), q₇ = 1.2263 ◂; **NEW** (14282, 13, 14283): 4 + 14282² + 13⁴ = 14283² (14282 = 2·37·193, 14283 = 3³·23²), q₇ = 1.1691; **NEW** (1922, 43, 2667): 4 + 1922² + 43⁴ = 2667² (1922 = 2·31²), q₇ = 1.0000 (margin 2.7·10⁻⁵ — barely exceptional).* *Proof (machine, R3). Enumeration with isqrt verification of the square identity, PC filters, Part XX regression asserts on the three known members. ∎*

---

## §110. The extended exceptional set Ẽ₇: grade audit, four gap tuples, the deep window at scale ▸

**Proposition 110.1 (the Ẽ₇ grade audit). ▸** *Let Ẽ₇ = E₇ ∪ {the 2 new k = 2-style…} — precisely: Ẽ₇ = {family exceptionals at r ≤ 3·10⁷ (20)} ∪ {k = 2 exceptionals at r² ≤ 10¹⁰ (3)} ∪ {off-family exceptionals at r ≤ 10⁷ (130)}, |Ẽ₇| = 153. Every tuple is PC+ND (asserted), the tower telescopes 153/153 to < 10⁻⁹ (Prop 96.1 ◂), and the complete audit is:*

| quantity | value |
|---|---|
| DEEP (Λ_d > (q₇+1)/2) | **145** |
| Λ⁷ < 1 | **11** (= 8 non-DEEP + 3 DEEP merge-rescued; Thm 108.2) |
| non-DEEP ⊆ {Λ⁷ < 1} | **8/8** (the proved direction, intact) |
| DEEP with Λ⁷ < 1 (merge-rescued) | **3** (rotations of the Lemma 108.2 tuple) |
| hit-carrying tuples | **12** |
| ordered sitting hits | **78 = SUB 42 + BOUND 6 + SUPER 30** |
| BOUND locus | the k = 2 record tuple (ρ = R = 6, Prop 106.3 ◂ pattern) |
| SUPER locus | exactly the **4 gap tuples** (30 hits); SUPER on non-DEEP: **0** |
| non-A hits / A-certified non-mirror | **0 / 0** (Thm 104.1 ◂ and Conj 102.5(ii) ◂ vindicated at scale) |

*The 4 gap tuples (hits with Λ⁷ ≥ 1), with best hits:*

| tuple | q₇ | Λ⁷ | best hit | ρ | q(T) | grade, mirror t |
|---|---|---|---|---|---|---|
| (1, 1, 1, 114244, 390625, 26569, −531441) **G1** | 1.1920 | 1.1033 | (1, 531440, −531441) | 199 290 | 1.0804 | SUPER, t = 1 |
| (1, 1, 1, 4, 390625, 841, −391473) **G2** | 1.0771 | 1.0504 | (848, 390625, −391473) | 284 610 | 1.0254 | SUPER, t = 390625 |
| (1, 1, 1, 4194304, 2401, 7921, −4204629) **G3** | 1.1564 | 1.0909 | (10325, 4194304, −4204629) | 1 771 770 | 1.0601 | SUPER, t = 4194304 = 2²² |
| (1, 1, 1, 4, 2825761, 1957201, −4782969) **G4** | 1.2064 | 1.1839 | (1, 4782968, −4782969) | 3 587 226 | 1.0191 | SUPER, t = 1 |

*(G3: 4204629 = 3⁵·11²·13², R = 530 526, entries 2²², 7⁴, 89²; G4: 4782969 = 3¹⁴, R = 344 154, 4782968 = 2³·597871, entries 41⁴, 1399².)*

**Corollary 110.2 (deep window at scale; tower attainment on all gap tuples). ▸** *(i) Every super-radical sitting hit on every DEEP tuple of Ẽ₇ lies in the deep window ρ > √(HR): **30/30, 0 violations** (Cor 104.5 ◂ at 5× the Part XXI hit count). (ii) On all 4 gap tuples the tower minimum is attained AT the best mirror hit: **Λ⁷ = Λ⁺(T_hit) exact (< 10⁻⁹) on 4/4** (Cor 106.2 ◂ pattern: G1, G2 persist; G3, G4 join). (iii) The best per-tuple hit quality on Ẽ₇ remains q(T) = 1.2353 at (1, 1, 1, 4, 625, 5929, −6561) — the mirror record of Part XXI ◂, whose best hit is itself the sub-radical record triple (−6561, 1, 6560), Λ⁷ = Λ⁺ = 0.9186. (iv) The best super-radical mirror hit remains q(T) = 1.0804 (G1) — §107's open question ("can a super-radical mirror hit exceed the sub-radical record 1.2353?") is answered **negatively at this scale**: 1.0804 < 1.2353.* *Proof (machine, R4). Per-tuple pc_nd, tower7 vs tower7_tel, DEEP test, full sitting-hit extraction with g-filter, labels vs A₇ (|A₇| = 21), mirror certification rad(H)rad(t)rad(H−t) = ρ on every mirror hit (asserted), grades, deep-window test ρ² > HR on DEEP-carried SUPER hits, and the Λ⁷ = Λ⁺(T_hit) identity — all asserted. ∎*

---

## §111. Records, regressions, ledger (z), work program ▸

**Records (R5).** Ẽ₇ quality range q₇ ∈ [1.0000, **1.3004**]; overall record **1.3004** (off-family, Prop 108.1 rotation), family **1.1682** (Thm 109.2), k = 2 **1.2263** (Part XX ◂), off-family 1.3004. **Mirror records:** family **silent at r ≤ 3·10⁷** (0 hits); off-family **q(T) = 1.4433** (t = 1, SUB, at 512 001 — on a non-exceptional member, shared by an additive coincidence); best super-radical mirror hit 1.0804 (G1) < sub-radical record 1.2353. Best per-tuple hit quality on Ẽ₇: 1.2353.

**Regressions (R5), all exact.** Part XXI mirror record 1.2353 at 3 + 2² + 5⁴ + 77² = 6561; off-family 10⁶ record 1.2503 at 3 + 125² + 8⁴ + 7² = 19 773; n = 5 orphan towers Λ⁵(67³) = 1.2429, Λ⁵(859³) = 1.3364; n = 6: q₆ = 1.3339 / Λ⁶ = 1.4183 at the 5⁹ tuple and k = 1 record q₆ = 1.4305; Part XX/XXI census counts (20 653 / 3 492 / 2 817 661; 39/29 orbit regression; swap-orbit key (8, 19773, (7, 125)) multiplicity 2).

**Ledger entry (z). ▸** *The tower form of Prop 102.3 ◂ ("Λ⁷ < 1 ⟹ a sitting hit") is false as stated at n = 7 scale: the 3 merge-rescued DEEP tuples (rotations of (1, 1, 1, 4096, 1185921, 5041, −1195061), 1195061 = 7²·29³, Λ_d = 1.2522 > 1 > Λ⁷ = 0.999252) carry **no sitting hit** — the first counterexamples to the proved direction beyond its E₇ base (6/6 there).* Scope repair (Thm 108.2): the failure is one of **visibility, not validity** — each sub-1 branch is attained at a genuine g = 1 abc hit one merge level down, the full-collapse reading **3 + 2·773² = 7²·29³** (q(T) = 1.0173, sub-radical, ρ′ = 941 514 < R = 951 258), invisible to the one-level sitting scan because the collapse value 3 = 1 + 1 + 1 is a three-entry sum (absent from V₁, with the {1, 1} → 2 merge PC-blocked at level 7 by gcd(2, 4096) = 2) and is delivered only through the PC chain {4096, 5041} → 9137, {1185921, 9137} → 1195058 with pairwise 1195058 − 1195061 = −3 (Lemma 108.2). Repaired statement: **Λ⁷ < 1 ⟹ a genuine g = 1 abc hit at merge depth ≤ 4**, realized 11/11 on Ẽ₇ (8 sitting + 3 collapse); the Depth Dichotomy's direction non-DEEP ⊆ {Λ⁷ < 1} stands (8/8 here + 6/6 on E₇ ◂ + 30/30 at n = 6 ◂) while its converse fails for the first time (3 counterexamples) — every failure carrying a witnessing collapse hit. The g-block locus of Thm 108.0(iii) is uninhabited (all sub-1 branches g = 1).

**New theorems.** **Thm 108.0 (the g-corrected sitting criterion; the g-block locus)**; **Prop 108.1 (the power-role rotation, with the q₇ = 1.3004 machine instance)**; **Lemma 108.2 (collapse delivery: the PC-blocked sitting closure and the one-level delivery route)**; **Thm 108.2 (sub-1 tower realization on Ẽ₇: 8 sitting + 3 collapse, 11/11 genuine hits)**; **Prop 109.1 (off-family mirror census at r ≤ 10⁷: 492 hits, pattern A inhabited, records 1.3004 / 1.4433)**; **Thm 109.2 (family mirror-silence at r ≤ 3·10⁷)**; **Prop 109.3 (k = 2 at r² ≤ 10¹⁰: two new exceptional identities)**; **Prop 110.1 (the Ẽ₇ grade audit: 78 ordered hits, 4 gap tuples)**; **Cor 110.2 (deep window 30/30; Λ⁷ = Λ⁺(T_hit) on 4/4)**.

**Work program (updated).**

- ✔ **WP-27 refinements closed at this scale:** the 10× off-family mirror scale-up with pattern A inhabited (Prop 109.1), family silence at 3× (Thm 109.2), k = 2 at 10× (Prop 109.3), the Ẽ₇ audit with 4 gap tuples and the deep window at scale (Prop 110.1, Cor 110.2), and the collapse realization of all sub-1 tower branches (Thm 108.2, ledger (z)).
- ✦ **Next fronts:** family silence beyond 3·10⁷; off-family beyond 10⁷ (does pattern A stay inhabited? does the mirror record 1.4433 survive?); k = 2 beyond 10¹⁰; **the g-block classification** (when does a sub-1 branch with g ≥ 2 occur — Thm 108.0(iii)'s locus is so far empty); the collapse-depth census (are there sub-1 branches deeper than one merge level?); whether a super-radical mirror hit can exceed 1.2353 (open beyond 10⁷).
- ✦ **WP-26 (unchanged):** Lean 4 queue: Thm 94.1, Cor 95.2, Prop 96.1, Thm 96.2, Prop 99.1/100.2, Thm 102.4, Cor 104.2, Thm 104.4(ii), plus this part's level-free identities — Thm 108.0(i) and Prop 108.1 (both radical-bookkeeping after PC).
- ✦ **WP-21/WP-22 (re-scoped — ledgers (x), (y), (z)):** proved direction now reads "Λ⁷ < 1 ⟹ genuine g = 1 hit at depth ≤ 4" (Thm 108.2, 11/11); transfer direction level-free per triple (Thm 104.4(ii) ◂); unscoped equivalences remain n = 5/6 phenomena.
- ✦ **WP-18, WP-17, WP-10/WP-14, WP-12** (unchanged, as in Part XXI §107).

**Machine verification.** All claims are checked by `verifiers/verify_part22.py` — self-tests (rad_s vs rad_big on 60 values in (10⁸, 10⁹); rad_s vs small-sieve rad on 60 values in (10⁶, 2·10⁶), seed 21); R1: the off-family census at r ≤ 10⁷ (52 101 019 members with the integer dichotomy and 537 122-point float cross-check, 0 mismatches; 492 mirror hits by type and (pattern, type); swap symmetry exact; 130 exceptionals in 98 orbits with the 39/29 and (8, 19773, (7, 125)) regressions; grade counts SUB 487 / BOUND 0 / SUPER 5; records 1.3004 and 1.4433 with top-hit tables); R2: the family census at r ≤ 3·10⁷ (47 632 members, count regressions 20 653 / 3 492, g = 1 on all mirror triples, **0 hits**, 20 exceptionals, record regression 1.0979 and new record 1.1682); R3: the k = 2 stratum at r² ≤ 10¹⁰ (133 members, Part XX regressions, the 3 exceptionals with the two new identities); R4: the Ẽ₇ audit (153 tuples, PC+ND, telescoping < 10⁻⁹, DEEP 145, Λ⁷ < 1 on 11 with the non-DEEP containment 8/8, 78 ordered hits graded 42/6/30 on 12 tuples, 0 non-A and 0 A-certified non-mirror, deep window 30/30, 4 gap tuples with Λ⁷ = Λ⁺(T_hit) 4/4 and explicit best hits, best per-tuple quality 1.2353); R4b: the sub-1 tower realization (tel_track over the PC-merge tree with the original-R telescoped λ; per-tuple attainment triples with g = 1 and H > ρ′ asserted; sitting (−H, 1, H−1) form asserted on the 8 non-DEEP; collapse triple {3, 1195058, 1195061} asserted on the 3 merge-rescued; the Lemma 108.2 mechanism asserted — 3 ∉ V₁, the gcd(2, 4096) PC-block, the PC chain {4096, 5041} → 9137 → {1185921, 9137} with pairwise −3); R5: record table and all regressions. Runtime ≈ 2.2 min (SPF sieve to 3·10⁷ + 2 dominates the setup; R1 dominates the census); log `logs/v22_run.log`.
