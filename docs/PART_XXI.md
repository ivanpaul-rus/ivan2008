# PART XXI — The A-Type Mirror Stratum (WP-27): Mirror-Hit Classification, the Level-Free Mirror Dichotomy, the Shift-Radical Readings, the Gap Window, Family Mirror-Silence, the Off-Family Mirror Census, and the Full Hit-Grade Audit of the 52 Exceptionals (§§104–107)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XX. WP-27 (Part XX §103) is executed in full on four simultaneous fronts. **(1) Classification:** on height-dominant PC+ND census tuples the A-type sitting triples are **exactly the mirror triples** T_j = (−H, t_j, H − t_j) over the non-dominant entries (Thm 104.1), the mirror dichotomy q(T_j) > 1 ⟺ ρ(T_j) < H is **level-free** (Cor 104.2), and it unfolds into **shift-radical readings** — the n = 7 analogue of Cor 84.2 ◂ (Prop 104.3). **(2) The gap window:** the failure locus of the hit–transfer converse is **exactly the super-radical window** R ≤ ρ′ < H (Thm 104.4): a mirror hit forces Λ⁺ < 1 iff it is sub-radical; on DEEP exceptionals every mirror hit is **deep-window** super-radical, ρ′ > √(HR) (Cor 104.5) — and grade is a property of the *pair* (ρ, R), exhibited by two tuples sharing the identical hit values at H = 531441. **(3) Censuses:** the k = 1 family (1, 1, 1, 1, p², q⁴, −r) is **mirror-silent** — 0 mirror hits on all 61 959 mirror triples at r ≤ 10⁷ (Thm 105.1); the off-family (1, 1, 1, p², q⁴, s², −r) at r ≤ 10⁶ carries **181 mirror hits** (t = 1: 145, t = p²: 1, t = q⁴: 35, t = s²: 0), all in parity patterns B and C, none in pattern A, with the pattern-aware power-swap symmetry exact (Prop 105.2). **(4) The E₇ grade audit:** every sitting hit on all 52 exceptionals is graded — **18 strictly super-radical hits (ρ′ > R) on exactly the 2 gap tuples, 6 boundary hits (ρ′ = R) on the k = 2 record tuple, all remaining hits sub-radical**; on both gap tuples the tower minimum is attained *at* the mirror hit, Λ⁷ = Λ_d = Λ⁺(T_hit) exactly (< 10⁻⁹); **0 non-A hits** on E₇ (Conj 102.5(ii) ◂ vacuous there) — and **ledger (y)**: WP-22 ("every sitting hit on an exceptional tuple is sub-radical", exact 118/118 at n = 5/6 ◂) is **false at n = 7**, re-scoped to the window criterion of Thm 104.4.

---

## §104. The mirror stratum: classification, level-free dichotomy, shift-radical readings, the gap window ▸

**Setting.** Census tuples of Part XX ◂: **a** = (1, 1, 1, 1, p², q⁴, −r) (family) or (1, 1, 1, p², q⁴, s², −r) (off-family), PC+ND by Lemma 99.0 ◂, **height-dominant** with dominant entry −H, H = r, all other entries positive. R = rad(**a**) = rad(p)rad(q)(rad(s))·rad(r) (PC, Prop 99.1/100.2 ◂); **a** is *exceptional* iff q₇ > 1 iff R < H. For a vanishing triple T = (x, y, z) with g = gcd(x, y, z) and T′ = T/g: ρ′(T) = g·rad(x′)rad(y′)rad(z′), q(T) = log max|x′, y′, z′|/log ρ′(T), λ(T) = Λ⁺(T) = log ρ′(T)/log R (Part XVII §83 ◂); grades: *sub-radical* ρ′ < R (Λ⁺ < 1), *boundary* ρ′ = R (Λ⁺ = 1), *super-radical* ρ′ > R (Λ⁺ > 1; Part XVII's super-radical range R ≤ ρ′ < H splits into boundary + strictly super-radical). Λ_d = min_T Λ⁺(T) over the direct label inventory L₇(**a**); Λ⁷ the full tower (Thm 95.4 ◂), Λ⁷ ≤ Λ_d. V = V(**a**) ∪ V(merges) as in Part XX §102 ◂; *sitting*: max|x| ≥ H.

**Lemma 104.0 (sub-dominance and the sitting guard). ▸** *For every census tuple of this Part: (i) all non-dominant entries are positive; (ii) the sum of any two non-dominant entries is < H; (iii) the only values of V with absolute value ≥ H are ±H; hence every sitting triple contains H or −H.* *Proof.* (i) Entries are units and positive prime powers, except the single dominant entry −H. (ii) The two largest non-dominant entries are p² and q⁴ (resp. p², q⁴ with s² smaller or equal in the off-family comparisons that matter), and p² + q⁴ = H − 4 < H resp. p² + q⁴ = H − 3 − s² < H. (iii) V's values are entries ±a_i and pair sums a_i + a_j. Non-dominant pairs: positive, < H by (ii). Pairs involving −H: −H + t with 0 < t < H, lying in (−H, 0). So |a_i + a_j| < H unless the pair is (−H, ·) with value in (−H, 0) — all strictly below H in absolute value except the entries ±H themselves. A sitting triple (x, y, z) ∈ V³, x + y + z = 0, max|x| ≥ H, must therefore contain ±H. ∎

**Theorem 104.1 (A-type mirror classification). ▸** *Let **a** be a height-dominant PC+ND census tuple, and T ∈ V³ a sitting triple. Then, up to overall sign, T = (−H, u, H − u) with 0 < u < H a positive value of V; moreover:*

*(i) if u is a non-dominant entry t_j, then T = (−H, t_j, H − t_j) carries the A-type label {e_r, e_j, e_r + e_j} ∈ A₇ — the **mirror triples**;*

*(ii) if u = t_i + t_j is a sum of two distinct non-dominant entries, then H − u = t_k + … (the sum of the complementary non-dominant entries), the consistent label of T is, up to sign, {e_r, e_i + e_j, 𝟙 − e_r − e_i − e_j}, and **no consistent assignment of T is A-type**;*

*consequently the A-type sitting triples on V(**a**) are exactly the mirror triples T_j, j ranging over the non-dominant entries (and their negations −T_j).* *Proof.* By Lemma 104.0, T contains ±H; replace T by −T if needed (V is sign-symmetric, vanishing and all qualities are sign-invariant) so that −H ∈ T, and write T = (−H, u, w), u + w = H. Neither u nor w equals ±H (u = −H forces w = 2H ∉ V; u = H forces w = 0 ∉ V, 0 being neither an entry, a negation, nor a pair sum of a tuple whose entries are positive except one). Also u, w > 0: if u < 0 then w = H − u > H contradicts |w| < H from Lemma 104.0(iii) (w ≠ ±H shown above). So 0 < u, w < H, and by Lemma 104.0(iii) every positive value < H is a non-dominant entry or a sum of two non-dominant entries — the dichotomy of (i)/(ii).

(i) u = t_j: H − t_j = −(−H) − t_j is the signed entry-sum with coefficient vector 𝟙 − e_r − e_j (all non-dominant entries except t_j, summed, negated: the value H − t_j equals the sum of the remaining non-dominant entries, and as a *negated pair-sum value* −(t_j + (−H)) it carries the canon label ±(e_j + e_r); the coefficient-map procedure of Part XIX §94 ◂ certifies the label set containing {e_r, e_j, e_r + e_j} up to canon identification max(c, −c) — exactly the converse direction of Lemma 102.1 ◂ applied to the mirror form with t_i = t_j = −H's partner). So T is A-type.

(ii) u = t_i + t_j: the third value H − u = H − t_i − t_j is the sum of the complementary non-dominant entries (total sum of **a** is 0), with consistent coefficient vector 𝟙 − e_r − e_i − e_j (up to overall sign). The three label vectors are e_r, e_i + e_j, 𝟙 − e_r − e_i − e_j, summing to 𝟙 — a 3-partition of 𝟙, not an A-configuration {e_p, e_q, e_p + e_q}: an A-assignment would need one label to be the sum of the other two; but e_r + (e_i + e_j) = e_r + e_i + e_j ≠ 𝟙 − e_r − e_i − e_j (they differ in every non-dominant coordinate, n = 7 ≥ 4 non-dominant entries), (e_i + e_j) + (𝟙 − e_r − e_i − e_j) = 𝟙 − e_r ≠ e_r (𝟙 − e_r has six 1's, e_r one), and e_r + (𝟙 − e_r − e_i − e_j) = 𝟙 − e_i − e_j ≠ e_i + e_j (four 1's vs two). Since the label set of T is the set of *consistent* assignments (Part XI/XVIII ◂) and every consistent assignment has these three vectors up to order and sign, T is non-A. ∎

*Machine.* All 54 ordered sitting hits on E₇ are of mirror form (i) — the audit of §106 certifies 54/54 A-type, **0 hits of type (ii)** and 0 hits of any other label type.

**Corollary 104.2 (level-free mirror dichotomy). ▸** *For every mirror triple T_j = (−H, t_j, H − t_j) of a census tuple: g = gcd(H, t_j, H − t_j) = gcd(H, t_j) = 1, hence ρ′(T_j) = ρ(T_j) = rad(H)·rad(t_j)·rad(H − t_j) and*

> **q(T_j) > 1 ⟺ ρ(T_j) < H ⟺ rad(t_j)·rad(H − t_j) < H/rad(H).**

*No transfer constant, merge, or tower input is used — the criterion is a formal identity at level 7, hence level-free.* *Proof.* H − t_j ≡ −t_j (mod any common divisor with H), so the triple gcd equals gcd(H, t_j) = gcd(r, t_j) = 1: t_j = 1 is coprime to everything; t_j = p², q⁴, s² are coprime to r by the census filters (p, r), (q, r), (s, r) (Lemma 99.0 ◂). With g = 1 the g-correction is void, ρ′ = rad(H)rad(t_j)rad(H − t_j); max|x′, y′, z′| = H (the dominant entry sits in T_j); q(T_j) > 1 ⟺ log H > log ρ ⟺ H > ρ. ∎

**Proposition 104.3 (shift-radical readings). ▸** *Unfolding Cor 104.2 over the mirror types of the two census families gives the n = 7 analogue of Cor 84.2 ◂ (WP-18 instantiated at n = 7): a family tuple (1, 1, 1, 1, p², q⁴, −r) carries a mirror abc hit iff one of*

> **T₁:** rad(r − 1) < r/rad(r);  **T_{p²}:** rad(p)·rad(r − p²) < r/rad(r);  **T_{q⁴}:** rad(q)·rad(r − q⁴) < r/rad(r);

*an off-family tuple (1, 1, 1, p², q⁴, s², −r) iff one of T₁, T_{p²}, T_{q⁴}, or*

> **T_{s²}:** rad(s)·rad(r − s²) < r/rad(r)

*holds. (rad(p²) = rad(p), rad(q⁴) = rad(q), rad(s²) = rad(s).)* *Proof.* Substitute t_j ∈ {1, p², q⁴ (, s²)} in Cor 104.2 with H = r; rad(t_j) reads off the prime-power structure. ∎

**Theorem 104.4 (the gap window). ▸** *Let **a** be an exceptional census tuple (q₇ > 1, i.e. R < H). For mirror triples:*

*(i) [hit ⟺ ρ < H, level-free] T_j is a sitting abc hit ⟺ ρ(T_j) < H (Cor 104.2);*

*(ii) [transfer ⟺ sub-radicality] Λ⁺(T_j) = log ρ(T_j)/log R, hence Λ⁺(T_j) < 1 ⟺ ρ(T_j) < R; in particular every sub-radical mirror hit forces Λ_d ≤ Λ⁺(T_j) < 1 and therefore Λ⁷ < 1;*

*(iii) [the window] the hit–transfer converse "hit ⟹ Λ⁷ < 1" holds on **a** iff every hit of **a** is sub-radical; the locus of possible failure is exactly the window R ≤ ρ′ < H — the super-radical stratum — and a hit inside it (boundary or strictly super-radical) is tower-independent: its existence is visible to the sitting census (ρ vs H) and invisible to the transfer calculus (ρ vs R).*

*Proof.* (i) is Cor 104.2. (ii) ρ′ = ρ at g = 1 (Cor 104.2), and Λ⁺(T) = log ρ′(T)/log R is the definition of the triple transfer constant (Part XVII §83 ◂); Λ⁺ < 1 ⟺ log ρ < log R (R > 1) ⟺ ρ < R; Λ_d ≤ Λ⁺(T_j) since T_j ∈ L₇(**a**) (mirror triples carry the consistent A-label of Thm 104.1(i), hence are label-inventory triples); Λ⁷ ≤ Λ_d by definition of the tower (the direct branch is one branch). (iii) If every hit is sub-radical, any hit T satisfies Λ⁺(T) < 1 so Λ_d < 1 and Λ⁷ < 1. Conversely if some hit lies in the window, (ii) gives Λ⁺(T) ≥ 1 for it; the converse can then only fail — and does fail exactly when the *tower* also stays ≥ 1, which the audit of §106 shows happens on both gap tuples with the tower minimum attained at the window hit itself. The window description R ≤ ρ′ < H is precisely the super-radical range of Part XVII §83 ◂ (boundary included). ∎

**Corollary 104.5 (the deep window; grade is a pair property). ▸** *Let **a** be DEEP (Λ_d > (q₇ + 1)/2, Part XX §101 ◂) and exceptional. Then every mirror hit of **a** satisfies*

> **ρ(T) > √(H·R)** — the **deep window** (√(HR), H);

*in particular, since (q₇ + 1)/2 > 1 for exceptional **a**, every mirror hit on a DEEP exceptional tuple is super-radical (Λ⁺ > 1). Moreover the grade SUB/BOUND/SUPER of a mirror hit is a property of the pair (ρ, R) alone — the same triple values can grade differently on different tuples.* *Proof.* DEEP: every T ∈ L₇(**a**) has Λ⁺(T) > (q₇ + 1)/2 = (log H/log R + 1)/2. For a mirror hit, Λ⁺(T) = log ρ/log R > (log H + log R)/(2 log R) ⟺ 2 log ρ > log H + log R ⟺ ρ² > HR. Since q₇ > 1, (q₇ + 1)/2 > 1, so Λ⁺ > 1 and ρ > R: the hit is super-radical, inside the deep window (and < H, being a hit). The pair statement is immediate from the definitions grade(ρ, R) = sign(log ρ/log R − 1) and the H-independence of Λ⁺; the machine instance below (§106) exhibits it with identical triple values at identical H. ∎

*Machine instances (R3).* **G1** (gap): ρ = 199 290, H = 531 441, R = 63 570 — deep window (√(531441·63570), 531441) ≈ (183 804, 531 441), ρ = 199 290 ∈ ✓; Λ⁺ = log 199290/log 63570 = 1.1033 > 1. **G2** (gap): ρ = 284 610, H = 391 473, R = 155 730 — deep window ≈ (246 909, 391 473), ρ ∈ ✓; Λ⁺ = 1.0504 > 1. **Pair property:** the identical values (−531441, 1, 531440), ρ = 199 290, at H = 531 441 grade **SUPER** on the gap tuple (R = 63 570) and **SUB** on (1, 1, 1, 14², 13⁴, 709², −531441) (R = 387 114), with Λ⁺ = 1.1033 vs Λ⁺ = log 199290/log 387114 = 0.9483 — and indeed the latter tuple has Λ⁷ = 0.9484 < 1 (tower-coupled), the former Λ⁷ = 1.1033 > 1 (tower-independent).

---

## §105. The mirror censuses: family silence, the off-family hit stratum, pattern-aware swap symmetry ▸

**Theorem 105.1 (family mirror-silence). ▸** *On the k = 1 family (1, 1, 1, 1, p², q⁴, −r) at r ≤ 10⁷ — all 20 653 PC+ND members (Part XX R1 ◂ reproduced exactly, 3 492 at r ≤ 10⁶) — there are **0 mirror abc hits on all 61 959 mirror triples** (3 per member: t = 1, p², q⁴): each of the three readings of Prop 104.3 fails on every member, the dichotomy of Cor 104.2 is exact on all 61 959 triples with **0 mismatches**, g = 1 on all 61 959 (PC, Cor 104.2), and the 12 members with q₇ > 1 (family record q₇ = 1.0979 at 4 + 2327² + 34⁴ = 6751269 = 3⁹·7³) carry **no sitting hit at all** (Part XX R3 ◂) — hence all 12 are DEEP with Λ⁷ ≥ 1.* *Proof (machine, R1).* Every member's three mirror triples are formed, g checked, ρ computed exactly (SPF sieve to 10⁷ + 2), both sides of the dichotomy evaluated independently: 0 hits (q(T_j) ≤ 1 on all 61 959, equivalently ρ(T_j) ≥ r — none even boundary), 0 dichotomy mismatches; combined with Part XX's sitting-hit audit (8 hit-carrying exceptionals, none in the family), the 12 exceptional family members are hit-free, so by Prop 102.3 ◂ (contrapositive: hit ⟸ Λ⁷ < 1) they satisfy Λ⁷ ≥ 1 and lie in the DEEP stratum. ∎

**Structural reading.** The family's exceptionality is *never* witnessed by a mirror hit: its q₇ > 1 members are tower-deep, and the identity vacuum (Cor 94.3 ◂) that makes mirror hits possible at n ≥ 7 is not exploited by the family at r ≤ 10⁷ — the cofactor conditions rad(r − 1), rad(p)rad(r − p²), rad(q)rad(r − q⁴) stay above the r/rad(r) threshold on all 20 653 members. Mirror hits at n = 7 are an **off-family phenomenon** (and a k = 2 boundary phenomenon, §106).

**Proposition 105.2 (the off-family mirror census; pattern-aware power-swap symmetry). ▸** *On the off-family (1, 1, 1, p², q⁴, s², −r) at r ≤ 10⁶ — all 2 817 661 PC+ND ordered members (Part XX R2 ◂ reproduced exactly), 11 270 644 mirror triples over t ∈ {1, p², q⁴, s²}:*

*(i) the dichotomy of Cor 104.2 is exact on all 11 270 644 triples, 0 mismatches;*

*(ii) there are **181 mirror abc hits**: by type t = 1: 145, t = p²: 1, t = q⁴: 35, t = s²: 0; by (parity pattern, type): B (p even): (119, 1, 25) for (1, p², q⁴), C (q even): (26, 0, 10), A (p, q both odd): (0, 0, 0) — every mirror hit lies in pattern B or C, none in pattern A;*

*(iii) the power-swap symmetry p ↔ s (Prop 100.3 ◂) is a census automorphism **within patterns A and C** and maps pattern B out of the census (s must remain odd); it preserves mirror-hit counts per matched type — machine-exact: A: 0 = 0 (p² vs s²), C: 0 = 0; pattern B's single p²-hit has its swap twin outside the census.*

*Within E₇ the off-family stratum contributes 8 mirror hits on 7 members (5 sub-radical + 3 strictly super-radical on 2 of the 39 q₇ > 1 members — the gap tuples). Top mirror hits (ordered):*

| q(T) | type | ρ | grade | member |
|---|---|---|---|---|
| **1.2353** | t = 1 | 1 230 | SUB | 3 + 2² + 5⁴ + 77² = 6561 = 3⁸ (R = 2 310) |
| 1.2117 | t = 1 | 17 430 | SUB | 3 + 256² + 13⁴ + 209² = 137781 = 3⁹·7 (R = 114 114) |
| 1.2117 | t = 1 | 17 430 | SUB | 3 + 209² + 16⁴ + 169² = 137781 (swap twin) |
| 1.2117 | t = 1 | 17 430 | SUB | 3 + 169² + 16⁴ + 209² = 137781 (swap twin) |
| **1.0804** | t = 1 | 199 290 | **SUPER** | 3 + 338² + 25⁴ + 163² = 531441 = 3¹² (**G1**, R = 63 570) |
| 1.0804 | t = 1 | 199 290 | SUB | 3 + 14² + 13⁴ + 709² = 531441 (R = 387 114) — the pair-property twin |

*Record instances.* Best mirror hit q(T) = 1.2353 at (−6561, 1, 6560): 6560 = 2⁵·5·41, ρ = 3·(2·5·41)·1 = 1 230, q(T) = log 6561/log 1230 = 1.23530 > 1; sub-radical (1 230 < 2 310), Λ⁺ = log 1230/log 2310 = 0.9186 < 1 — tower-coupled, and indeed Λ⁷ = 0.9186 = Λ⁺(T) exactly (§106). The G1 row and its twin instantiate Cor 104.5's pair property verbatim. ∎ *(Machine, R2: DP radical table radtab to 10⁶ + 2 on the SPF sieve; both sides of the dichotomy computed independently per triple.)*

**Remark (pattern A is mirror-silent at r ≤ 10⁶).** Pattern A (p, q both odd) is the pattern containing the k = 1 family's parity shape (p odd, q even is family-typed; the family itself is mirror-silent by Thm 105.1). The census shows the mirror stratum lives where one of p, q is even — consistent with the radical arithmetic: an even p makes p² carry the factor 4, and the readings rad(p)rad(r − p²) and rad(s)rad(r − s²) benefit from the resulting small radicals (t = s² hits are absent only because pattern-symmetric hits at s² count under the swapped presentation).

---

## §106. The E₇ hit-grade audit: 18 super-radical hits on the gap tuples, the k = 2 boundary tuple, 0 non-A hits ▸

**Proposition 106.1 (full grade audit of E₇). ▸** *Every sitting hit on every tuple of E₇ (the 52 exceptionals of Part XX §100 ◂: 12 family + 1 k = 2 + 39 off-family) is graded; the hit-carrying set is exactly {Λ⁷ < 1} ∪ {the two gap tuples} (8 = 6 + 2 tuples), and the complete grade table is:*

| tuple | q₇ | Λ⁷ | ordered hits | grades (ρ vs R) |
|---|---|---|---|---|
| (1, 1, 1, 1, 4, 1, −9) [k = 2 record] | 1.2263 | 1 − ε | 6 | **BOUND** (ρ = R = 6) |
| (1, 1, 1, 4, 625, 5929, −6561) | 1.1348 | 0.9186 | 6 | SUB |
| (1, 1, 1, 196, 28561, 502681, −531441) | 1.0246 | 0.9484 | 6 | SUB |
| (1, 1, 1, 65536, 28561, 43681, −137781) | 1.0162 | 0.8386 | 6 | SUB |
| (1, 1, 1, 28561, 65536, 43681, −137781) | 1.0162 | 0.8386 | 6 | SUB |
| (1, 1, 1, 43681, 65536, 28561, −137781) | 1.0162 | 0.8386 | 6 | SUB |
| (1, 1, 1, 4, 390625, 841, −391473) [**G2**] | 1.0771 | 1.0504 | 6 | **SUPER** |
| (1, 1, 1, 114244, 390625, 26569, −531441) [**G1**] | 1.1920 | 1.1033 | 12 | **SUPER** |

*In totals: **54 ordered sitting hits — 30 sub-radical, 6 boundary, 18 strictly super-radical**; the 18 strict hits lie on exactly the 2 gap tuples and the 6 boundary hits on exactly the k = 2 record tuple; all remaining hits are sub-radical.* *Proof (machine, R3).* The audit re-assembles E₇ (asserts 52 members, q₇ ∈ [1.0053, 1.2503]), runs the PC+ND audit, the tower (telescoping 52/52 < 10⁻⁹, Part XX ◂), the full sitting-hit extraction over V ∪ V(merges) with per-triple g, ρ, q(T), Λ⁺, grade, and A-type certification via the coefficient-map labels against A₇ (|A₇| = 21 asserted); every count above is pinned by an assert. ∎

**Corollary 106.2 (all hits A-type; the gap tuples attain their towers). ▸** *(i) All 54 ordered sitting hits on E₇ are A-type mirror-form (Thm 104.1(i)); **0 non-A hits and 0 A-certified non-mirror hits** — Conjecture 102.5(ii) ◂ is vacuous on E₇. (ii) On both gap tuples the tower minimum is attained **at** the mirror hit triple:*

> **G2:** Λ⁷ = Λ_d = Λ⁺(848, 390625, −391473) = log 284610/log 155730 = 1.050435;
> **G1:** Λ⁷ = Λ_d = Λ⁺(1, 531440, −531441) = log 199290/log 63570 = 1.103312;

*(both exact to < 10⁻⁹) — the identity vacuum's decoupling is sharp: not only are the gap hits tower-independent, they are where the tower *lives*.* *Proof (machine, R3).* Label certification: every best hit's label set intersects A₇ and the triple is of mirror form {t_i, t_j, −(t_i + t_j)} by direct identity (Part XX Thm 102.4 ◂ exhibits both); the sweep finds no other label type among hits (asserted). The tower identities: tower7's recursive value, its fully telescoped form (Prop 96.1 ◂), and Λ⁺(T_hit) = log ρ/log R agree to < 10⁻⁹ on both tuples (asserted). ∎

**Proposition 106.3 (the k = 2 boundary tuple: boundary hits under a sub-1 tower). ▸** *The k = 2 record tuple (1, 1, 1, 1, 4, 1, −9) (q₇ = 1.2263, R = rad(4)rad(1)rad(9) = 6, H = 9) carries 6 ordered sitting hits, all of the mirror form (−9, 1, 8) up to permutation and sign, all with ρ = rad(9)rad(1)rad(8) = 3·1·2 = 6 = **R exactly** — boundary grade, Λ⁺ = log 6/log 6 = 1 — while Λ⁷ < 1 (≈ 1 − ε): the tower beats the direct branch **via merges**, not via the direct triples.* *Proof (machine, R3).* The 6 hits are the ordered presentations of the single mirror triple t = 1 (Thm 104.1(i), the unit entries give t_j = 1 with pair value 2 — Lemma 102.1 ◂'s harmless equal-entry case); ρ = 6 = R on each; Λ⁷ is computed by tower7 and is < 1 (asserted), attained on a merge branch (D_M < 0 at the odd level, Cor 95.2 ◂ pattern). ∎

**Remark (the three grades all occur, each coupled to exactly one tower regime).** On E₇ the trichotomy of Thm 104.4(ii) is fully realized: sub-radical hits ⟺ Λ⁷ < 1 attained on/near the direct branch (5 tuples, all non-DEEP); boundary hits ⟺ Λ_d = 1 with the tower still sub-1 through merges (the k = 2 tuple, non-DEEP); strictly super-radical hits ⟺ Λ⁷ > 1 with the tower minimum *at* the window hit (the two gap tuples, DEEP, deep-window by Cor 104.5). WP-22's n = 5/6 world (all 118 hits sub-radical ◂) is the degenerate case in which the third regime is uninhabited.

---

## §107. Records, regressions, ledger, work program ▸

**Records (R4).** E₇ quality range q₇ ∈ [1.0053, 1.2503] (overall record 1.2503, family 1.0979, k = 2 1.2263 — Part XX ◂, all reproduced). **Mirror-hit records:** the family is **silent** at r ≤ 10⁷ (0 hits); the off-family record is **q(T) = 1.2353** (1-type, sub-radical, at 3 + 2² + 5⁴ + 77² = 6561 = 3⁸); among gap tuples the record is q(T) = 1.0804 (G1, super-radical, deep-window). The best per-tuple hit quality on E₇ remains 1.2353 (Part XX regression exact), attained at (1, 1, 1, 4, 625, 5929, −6561) — whose best hit (1, 6560, −6561) is precisely the mirror record, ρ = 1 230, Λ⁺ = 0.9186 = Λ⁷.

**Regressions (R4), all exact.** Orphan towers: Λ⁵(67³) = 1.2429, Λ⁵(859³) = 1.3364. n = 6: q₆ = 1.3339 and Λ⁶ = 1.4183 at (1, 1, 1, 281², 37⁴, −5⁹); k = 1 record q₆ = 1.4305 at 3 + 2187² + 25⁴ = 5173597. Part XX's counts (20 653 / 3 492 / 2 817 661), records (1.0979, 1.2263, 1.2503) and best hit quality (1.2353) all reproduced.

**Ledger entry (y). ▸** *WP-22 ("every sitting hit on an exceptional tuple is sub-radical", ρ′ < R — recorded exact 118/118 at n = 5/6, Part XVII §86 ◂) is false as an unscoped statement at n = 7:* the E₇ audit finds **24 sitting hits in the super-radical range R ≤ ρ′ < H** — 18 strictly super-radical (ρ′ > R) on exactly the two gap tuples G1, G2, and 6 boundary hits (ρ′ = R) on the k = 2 record tuple. Scope repair: per *triple*, sub-radicality ⟺ Λ⁺(T) < 1 is level-free and exact (Thm 104.4(ii)); per *tuple*, "hit ⟺ Λ⁷ < 1" holds iff the hit set avoids the gap window [R, H) (Thm 104.4(iii)); on DEEP exceptionals every mirror hit is deep-window super-radical, ρ > √(HR) (Cor 104.5). The n = 5/6 exactness is unharmed and now *sharpened*: the 118 hits there are sub-radical, so the transfer direction never faced the window; at n ≥ 7 the vacuum decoupling (Part XX §102 Remark ◂) produces hits *inside* it — super-radicality is the quantitative signature of the decoupling, with G1/G2 the first witnesses and Λ⁷ = Λ⁺(T_hit) attained on both.

**New theorems.** Lemma 104.0 (sub-dominance and the sitting guard); **Thm 104.1 (A-type mirror classification: A-type sitting triples = mirror triples; the non-A pair-sum stratum has 3-partition labels and 0 hits on E₇)**; **Cor 104.2 (level-free mirror dichotomy, exact on 61 959 + 11 270 644 triples)**; **Prop 104.3 (shift-radical readings, the n = 7 Cor 84.2)**; **Thm 104.4 (the gap window: transfer ⟺ sub-radicality; the failure locus is exactly [R, H))**; **Cor 104.5 (the deep window ρ > √(HR); grade is a pair property)**; **Thm 105.1 (family mirror-silence at r ≤ 10⁷)**; **Prop 105.2 (off-family mirror census: 181 hits, patterns B/C only, pattern-aware swap symmetry exact)**; **Prop 106.1 (the full E₇ grade audit: 54 ordered hits = 30 SUB + 6 BOUND + 18 SUPER on 3 tuples)**; **Cor 106.2 (0 non-A hits; Λ⁷ = Λ⁺(T_hit) on both gap tuples)**; Prop 106.3 (the k = 2 boundary tuple).

**Work program (updated).**

- ✔ **WP-27 closed (core):** the A-type mirror stratum — classification (Thm 104.1), level-free dichotomy + shift-radical readings (Cor 104.2, Prop 104.3), the gap window (Thm 104.4) with the deep window (Cor 104.5), family mirror-silence (Thm 105.1), the off-family mirror census with pattern-aware symmetry (Prop 105.2), and the full E₇ grade audit with 18 super-radical hits (Prop 106.1, Cor 106.2, Prop 106.3). Ledger (y) re-scopes WP-22.
- ✦ **WP-27 (refinements):** scale the off-family mirror census beyond r ≤ 10⁶ and the family beyond r ≤ 10⁷; hunt the record mirror hit (current best q(T) = 1.2353; can a *super-radical* mirror hit exceed it — the gap tuples reach only 1.0804?); test Conjecture 102.5(ii) on non-A hits at scale (vacuous on E₇); decide whether the deep window (ρ > √(HR)) ever hosts q(T) > 1.25.
- ✦ **WP-26 (unchanged):** Lean 4 queue: Thm 94.1, Cor 95.2, Prop 96.1, Thm 96.2, Prop 99.1/100.2, Thm 102.4, plus this part's level-free identities — Cor 104.2 and Thm 104.4(ii) (the cheapest formal targets: both are log-algebra after PC).
- ✦ **WP-21/WP-22 (re-scoped — ledgers (x), (y)):** proved direction stands (Λ⁷ < 1 ⟹ hit, 6/6 on E₇); transfer direction: non-A hits (0 on E₇) and sub-radical hits (level-free, Thm 104.4(ii)); the unscoped equivalences are n = 5/6 phenomena.
- ✦ **WP-18, WP-17, WP-10/WP-14, WP-12** (unchanged, as in Part XX §103).

**Machine verification.** All claims are checked by `verifiers/verify_part21.py` — R1: the family mirror census at r ≤ 10⁷ (20 653 members / 61 959 mirror triples; g = 1 asserted on all; dichotomy 0 mismatches; **0 mirror hits — mirror-silence**; sub/boundary/super grade counts all 0; family record regression 1.0979); R2: the off-family mirror census at r ≤ 10⁶ (DP radical table on the SPF sieve; 2 817 661 members / 11 270 644 triples, dichotomy 0 mismatches; 181 hits broken down by type and (pattern, type); pattern-aware swap symmetry exact; 8 hits on 7 members of E₇, 5 SUB + 3 SUPER; top-6 table with the pair-property twins; off-family record regression 1.2503); R3: the full E₇ audit — per-tuple grade table (the 8 hit-carrying tuples with q₇, Λ⁷, hit counts, grades), 52/52 audited with DEEP 46 and Λ⁷ < 1 on 6 (sets coinciding), A-certification of all 54 ordered hits (0 non-A, 0 A-certified non-mirror; |A₇| = 21), WP-22 count (18 strict super-radical on 2 tuples, boundary on 1), both gap tuples with Λ⁷ = Λ_d = Λ⁺(T_hit) exact (< 10⁻⁹) and explicit best hits (ρ = 284 610, q(T) = 1.0254, mirror t = 390625; ρ = 199 290, q(T) = 1.0804, mirror t = 1), the k = 2 boundary tuple (Λ⁷ < 1 via merges, direct hits at ρ = R = 6), the pair-property instance (ρ = 199 290 SUPER at R = 63 570 vs SUB at R = 387 114), best-hit regression 1.2353; R4: record table (mirror records: family silent, off-family 1.2353), orphan/n = 6 regressions exact. Runtime ≈ 11 s; log `logs/v21_run.log`.
