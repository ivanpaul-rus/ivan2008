# PART XX — The n = 7 Exceptional Census (WP-25): the Family at r ≤ 10⁷, the k ≥ 2 Stratum, the Off-Family Three-Parameter Census, the Level-Free Radical-Collapse Dichotomy, the Tower Audit of 52 Exceptionals, and the A-Type Hit Stratum (the n = 7 Gap Phenomenon) (§§99–103)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XIX. WP-25 (Part XIX §98) is executed in full on four simultaneous fronts. **(1) Family, 10× scale-up:** the identity family (1, 1, 1, 1, p², q⁴, −r), r = 4 + p² + q⁴, is censused to **r ≤ 10⁷** — **20 653 PC+ND members** (the Part XIX count 3 492 at r ≤ 10⁶ reproduced exactly), **12 with q₇ > 1**, family record **q₇ = 1.0979** at 4 + 2327² + 34⁴ = 6751269 = 3⁹·7³ (Part XIX's sub-records 1.0786 and 1.0583 both present). **(2) Level-free dichotomy:** the radical-collapse criterion of Thm 62.1 ◂ is proved **level-free** — for every census family q₇ > 1 ⟺ rad(p)rad(q) < r/rad(r) (Prop 99.1), machine-exact on all 20 653 members with **0 mismatches**; the off-family analogue (Prop 100.3) is exact on all **2 817 661** members. **(3) Off-family + k ≥ 2:** the three-parameter family (1, 1, 1, p², q⁴, s², −r) at r ≤ 10⁶ yields **39 exceptionals** (20 in p ↔ s power-swap pairs → 29 underlying) and the **overall n = 7 record q₇ = 1.2503** at 3 + 125² + 8⁴ + 7² = 19773 = 3²·13³, with the perfect power 3¹² = 531441 embedded at q₇ = 1.1920; the k ≥ 2 stratum contributes the k = 2 record **q₇ = 1.2263** at 4 + 2² + 1⁴ = 3². **(4) Tower + hit audit of all 52 exceptionals:** the telescoped tower Λ⁷ is exact on 52/52 (< 10⁻⁹, extending Prop 96.1 ◂ from samples to the full exceptional set); **DEEP 46/52**; Λ⁷ < 1 on exactly the 6 non-DEEP tuples; the proved direction of the hit–transfer equivalence (Thm 83.1 ◂) extends — **all 6 tuples with Λ⁷ < 1 carry sitting hits**; and the **converse fails for the first time**: exactly 2 of the 52 exceptionals carry hits with Λ⁷ > 1, **both A-type** — the *n = 7 gap phenomenon*, structurally explained by the identity vacuum (Cor 94.3 ◂): at n ≥ 7 the only universal triples are the trivial A-type identities, so mirror-form abc hits (T = {tᵢ, tⱼ, −(tᵢ+tⱼ)}) sit inside the n-term identity without coupling to any merge branch (Lemma 102.2, Conjecture 102.4 — WP-21 re-scoped).

---

## §99. The k = 1 family at r ≤ 10⁷ and the level-free radical-collapse dichotomy ▸

**Setting.** The n = 7 identity family: **a** = (1, 1, 1, 1, p², q⁴, −r) with r = 4 + p² + q⁴, p odd, q even, (p, q), (p, r), (q, r) pairwise coprime (the census filters), r ≤ 10⁷.

**Lemma 99.0 (PC+ND by construction). ▸** *Every tuple of the three census families of this Part (§§99–100) is PC and ND.* *Proof.* PC: the census filters enforce gcd(aᵢ, aⱼ) = 1 pairwise; the unit entries 1 are coprime to everything, and the filters (p, q), (p, r), (q, r) [resp. plus (p, s), (q, s), (s, r)] cover the non-unit pairs. ND: all entries are positive except −r; a vanishing proper sub-sum either excludes −r — then it is a sum of positive entries, nonzero — or includes −r, in which case the remaining entries of the sub-sum must sum to exactly r, which (all entries positive) forces the full index set. ∎

**Proposition 99.1 (level-free radical-collapse dichotomy). ▸** *For every family member, q₇ > 1 ⟺ rad(p)·rad(q)·rad(r) < r ⟺ rad(p)rad(q) < r/rad(r).* *Proof.* By PC (Lemma 99.0) the non-unit entries p², q⁴, r have pairwise disjoint prime supports, so the radical of the product factors term-wise: R = rad(p²)·rad(q⁴)·rad(r) = rad(p)·rad(q)·rad(r), the four unit entries contributing 1 and rad(x^{2m}) = rad(x). With H = r, q₇ = log H/log R, so q₇ > 1 ⟺ log r > log(rad(p)rad(q)rad(r)) ⟺ r > rad(p)rad(q)rad(r) ⟺ rad(p)rad(q) < r/rad(r). No transfer constant, merge, or tower input is used — the criterion is a formal identity at level 7, hence *level-free*. ∎

*Machine (R1).* Both sides computed independently for each census member: **0 mismatches on all 20 653** members at r ≤ 10⁷ (Thm 62.1's criterion ◂ thus transports to n = 7 verbatim), and the count 3 492 at r ≤ 10⁶ reproduces Part XIX exactly.

**Census (R1).** 20 653 members at r ≤ 10⁷; **12 with q₇ > 1**. Top six:

| q₇ | member |
|---|---|
| **1.0979** | 4 + 2327² + 34⁴ = 6751269 = 3⁹·7³ |
| 1.0786 | 4 + 1² + 4⁴ = 261 (Part XIX record) |
| 1.0583 | 4 + 193² + 16⁴ = 102789 |
| 1.0560 | 4 + 2209² + 16⁴ = 4945221 |
| 1.0440 | 4 + 2401² + 8⁴ = 5768901 |
| 1.0398 | 4 + 97² + 44⁴ = 3757509 |

**Family record.** q₇ = 1.0979 at (1, 1, 1, 1, 2327², 34⁴, −6751269): rad(2327) = 2327 (2327 = 13·179), rad(34⁴) = 34, rad(6751269) = 21, R = 2327·34·21 = 1 661 502, q₇ = log 6751269/log 1661502 = 1.09792. Dichotomy instance: rad(p)rad(q) = 2327·34 = 79 118 < r/rad(r) = 6751269/21 = 321 489 ✓.

---

## §100. The k ≥ 2 stratum and the off-family three-parameter census ▸

**Proposition 100.1 (k-stratum dichotomy). ▸** *For (1, 1, 1, 1, p², q⁴, −r^k) with r^k = 4 + p² + q⁴ (exactly one of p, q, r even, census filter), q₇ > 1 ⟺ rad(p)rad(q) < r^k/rad(r).* *Proof.* As in Prop 99.1, PC gives R = rad(p²)rad(q⁴)rad(r^k) = rad(p)rad(q)rad(r) (rad(x^k) = rad(x)); H = r^k, so q₇ > 1 ⟺ r^k > rad(p)rad(q)rad(r). ∎

*Machine (R2).* k = 2, r² ≤ 10⁹: **3 members, 1 with q₇ > 1** —

- **q₇ = 1.2263** at 4 + 2² + 1⁴ = 3², tuple (1, 1, 1, 1, 4, 1, −9): R = rad(4)·rad(1)·rad(9) = 2·1·3 = 6, q₇ = log 9/log 6 = 1.22629 — the **k = 2 record**;
- 4 + 86² + 7⁴ = 99², q₇ = 0.9286; 4 + 238² + 11⁴ = 267², q₇ = 0.8304.

k = 3, r³ ≤ 10⁹: 1 member, 4 + 307² + 22⁴ = 69³, q₇ = 0.9732 < 1. (The k ≥ 2 stratum is thin at n = 7 — the exponent k inflates H but R is k-invariant, so large k helps; the census ceiling r^k ≤ 10⁹ keeps k = 3 marginal.)

**Proposition 100.2 (off-family dichotomy). ▸** *For (1, 1, 1, p², q⁴, s², −r) with r = 3 + p² + q⁴ + s² (three parity patterns: (p, q) both odd, p even q odd, q even p odd; s odd throughout; pairwise coprime by filter), q₇ > 1 ⟺ rad(p)rad(q)rad(s) < r/rad(r).* *Proof.* As in Prop 99.1, PC gives R = rad(p²)rad(q⁴)rad(s²)rad(r) = rad(p)rad(q)rad(s)rad(r); H = r, so q₇ > 1 ⟺ r > rad(p)rad(q)rad(s)rad(r). ∎

*Machine (R2).* Census at r ≤ 10⁶ over the three parity patterns: **2 817 661 PC+ND ordered members** (all PC+ND by Lemma 99.0); dichotomy **exact on all 2 817 661, 0 mismatches** — the criterion transports to the three-parameter family verbatim.

**Proposition 100.3 (power-swap symmetry). ▸** *Swapping p ↔ s maps family members to family members (both entries are squares), preserves PC+ND, r, and R, hence preserves q₇ and the dichotomy.* *Proof.* The tuple is symmetric in the two square entries p², s²; all filters and both sides of Prop 100.2 are symmetric in (p, s). ∎

*Machine:* of the 39 exceptionals, 20 lie in 10 swap pairs → **29 underlying**.

**Census (R2).** Top five (ordered; swap twins adjacent):

| q₇ | member |
|---|---|
| **1.2503** | 3 + 125² + 8⁴ + 7² = 19773 = 3²·13³ — **overall n = 7 record** |
| 1.2503 | 3 + 7² + 8⁴ + 125² = 19773 (swap twin) |
| 1.1920 | 3 + 338² + 25⁴ + 163² = 531441 = 3¹² |
| 1.1348 | 3 + 2² + 5⁴ + 77² = 6561 = 3⁸ |
| 1.1298 | 3 + 250² + 27⁴ + 23² = 594473 |

**Record instance.** (1, 1, 1, 125², 8⁴, 7², −19773): R = rad(15625)·rad(4096)·rad(49)·rad(19773) = 5·2·7·39 = 2730, q₇ = log 19773/log 2730 = 1.25031. Dichotomy: rad(125)rad(8)rad(7) = 5·2·7 = 70 < 19773/39 = 507 ✓. The runner-up embeds the perfect power 3¹² = 531441 (R = 26·5·163·3 = 63 570, q₇ = 12·log 3/log 63570 = 1.19199) — the strongest n = 7 witness that powerful targets survive at n = 7 with quality 1.19, approaching the k = 2 record.

**The exceptional set E₇.** aud = 12 (family k = 1) + 1 (k = 2) + 39 (off-family) = **52 exceptionals**, all PC+ND (Lemma 99.0), q₇ ∈ [1.0053, 1.2503].

---

## §101. Tower audit of the 52 exceptionals: telescoping, DEEP, and the Λ⁷ < 1 stratum ▸

**Proposition 101.1 (telescoping on the full exceptional set). ▸** *For every tuple in E₇ the recursive tower Λ⁷ (Thm 95.4 ◂: direct branch min over the L₇ inventory, then H-guarded PC+ND merges into tower6 → … → tower4 → ρ₃⁺-leaves) equals the minimum over fully telescoped chains — 52/52 exact to < 10⁻⁹, for every sign of every D_M along every branch.* *Proof.* Prop 96.1 ◂ proves the identity for arbitrary PC+ND 7-tuples; this is its instantiation (and machine confirmation) on the full exceptional set. ∎

**Definition (DEEP at n = 7).** **a** ∈ E₇ is *DEEP* iff the direct branch satisfies Λ_d(**a**) = min Λ⁺(T) over T ∈ L₇(**a**) > (q₇ + 1)/2 — the Manufacture threshold (Prop 91.1 ◂ is n-free).

*Machine (R3).* **DEEP 46/52. Λ⁷ < 1 on exactly 6/52, and the non-DEEP set equals the Λ⁷ < 1 set exactly** — the Depth Dichotomy pattern of Parts VI–XIX persists at n = 7: a tuple fails deepness precisely when its tower already beats the base abc ceiling. Minimum full-tower margin Λ⁷ − (q₇+1)/2 = **−0.1695** at (1, 1, 1, 65536, 28561, 43681, −137781) — i.e. 3 + 256² + 13⁴ + 209² = 137781 = 3⁹·7 (R = 2·13·209·21 = 114 234, q₇ = 1.0160, Λ⁷ ≈ 0.8385): the deepest tuple in E₇, an off-family member whose tower undercuts the ceiling by 0.17.

---

## §102. Sitting hits and the A-type stratum: the n = 7 gap phenomenon ▸

**Definitions (as in Parts XV–XIX ◂).** For **a** ∈ E₇, V = V(**a**) ∪ V(merges) (values of **a**, its negations, all pair sums, and the same for every PC merge); a *sitting triple* is (x, y, z) ∈ V³ with x + y + z = 0 and max|x| ≥ H; its quality is q(T) = log max|x|/log(g·rad(x′)rad(y′)rad(z′)), g = gcd(x, y, z), (x′, y′, z′) = T/g; a *sitting hit* is a sitting triple with q(T) > 1. The label set of a triple is its set of coefficient-vector decompositions (Parts XI/XVIII ◂); A₇ = {(eᵢ, eⱼ, eᵢ+eⱼ) : i < j}, |A₇| = C(7, 2) = 21 (Thm 94.1 ◂). A hit whose label set intersects A₇ is an **A-type hit**.

**Lemma 102.1 (mirror form of A-type hits). ▸** *Let **a** be PC+ND and T = (x, y, z) a vanishing triple of V(**a**), x + y + z = 0. If T carries a consistent A-type label — vectors {eᵢ, eⱼ, eᵢ+eⱼ} assigned to (x, y, z) so that each value is the corresponding signed entry-sum — then, up to overall sign, {x, y, z} = {tᵢ, tⱼ, −(tᵢ+tⱼ)} for two entries tᵢ, tⱼ of **a** (the mirror form). Conversely every mirror-form triple with tᵢ + tⱼ ≠ 0 certifies as A-type.* *Proof.* Relabel so the pair vector eᵢ + eⱼ is assigned to z: z = σ₃(tᵢ+tⱼ), x = σ₁tᵢ, y = σ₂tⱼ, σₖ ∈ {±1}. Vanishing gives (σ₁+σ₃)tᵢ + (σ₂+σ₃)tⱼ = 0, each coefficient in {−2, 0, 2}. If both coefficients vanish, σ₁ = σ₂ = −σ₃ and {x, y, z} = σ₁·{tᵢ, tⱼ, −(tᵢ+tⱼ)} — the mirror form. If (σ₁+σ₃, σ₂+σ₃) = (±2, 0) or (0, ±2), the vanishing equation forces tᵢ = 0 resp. tⱼ = 0 — excluded. If (σ₁+σ₃, σ₂+σ₃) = (2, −2) or (−2, 2), it forces tᵢ = tⱼ; substituting back, x + y + z = σ₁tᵢ + σ₂tᵢ + σ₃·2tᵢ = (σ₁ + σ₂ + 2σ₃)tᵢ = (σ₃ − σ₃ + 2σ₃)tᵢ = 2σ₃tᵢ ≠ 0 — contradicting x + y + z = 0. (The case tᵢ = tⱼ inside the mirror case is harmless: the form {t, t, −2t} is the mirror form with equal entries, realized by two unit entries with pair value 2.) So only the mirror form survives. Conversely, for T = (tᵢ, tⱼ, −(tᵢ+tⱼ)) with tᵢ + tⱼ ≠ 0: z = −(tᵢ+tⱼ) ≠ 0 lies in V (the negated pair-sum value), the value −z = tᵢ + tⱼ is a pair sum carrying eᵢ + eⱼ, and canon c = max(c, −c) identifies ±(eᵢ+eⱼ) and ±eᵢ, ±eⱼ, so the canon label of T is sorted((eᵢ, eⱼ, eᵢ+eⱼ)) ∈ A₇. ∎

**Corollary 102.2 (machine certification). ▸** *All best sitting hits on E₇ were certified A-type by the coefficient-map procedure of Part XIX §94 (label intersections against A₇); the two gap hits below are of exact mirror form by direct identity.*

**Proposition 102.3 (hit–transfer, proved direction, at n = 7). ▸** *Every exceptional with Λ⁷ < 1 carries a sitting hit — 6/6 on E₇.* *Proof.* Thm 83.1 ◂ proves "height-dominant and Λ < 1 ⟹ sitting hit" with a level-free argument (the Λ-attaining triple of the sub-1 branch is the hit); E₇ members are height-dominant (single dominant entry r, Lemma 78.1 pattern ◂), and the machine re-derivation confirms 6/6. ∎

**Theorem 102.4 (the n = 7 gap). ▸** *The converse fails at n = 7: exactly 2 of the 52 exceptionals carry sitting hits with Λ⁷ > 1 — both A-type, both mirror-form. In full: the hit stratum of E₇ is exactly {Λ⁷ < 1} ∪ {the two gap tuples} (8 = 6 + 2), and no non-A sitting hit anywhere on E₇ violates the transfer direction.* *Proof (machine + explicit identities).* The audit of §R3 records: hits on 8/52; of these, 6 have Λ⁷ < 1 (Prop 102.3) and 2 have Λ⁷ > 1; the label certification shows both violating best-hits A-type; no third violating tuple exists (asserted on the full set). The two tuples, with all arithmetic explicit:

**(G1)** **a** = (1, 1, 1, 114244, 390625, 26569, −531441), i.e. 3 + 338² + 25⁴ + 163² = 531441 = 3¹² (114244 = 2²·13⁴, 390625 = 5⁸, 26569 = 163²). PC: distinct prime supports {2, 13}, {5}, {163}, {3} plus units ✓. ND: Lemma 99.0 ✓. R = 26·5·163·3 = 63 570, q₇ = 12 log 3/log 63570 = 1.19199 > 1; Λ⁷ = 1.1033 > 1 (tower, §101). Sitting hit T = (−531441, 1, 531440): 531440 = 531441 − 1 = 114244 + 390625 + 26569 + 1 + 1 (r − 1), g = 1, 531440 = 2⁴·5·7·13·73, ρ(T) = 1·(2·5·7·13·73)·3 = 66 430·3 = 199 290, q(T) = log 531441/log 199290 = **1.0804** > 1. Mirror form: T = (t_r, t₁, −(t_r + t₁)) with t_r = −531441, t₁ = 1 ✓. A-type label {e₁, e_r, e₁ + e_r} ∈ A₇ certified.

**(G2)** **a** = (1, 1, 1, 4, 390625, 841, −391473), i.e. 3 + 2² + 25⁴ + 29² = 391473 = 3⁷·179 (2187·179 = 391473). PC ✓ (supports {2}, {5}, {29}, {3, 179}), ND ✓ (Lemma 99.0). R = 2·5·29·537 = 155 730, q₇ = log 391473/log 155730 = 1.07714 > 1; Λ⁷ = 1.0504 > 1. Sitting hit T = (−391473, 848, 390625): 848 = 841 + 4 + 3 = s² + p² + (1+1+1) = r − q⁴, g = 1 (848 = 2⁴·53), ρ(T) = 106·5·537 = 284 610, q(T) = log 390625/log 284610 = **1.0254** > 1. Mirror form: T = (t_q, t_r, −(t_q + t_r)) with t_q = 390625, t_r = −391473, −(t_q+t_r) = 848 ✓. A-type label {e_q, e_r, e_q + e_r} ∈ A₇ certified. ∎

**Remark (structural explanation — the vacuum decouples mirror hits).** At n = 5, 6 the universal labels include B-/C-type forms (Thm 94.1 ◂), and the exceptional census found the equivalence hit ⟺ Λ < 1 exact 118/118: every sitting hit was coupled to a merge branch beating 1. At n ≥ 7 the identity vacuum (Cor 94.3 ◂) leaves only the trivial A-type identities; a mirror-form hit T = {tᵢ, tⱼ, −(tᵢ+tⱼ)} exists precisely when the 3-term relation tᵢ + tⱼ + (−tᵢ−tⱼ) = 0 has a small radical — e.g. G1 needs only rad(r − 1) small, G2 only rad(r − q⁴) small — a *3-term condition on the target's cofactor*, entirely independent of the merge tree that Λ⁷ minimizes over. The two phenomena (hit existence, tower depth) decouple exactly when the universal label census collapses to A-type. The machine data match this prediction perfectly: **all 8** hit-carrying exceptionals have A-type best hits, and both tower-surviving hits are mirror-form.

**Conjecture 102.5 (re-scoped WP-21 at n ≥ 7). ✦** *For PC+ND n-tuples, n ≥ 7: (i) Λⁿ < 1 ⟹ a sitting hit (proved, level-free — Prop 102.3); (ii) every NON-A sitting hit with q(T) > (qₙ+1)/2 forces Λⁿ < 1 (the transfer direction, re-scoped); (iii) A-type mirror hits are tower-independent — they occur on DEEP tuples without constraining Λⁿ.* *Machine:* (i) 6/6; (ii) 0 counterexamples on E₇ (all violations A-type); (iii) 2 instances (G1, G2). The unscoped WP-21 equivalence is thereby an **n = 5/6 phenomenon** — ledger (x).

---

## §103. Records, regressions, ledger, work program ▸

**Records (R4).** E₇ quality range **q₇ ∈ [1.0053, 1.2503]**; overall n = 7 record **q₇ = 1.2503** (off-family, 3 + 125² + 8⁴ + 7² = 19773 = 3²·13³); family record 1.0979 (4 + 2327² + 34⁴ = 6751269 = 3⁹·7³); k = 2 record 1.2263 (4 + 2² + 1⁴ = 3²). The n = 7 record remains below the n = 6 records (q₆ = 1.4305 k = 1; 1.3339 at 5⁹) and the n = 5 record q₅ = 1.2241 is approached by the k = 2 n = 7 tuple 1.2263 — quality does not collapse along n, consistent with the Hölzl–Kleine–Stephan limsup phenomenon ◂ (q ≥ 5/4 for even n ≥ 5): the n = 7 census already supplies witnesses at 1.25.

**Regressions (R4), all exact.** Orphan towers: Λ⁵(67³) = 1.2429, Λ⁵(859³) = 1.3364. n = 6: q₆ = 1.3339 and Λ⁶ = 1.4183 at (1, 1, 1, 281², 37⁴, −5⁹); k = 1 record q₆ = 1.4305 at 3 + 2187² + 25⁴ = 5173597. Part XIX's 3492-member sub-census and its three q₇ > 1 members (1.0786, 1.0583, third) all reproduced.

**Ledger entry (x). ▸** *WP-21's hit–transfer equivalence ("exceptional carries a sitting hit ⟺ Λ < 1"), recorded exact 118/118 at n = 5/6 (Part XVII), is false as an unscoped statement at n = 7:* counterexamples G1, G2 above (hits with Λ⁷ > 1, both A-type mirror-form). Scope repair: the equivalence is re-placed by Conjecture 102.5 — proved direction (Λ < 1 ⟹ hit) stands level-free; the transfer direction is re-scoped to non-A hits; A-type mirror hits are tower-independent. The n = 5/6 exactness is unharmed (no A-type mirror hit with q(T) > 1 exists on those exceptionals — 118/118 re-verified in Part XVII ◂) and is now *explained* by the label census: B-/C-type universal structure couples hits to branches; the vacuum at n ≥ 7 decouples them.

**New theorems.** Lemma 99.0 (PC+ND by construction); **Prop 99.1 (level-free radical-collapse dichotomy, n = 7 family, exact on 20 653)**; Prop 100.1 (k-stratum dichotomy); **Prop 100.2 (off-family dichotomy, exact on 2 817 661)**; Prop 100.3 (power-swap symmetry); Prop 101.1 (telescoping on E₇, 52/52); **Lemma 102.1 (mirror form of A-type hits)**; Cor 102.2 (certification); Prop 102.3 (hit-transfer proved direction at n = 7, 6/6); **Thm 102.4 (the n = 7 gap: the converse fails, exactly 2 A-type counterexamples, full explicit arithmetic)**; Conjecture 102.5 (re-scoped WP-21) ✦.

**Work program (updated).**

- ✔ **WP-25 closed (core):** the n = 7 exceptional census — family to r ≤ 10⁷ (20 653 members, 12 exceptional, family record 1.0979), k ≥ 2 stratum (k = 2 record 1.2263), off-family to r ≤ 10⁶ (2 817 661 members, 39 exceptionals, overall record **q₇ = 1.2503**), tower audit of all 52 (telescoping exact, DEEP 46/52, Λ⁷ < 1 = non-DEEP set), sitting-hit audit (8 hit-carrying, all A-type; **n = 7 gap phenomenon** discovered and structurally explained). The A₇(δ) stratum of the Master Reduction Thm 96.2 ◂ is now data-backed exactly as A₅/A₆ are.
- ✦ **WP-27 (new): the A-type mirror stratum.** Characterize mirror hits by the cofactor condition (rad(r − q⁴) small, rad(r − 1) small — G2/G1 resp.); scale the off-family census beyond r ≤ 10⁶ and the family beyond r ≤ 10⁷; hunt the record mirror hit (current best q(T) = 1.2353 within E₇, 1.0804 among gap tuples); test Conjecture 102.5(ii) on non-A hits at scale; decide whether q₇ > 1.25 is reachable off-family at r ≤ 10⁷.
- ✦ **WP-26 (unchanged):** Lean 4 queue: Thm 94.1, Cor 95.2, Prop 96.1, Thm 96.2, plus this part's Prop 99.1/100.2 (level-free identities — the cheapest formal targets) and Thm 102.4 (finite explicit verification).
- ✦ **WP-21/WP-22 (re-scoped — ledger (x)):** proved direction stands; transfer direction re-scoped to non-A hits (0 counterexamples on E₇); no super-radical non-A hits on E₇ (best non-gap hit quality 1.2353).
- ✦ **WP-18, WP-17, WP-10/WP-14, WP-12** (unchanged, as in Part XIX §98).

**Machine verification.** All claims are checked by `verifiers/verify_part20.py` — R1: family census r ≤ 10⁷ (20 653 members; 3 492 at r ≤ 10⁶ = Part XIX exact), dichotomy 0 mismatches, top-6 table + record instance; R2: k = 2/k = 3 strata (3 + 1 members, records, exact qualities), off-family census (2 817 661 members, dichotomy 0 mismatches, 39 exceptionals, swap-pair count, top-5 table), the three parity patterns; R3: full audit of the 52 exceptionals — PC+ND asserts, telescoping 52/52 < 10⁻⁹, DEEP 46/52, Λ⁷ < 1 on 6/52 with non-DEEP set = Λ⁷ < 1 set, sitting hits on 8/52 with best-quality 1.2353, A-type certification of all 8 best hits (|A₇| = 21 asserted), the proved direction 6/6, exactly 2 converse violations with explicit identities and qualities (1.0254, 1.0804 — 391473 = 3⁷·179, 531441 = 3¹²), min tower margin −0.1695; R4: record table, orphan/5⁹/k = 1 regressions exact. Runtime ≈ 12 s; log `logs/v20_run.log`.
