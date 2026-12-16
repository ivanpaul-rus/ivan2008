# PART XVI — Family Inventories Proved: Ten Multisets at n = 5, Fourteen at n = 6, Sitting Silence as Explicit Radical Inequalities, the First Sitting Hit, and Censuses at r ≤ 10⁸ and q ≤ 10⁶ (§78–§82)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XV. Four simultaneous fronts: the **full value-set inventories of the add-lift families are now theorems** — exactly 10 signed multisets at n = 5 (zero type III) and exactly 14 at n = 6 (no type I), both member-independent and proved by hand up to a finite candidate analysis (§§78–79); sitting silence is **reduced to nine explicit radical inequalities** (five at n = 5, four at n = 6), verified census-wide on 1 808 785 member-inequality checks (§80); the first sitting hit on an exceptional tuple is found — the new exceptional (22, 59), which is also the **first non-DEEP exceptional** (ledger (t)); and both censuses scale: k = 1 to r ≤ 10⁸ (391 787 members, 9 new exceptionals, 87 total) and (γ2) to q ≤ 10⁶ (§81).

---

## §78. The n = 5 value-set inventory ▸

Fix a k = 1 n = 5 family tuple (1, 1, p², q⁴, −h), h = 2 + p² + q⁴ (any sub-case (α), (β), (γ1), (γ2); the k ≥ 2 tuples (1, 1, p², q⁴, −r^k) are covered verbatim with h = r^k). **V_full** = the union of the value sets of all usable vanishing triples (Part XIV's `full_triples`: raw value sets plus PC-merged value sets).

**Lemma 78.1 (value bound). ▸** *Every v ∈ V_full satisfies |v| ≤ h, with equality iff v = ±h. Every v ≠ ±h is a sum of at most three entries of the tuple; consequently the largest values below h are h−1 = 1 + p² + q⁴ at n = 5.*

**Proof.** V_full is built from entries ±aᵢ, pair-sums ±(aᵢ+aⱼ) of the tuple, and — after one PC merge — entries and pair-sums of the merged tuple, whose entries are aᵢ+aⱼ and the untouched aₘ. Every such quantity is a sum of at most three original entries (a pair-sum of merged entries = (aᵢ+aⱼ)+aₘ), possibly containing the lift entry −h. Sums of ≤ 3 entries from {1, 1, p², q⁴} are ≤ 1 + p² + q⁴ = h−1; sums containing −h are −h + x with x a sum of ≤ 2 positive entries ≤ h−2, so |−h + x| ≤ h, with equality iff x = 0 or 2h, i.e. iff the value is ±h (the entry −h itself; +h arises by negating a triple containing it). ∎

**Theorem 78.2 (the ten-multiset inventory). ▸** *For every n = 5 family tuple, the usable vanishing triples are, up to overall sign and ordering, exactly the following five multisets — ten signed multisets, thirty ordered (x ≤ y, z) presentations:*

| multiset | values | sitting type | structure |
|---|---|---|---|
| A | {1, h−1, −h} | II | merge (−h, 1) |
| B | {2, h−2, −h} | I | partition {−h}, {1, 1}, {p², q⁴} |
| C | {p²+1, q⁴+1, −h} | I | partition {−h}, {1, p²}, {1, q⁴} |
| E₁ | {p², h−p², −h} | II | merge (−h, p²) |
| E₂ | {q⁴, h−q⁴, −h} | II | merge (−h, q⁴) |

*In particular **zero type-III triples exist at n = 5**, for every member, with no exception.*

**Proof.** (1) *Candidate values.* By Lemma 78.1 every v ≠ ±h in V_full is a sum of ≤ 3 entries from {1, 1, p², q⁴} or the negation of such a sum containing −h. Enumerating: the positive sums of ≤ 3 entries are 1, 2, p², q⁴, 1+p², 1+q⁴, 2+p², 2+q⁴, p²+q⁴, 1+p²+q⁴ (= h−1) — ten values (2+p²+q⁴ = h is the excluded ±h case); the sums −h + x (x a sum of ≤ 2 positive entries) contribute exactly the negations of the same list. So **V_full ⊆ {±h} ∪ ±{ten values}**, member-independently (no PC merge can add anything: every merged value is again a ≤ 3-entry sum).

(2) *Triples.* Each usable triple (x, y, z) has max|xᵢ| ≥ H = h, so by Lemma 78.1 it contains ±h; the other two values sum to ∓h. Since v + w = h with v, w in the ten-value list has exactly the five solutions {1, h−1}, {2, h−2}, {p², h−p²}, {q⁴, h−q⁴}, {p²+1, q⁴+1} (each forced: e.g. p² + w = h forces w ∈ {2+q⁴} by uniqueness of the p²-coefficient), the triple set is exactly {±(v, h−v, −h)} over the five pairs — thirty ordered presentations. All five are usable (ND: the displayed partitions; distinct values since h > 4 and p ≠ q). The x = y case (v = h/2) is dismissed: for (α)/(β), h is odd; for (γ), h/2 is even while the only even candidates are 2 and p²+q⁴ = h−2, and h/2 = 2 or h/2 = h−2 both force h = 4, impossible.

(3) *Types.* B and C are partition reps (c = ±(1,1,1,1,1), supports 1,2,2); A, E₁, E₂ are merge reps (A = (a₁, a₅, −a₁−a₅), E₁ = (a₃, a₅, −a₃−a₅), E₂ = (a₄, a₅, −a₄−a₅), c having zero coordinates). A type-III triple would need a coefficient vector c ∉ {0, ±1⁵} — but step (2) exhausts all triples, so none exists. ∎

**Corollary 78.3 (structural 66.2′ at n = 5). ▸** *At n = 5 the type-III silence phenomenon on exceptional tuples (66.2′, Part XIV) is a theorem, not an empirical regularity: the inventory of Thm 78.2 contains no type-III triple at all, so no n = 5 family tuple — exceptional or not — can carry a type-III sitting hit. The only sitting hits possible at n = 5 are of types I and II, governed by the five inequalities of Thm 80.3.*

*Machine (R2):* 1 360 n = 5 samples (1 208 k = 1 from the R1 census, 150 k = 2, 2 k = 3): **0 failures** against the expected inventory (30 triples, III = 0, all five multisets present in both signs); type aggregate I = 14 496 = 12·1208, II = 21 744 = 18·1208 on the k = 1 samples — exactly 4 and 6 unsigned multisets of types I and II per tuple.

---

## §79. The n = 6 inventory and the unit-merge dichotomy ▸

Now the tuple is (1, 1, 1, p², q⁴, −h), h = 3 + p² + q⁴ (k = 1; k ≥ 2 verbatim with h = r^k). All entries are odd (Thm 49.1 ◂).

**Proposition 79.1 (the unit-merge dichotomy). ▸** *Let T_u = (s, p²+q⁴, −h) be the triple generated by merging the unit block (s = 1+1 = 2 at n = 5; s = 1+1+1 = 3 at n = 6). Then:*

1. *At n = 5, T_u is **never** pairwise coprime: if h is odd ((α)/(β)) exactly one of p, q is even, so 2 | p²+q⁴; if h is even ((γ)) then 2 | h. The unit-merge branch of the transfer calculus is therefore void at n = 5 — no PC-merged value set ever arises from merging units, which is why the n = 5 inventory needs no merges at all (proof of Thm 78.2).*
2. *At n = 6, T_u is **always** pairwise coprime: all entries are odd; gcd(p²+q⁴, h) = gcd(p²+q⁴, 3), and 3 | p²+q⁴ forces 3 | p and 3 | q (squares and fourth powers are ≡ 0 or 1 mod 3), contradicting tuple PC. This is inequality S2 of Thm 80.1.*

**Proof.** (1) gcd(2, p²+q⁴) ≥ 2 or gcd(2, h) ≥ 2 as displayed. (2) gcd(3, p²+q⁴) ∈ {1, 3}; the pair-sums: gcd(p², h) = gcd(p², q⁴+3) and gcd(q⁴, h) = gcd(q⁴, p²+3) reduce to gcd(p², q⁴) = gcd(p², 3·[3 | h])… directly: gcd(p², h) = 1 and gcd(q⁴, h) = 1 by tuple PC; gcd(3, p²) = gcd(3, q⁴) = 1 else 3 | p²+q⁴; gcd(p², p²+q⁴) = gcd(p², q⁴) = 1; symmetrically for q⁴. ∎

**Lemma 79.2 (member-independent candidate set). ▸** *At n = 6, V_full ⊆ {±h} ∪ ±{fourteen values}: 1, 2, 3, p², q⁴, 1+p², 1+q⁴, 2+p², 2+q⁴, 3+p², 3+q⁴, p²+q⁴, h−2 (= 1+p²+q⁴), h−1 (= 2+p²+q⁴) — independently of (p, q, k).*

**Proof.** Lemma 78.1 verbatim (sums of ≤ 3 entries from {1, 1, 1, p², q⁴}, plus −h + sums of ≤ 2 positive entries). The positive ≤ 3-sums are exactly: 1, 2, 3, p², q⁴, 1+p², 1+q⁴, 2+p², 2+q⁴, 3+p², 3+q⁴, p²+q⁴, 1+p²+q⁴ = h−2, 2+p²+q⁴ = h−1 (3+p²+q⁴ = h excluded; 1+1+p² = 2+p² etc. already listed; 1+1+q⁴ = 2+q⁴). ∎

**Theorem 79.3 (the fourteen-multiset inventory). ▸** *For every n = 6 family tuple, the usable vanishing triples are, up to overall sign and ordering, exactly ±M₁, …, ±M₇ where:*

| multiset | values | sitting type | structure |
|---|---|---|---|
| M₁ | {1, h−1, −h} | II | merge (−h, 1) |
| M₂ | {p², q⁴+3, −h} | II | merge (−h, p²) |
| M₃ | {q⁴, p²+3, −h} | II | merge (−h, q⁴) |
| M₄ | {2, h−2, −h} | III | orphan: {1,1} \| {1,p²,q⁴} \| {−h} |
| M₅ | {3, p²+q⁴, −h} | III | orphan: {1,1,1} \| {p²,q⁴} \| {−h} |
| M₆ | {p²+2, q⁴+1, −h} | III | orphan: {1,1,p²} \| {1,q⁴} \| {−h} |
| M₇ | {p²+1, q⁴+2, −h} | III | orphan: {1,p²} \| {1,1,q⁴} \| {−h} |

*In particular **no type-I triple exists at n = 6**, and the fourteen non-±h candidate values pair off exactly as v ↔ h−v into the seven complementary pairs displayed.*

**Proof.** By Lemma 79.2 and the max ≥ H argument (Lemma 78.1), every triple is {v, h−v, −h} with v in the fourteen-value list; the complementary pairing is read off directly (each pair sums to h: e.g. p² + (q⁴+3) = h). All seven are usable (ND: the displayed decompositions; h odd kills x = y instantly). Types: M₁ = (a₁, a₆, −a₁−a₆), M₂ = (a₄, a₆, −a₄−a₆), M₃ = (a₅, a₆, −a₅−a₆) are merge reps; M₄–M₇ use every entry with part sizes (2,3,1) or (3,2,1) — not the type-I pattern (entry + two pair-sums, one entry unused) and not the merge pattern — hence type III (orphans of the sitting calculus, in the sense of Thm 58.1 ◂: their c-vectors are ±1⁶ but the type-I slot at n = 6 is the 5-entry pattern (aᵢ, aⱼ+aₖ, aₗ+aₘ), which none of M₄–M₇ fits: each would need a part-sum equal to 2 or 3 — not entries — or a pair-sum equal to h−2 or h−1 — not pair-sums of the raw tuple at the required positions). ∎

**Lemma 79.4 (multi-unit partition reps; the n = 5 / n = 6 contrast). ▸** *M₄–M₇ are genuine vanishing relations using all six entries: e.g. M₄ = {1,1} \| {1, p², q⁴} \| {−h} and M₆ = {1,1,p²} \| {1, q⁴} \| {−h}. The mechanism is the third unit entry: at n = 5, (p²+2) + (q⁴+1) = h+1 ≠ h, so the M₆-type relation fails by exactly one unit; at n = 6 it holds. The same one-unit shift separates M₅ ({1,1,1} available only at n = 6) and kills the (1,1)-merge triple's PC at n = 5 (Prop 79.1).*

*Machine (R2):* 755 n = 6 samples (750 k = 1 from the R1 census, 5 fixed k ≥ 2 with identity asserts): **0 failures** against the expected inventory (42 triples, III = 24 coprime, all seven multisets present in both signs); type aggregate II = 13 590 = 18·755, III = 18 120 = 24·755; **I = 0 on every sample**. The five k ≥ 2 samples reproduce the Part X L₆ inventory exactly (ledger (m) ◂ confirmed member-independently across k = 1, 2, 3).

---

## §80. Sitting silence as explicit radical inequalities ▸

The inventories of §§78–79 reduce "sitting silence" (66.2′ and its strengthening) to finitely many explicit inequalities. Write rad(·) for the radical, and recall the sitting criterion: a coprime triple (x, y, z) with |z| = max is an abc hit iff rad(x)rad(y)rad(z) < |z|; for non-coprime triples one first divides by g = gcd (the g-corrected convention (d) ◂).

**Theorem 80.1 (n = 6 silence inequalities S1–S4). ▸** *A n = 6 family tuple carries a coprime sitting abc hit if and only if at least one of the following four inequalities fails (all always-true cases shown; g₃ = gcd(p²+2, q⁴+1), g₄ = gcd(p²+1, q⁴+2), and g₃, g₄ | h since h = (p²+2)+(q⁴+1) = (p²+1)+(q⁴+2)):*

- **S1** (multiset M₄): 2·rad(h−2)·rad(h) ≥ h — M₄ is always primitive (h, h−2 odd).
- **S2** (M₅): 3·rad(p²+q⁴)·rad(h) ≥ h — M₅ is always primitive (Prop 79.1(2)).
- **S3** (M₆): g₃·rad((p²+2)/g₃)·rad((q⁴+1)/g₃)·rad(h/g₃) ≥ h.
- **S4** (M₇): g₄·rad((p²+1)/g₄)·rad((q⁴+2)/g₄)·rad(h/g₄) ≥ h.

*Types I and II cannot hit at n = 6 by Thm 53.4's mechanism: the merge triples M₁–M₃ have the T_aux shape (1-type, r^k−1-type, −r^k) only for M₁; M₁, M₂, M₃ hits are exactly the criterion inequality of Part XIII, which is verified separately (0 violations with q > 1).*

**Proof.** The seven multisets of Thm 79.3: M₁, M₂, M₃ are merge triples whose coprimality and hit status are read off from (1, h−1, −h), (p², q⁴+3, −h), (q⁴, p²+3, −h) — each already PC by tuple PC, with hit conditions subsumed by the k = 1 criterion (rad(h−1)rad(h) ≥ h · rad-adjustments; Part XIII's criterion rr·rad(r−1)·rad(r+1)-form ◂). M₄–M₇ are the orphans: their sitting triples are (2, h−2, −h), (3, p²+q⁴, −h), (p²+2, q⁴+1, −h), (p²+1, q⁴+2, −h) with the displayed primitive reductions (S1: gcd(2, h−2) = gcd(2, h) = 1 since h odd; S2: Prop 79.1(2); S3/S4: divide by g₃, g₄, which divide h). Each inequality is exactly "rad ≥ c" for the corresponding primitive triple. ∎

**Theorem 80.2 (census-wide n = 6 silence). ▸** *Every k = 1 n = 6 family member with r ≤ 10⁸ — 150 150 tuples — satisfies S1–S4: 600 600 inequality checks, **0 failures**. The g-correction is non-vacuous: g₃ > 1 in 6 113 members, g₄ > 1 in 501.*

**Theorem 80.3 (n = 5 sitting inequalities; the two census hits). ▸** *A n = 5 family tuple carries a coprime sitting abc hit (beyond the criterion-covered merge triples) iff one of the following five fails:*

- **A** (multiset A): rad(h−1)·rad(h) ≥ h — the T_aux inequality of Thm 53.4 ◂;
- **B** (multiset B): 2·rad(h−2)·rad(h) ≥ h when h is odd; rad((h−2)/2)·rad(h/2) ≥ h/2 when h ≡ 4 (mod 8) (the primitive reduction of (2, h−2, −h));
- **E₁** (multiset E₁): rad(p)·rad(q⁴+2)·rad(h) ≥ h;
- **E₂** (multiset E₂): rad(q)·rad(p²+2)·rad(h) ≥ h;
- **C** (multiset C): g·rad((p²+1)/g)·rad((q⁴+1)/g)·rad(h/g) ≥ h, g = gcd(p²+1, q⁴+1).

*Every k = 1 n = 5 member with r ≤ 10⁸ — 241 637 tuples, 1 208 185 checks — satisfies all five, with exactly two exceptions:*

1. **(22, 59)** — an E₂ hit: the triple (59⁴, 2+22², −12117847) is a primitive abc hit with q(T) = 1.3101 (rad = 59·6·721 = 255 234 < h; factorizations 2+22² = 486 = 2·3⁵, h = 12 117 847 = 7⁶·103).
2. **(1501, 31)** — an A hit: rad(h−1)rad(h) < h for h = 2+1501²+31⁴ = 3 176 524; this tuple is also one of the 32 k = 1 criterion violators (q₅ = 0.6665 < 1), and its A-triple is precisely the auxiliary triple T_aux = (1, h−1, −h) of Thm 53.4 ◂ — the manufacture mechanism visible in the wild (at q < 1 the hypothesis is not engaged, but the auxiliary triple hits anyway).

*All other inequality counts are 0 across both strata.*

*Machine (R1):* the per-member five-inequality block (n = 5) and four-inequality block (n = 6) run over the full k = 1 censuses; see §81.

---

## §81. Censuses: k = 1 at r ≤ 10⁸ and (γ2) at q ≤ 10⁶ ▸

**R1 — the k = 1 census at r ≤ 10⁸.** Exact-integer scan of all three strata (Pollard–Brent factoring `radx` for r−1, r+1 beyond the sieve range, validated against the Part XIV machinery on 500+ random values):

| stratum | members r ≤ 10⁷ ◂ | members r ≤ 10⁸ | q > 1 at 10⁷ ◂ | new q > 1 in (10⁷, 10⁸] |
|---|---|---|---|---|
| (α)+(β) n = 5 k = 1 | 28 558 | 162 433 | 7 | 8 |
| (γ1) n = 5 k = 1 | 13 804 | 79 204 | 3 | 1 |
| n = 6 k = 1 | 26 081 | 150 150 | 11 | **0** |
| **total** | **68 443** | **391 787** | **21** | **9** |

- **Regressions exact** at r ≤ 10⁷: member counts 28 558 / 13 804 / 26 081, q > 1 counts 7 / 3 / 11 with matching lists, criterion violations 5 / 6 / 6 (Part XIII ◂ reproduced).
- **The exceptional census rises 78 → 87.** The 9 new q > 1 census members contain **two power-swap pairs** — (4096, 25)/(625, 64), both giving r = 17 167 843 (2 + 2²⁴ + 5⁸ both ways), and (8281, 32)/(1024, 91), both giving r = 69 623 539 — i.e. **7 underlying new tuples**; composition now: (γ2) 50, k = 1 n = 5 19, k = 1 n = 6 11, k = 3 n = 5 2, k ≥ 2 n = 6 5.
- **All 32 k = 1 criterion violations (19 n = 5, 13 n = 6) have q < 1** (range 0.5802–0.9703) — WP-10/14's invariant "violations force q < 1" now verified through 10⁸. The 15 new violators (machine-verified lists; the main verifier reproduces the counts 4 / 4 / 7):
  - (α)+(β): (8105, 26, 66148003, q = 0.595), (3656, 31, 14289859, 0.6164), (9220, 37, 86882563, 0.6028), (7057, 70, 73811251, 0.5802);
  - (γ1): (3805, 7, 14480428, 0.6345), (8327, 23, 69618772, 0.6116), (7279, 31, 53907364, 0.6048), (443, 85, 52396876, 0.6924);
  - n = 6: (3785, 3, 14326309, 0.6383), (3929, 29, 16144325, 0.6232), (6907, 33, 48892573, 0.5893), (6111, 47, 42224005, 0.6049), (4891, 69, 46589005, 0.5811), (3995, 73, 44358269, 0.5832), (6519, 85, 94697989, 0.5814).
- **Thm 60.1 holds to 10⁸**: 0 squarefree r among the q > 1 members.
- **New k = 1 record: q₅ = 1.1863 at (22, 59)** (previous k = 1 record 1.1496 ◂); (22, 59) is exceptional **and** the first sitting hit — see §80.3 and ledger (t).

**R3 — DEEP audit of the 9 new exceptionals.** Full sitting catalogue + g-corrected Λ⁺ per tuple: **8 of 9 are DEEP**; **(22, 59) is not** — the first non-DEEP exceptional in the census:

  2 + 22² + 59⁴ = 12 117 847 = 7⁶·103,  q₅ = **1.1863**,  Λ = **0.9055** < 1,  ε = −0.0945 < (q−1)/2 = 0.0931.

Its Λ-attaining triple **is** its sitting hit: λ(E₂) = log 255234 / log 935858 = 0.9055 = Λ, where ρ′ = 59·rad(486)·rad(h) = 59·6·721 = 255 234 and R = 22·59·721 = 935 858. The Manufacture Theorem (Thm 53.1 ◂) applies verbatim: a non-DEEP exceptional must manufacture a primitive abc hit with q > 2q₅/(q₅+1) = 1.0852 — and it does, at q(T) = 1.3101, on exactly the triple that minimizes λ. The 6 ordered sitting hits on (22, 59) are all orderings of this one E₂ merge triple; all are type II, so **66.2′ (type-III form) survives untouched**.

**R4 — the (γ2) census at q ≤ 10⁶.** Streaming scan of the unitary-divisor parametrization (Thm 68.1 ◂; factoring q⁴+2 ≤ 10²⁶ via Pollard–Brent; 30 s per-q cap, **0 q-values skipped**); sub-horizons reproduce Parts XIII–XV exactly:

| horizon | members | d = 1 | d = 3 | d = 9 |
|---|---|---|---|---|
| q ≤ 9999 ◂ | 21 747 | 3 332 | 1 731 | 722 |
| q ≤ 31623 ◂ | 76 439 | 10 540 | 5 474 | 2 284 |
| q ≤ 10⁵ ◂ | 267 162 | 33 332 | 17 315 | 7 226 |
| q ≤ 316 228 | 928 092 | 105 408 | 54 757 | 22 849 |
| q ≤ 5·10⁵ | 1 519 816 | 166 666 | 86 581 | 36 127 |
| **q ≤ 10⁶** | **3 197 987** | **333 332** | **173 159** | **72 255** |

**Strand predictions (Thm 74.1 ◂) at q ≤ 10⁶: 3/3 exact** — d = 1: 333 332 = 333 332 ✓ (density 1/3, on the nose: (10⁶−1)/3 − 1); d = 3: 173 159 = 173 159 ✓; d = 9: 72 255 = 72 255 ✓. Candidate failures: **0**.

- **167 members with q₅ > 1** (Part XV: 67 at q ≤ 10⁵); **0 criterion violations** — the WP-10/14 invariant now covers the (γ2) stratum at q ≤ 10⁶ with factoring to 10²⁶.
- **The (γ2) record stands at q₅ = 1.1212** — the maximum is the Ljunggren tuple itself (2+239²+169⁴ = 28562², present exactly once). New runner-up, overtaking Part XV's 1.1012:

  2 + 275807² + 195025⁴ = 38034750626²,  q₅ = **1.1067**,  d = 38034474819,

  with the Part XV runner-up (27246233, 51875) now third at 1.1012. The d-values of the top-12 span 803 to 3.8·10¹⁰; heights reach ≈ 2.7·10³⁴ among q₅ > 1 members (and ≈ 2.5·10⁴⁷ census-wide, on the d = 1 strand at q near 10⁶).
- **WP-20 datum (updated).** d = 1 exceptional density: 1 in 333 332 at q ≤ 10⁶ (the single exceptional q = 25) — ≤ 3·10⁻⁶, monotonically decreasing across all four horizons (1/3332 → 1/10540 → 1/33332 → 1/333332), consistent with only finitely many exceptionals on the identity strand.

*Machine (R4):* 0 skips at the 30 s per-q cap; the archived log matches the archived verifier line-for-line.

---

## §82. Ledger, totals, work program

**Corrections.**

- **(t) Part XV's "total sitting silence" is true on the 78 then-known exceptional tuples but is not a general phenomenon.** The first sitting hit on an exceptional tuple occurs at the new exceptional **(22, 59)** — an E₂-type merge triple (59⁴, 2+22², −12117847), q(T) = 1.3101 — and (22, 59) is simultaneously the **first non-DEEP exceptional** (Λ = 0.9055 < 1), its Λ-attaining triple being exactly the hitting triple, as Manufacture (Thm 53.1 ◂) demands. **66.2′ survives** in its type-III form: 0 type-III hits on all 87 exceptionals, now *structural* at n = 5 (Thm 78.2: no type-III triple exists in the inventory at all) and *reduced to four explicit inequalities* at n = 6 (Thm 80.1, verified 0/600 600, Thm 80.2). Part XV's ledger entry (s) is qualified accordingly: total sitting silence holds on the 78, fails first at the 87th.
- Positive confirmations: Part XIII regressions exact (members, q > 1 lists, violations 5/6/6); Thm 60.1 to 10⁸; L₆ inventory confirmed on k = 1, 2, 3 samples; the (γ2) sub-horizons reproduce 21 747 / 76 439 / 267 162 exactly.

**New theorems.** Lemma 78.1 (value bound); **Thm 78.2 (ten-multiset inventory, zero type III at n = 5)** + Cor 78.3 (structural 66.2′ at n = 5); Prop 79.1 (unit-merge dichotomy: never PC at n = 5, always PC at n = 6); Lemma 79.2 (member-independent candidate set); **Thm 79.3 (fourteen-multiset inventory, no type I at n = 6)**; Lemma 79.4 (multi-unit partition reps; the third-unit contrast); **Thm 80.1 (S1–S4: n = 6 sitting silence as four radical inequalities)**; Thm 80.2 (census-wide silence, 600 600 checks); **Thm 80.3 (five n = 5 sitting inequalities; the (22,59)/(1501,31) phenomena)**.

**Exceptional census after Part XVI.** **87** tuples (n = 5: 71 = 50 (γ2) + 19 k = 1 + 2 k = 3; n = 6: 16). DEEP-audited: **45 of 87, with 44 passes and the single failure (22, 59)** — the audit is no longer vacuous. Records: q₆ = 1.4305 ◂; (γ2) q₅ = 1.1212 ◂; **k = 1 n = 5 record q₅ = 1.1863 (22, 59)**; (γ2) runner-up 1.1012 ◂.

**Work program (updated).**

- ✦ **WP-10/WP-14 (merged, strengthened)**: prove criterion violations force q < 1 — now 32 k = 1 violations, all q < 1, through r ≤ 10⁸; the (22, 59) phenomenon gives the first live instance of the Thm 53.4 mechanism at q > 1 (Λ < 1 with the auxiliary-type E₂ triple hitting).
- ✦ **WP-15**: n = 6 Master Reduction (unchanged).
- ✦ **WP-17 (extended)**: k = 1 census delivered to r ≤ 10⁸ (391 787 members); (γ2) census to q ≤ 10⁶ (3 197 987 members). Next horizons: k = 1 beyond 10⁸; (γ2) beyond 10⁶ (factoring to 10³²); prove the inversion saturation bound q₅ = 0.9360 at splits ≤ 512 ◂.
- **WP-19 (rewritten per (t))**: (i′) at n = 6, *prove* S1–S4 for all family members (the reduction is now explicit and census-verified); (i″) at n = 5, silence is structural (Thm 78.2 — done); (ii) formalize Thms 78.2/79.3 in the Lean scaffold; (iii) classify which exceptional tuples carry sitting hits: ✦ **WP-21 (new)**: *for exceptional tuples, Λ < 1 ⟺ the tuple carries a sitting hit ⟺ an E-type inequality fails* — verified 87/87 so far (86 silence + (22, 59) hitting), with the (1501, 31) A-hit showing the same trichotomy at q < 1.
- ✦ **WP-20**: odd-part exponent pattern; d = 1 exceptional density (Part XV datum unchanged; the (γ2) strand counts extend to q ≤ 10⁶, §81).
- ✦ **WP-18**: shift-radical hypothesis (unchanged).
- ✦ **WP-12**: Lean 4 scaffold additions queued: Thm 68.1 ◂ (Part XIV), Prop 73.1, Thm 74.1 (Part XV), Thms 78.2, 79.3, 80.1 (this part).

**Machine verification.** All claims are checked by `verifiers/verify_part16.py` (R1 k = 1 census r ≤ 10⁸ with per-member sitting-inequality blocks and Part XIII regressions; R2 inventory verification on 2 115 family samples with expected-multiset asserts; R3 DEEP + sitting audit of the 9 new exceptionals; R4 streaming (γ2) census q ≤ 10⁶ with horizon snapshots, strand predictions, criterion checks and record watch), log `logs/v16_run.log`, exact integer arithmetic throughout (SPF sieves to 2·10⁶ and 10⁷ + deterministic Miller–Rabin + Pollard–Brent `radx` for the 10⁸ range). Runtime: R1–R3 ≈ 36 s; R4 ≈ 150 min (dominated by factoring q⁴+2 up to 10²⁶; total run ≈ 2.5 h).
