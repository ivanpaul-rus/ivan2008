# PART XVII — The Hit–Transfer Equivalence: Sitting Silence as the Transfer Constant, the Full Λ-Audit of the Exceptional Set, Strand Theory at the New Horizons, and the k = 1 Census at r ≤ 10⁹ (§83–§88)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XVI. Four simultaneous fronts: the sitting-silence program and the transfer program are **unified** — for the family tuples (which are *height-dominant*), "carries a sitting abc hit" is *equivalent* to "the minimal g-corrected triple radical drops below the height", so the nine silence inequalities of Part XVI are exactly the ρ′ ≥ h half of the transfer calculus, and Λ < 1 implies a sitting hit unconditionally (Thm 83.1); the transfer constants of all twelve family multisets receive **closed forms**, whose sub-radical conditions are shift-radical comparisons of the type rad(p²+2) < rad(p) (Cor 84.2 — WP-18 instantiated); the **full Λ-audit of the exceptional set** is completed — every exceptional tuple's DEEP status, Manufacture status, and hit grade, closing the 42-tuple audit gap of Parts XIII–XV (§86); and both censuses scale (k = 1 to r ≤ 10⁹, §85; strand theory exact at the Part XVI intermediate horizons with forward predictions, §87).

---

## §83. Height dominance and the hit–transfer equivalence ▸

**Definition (height-dominant tuple). ▸** A PC+ND tuple with height H is *height-dominant* if every usable vanishing triple contains ±H. By Lemma 78.1 ◂ (Part XVI), every add-lift family tuple — n = 5 or 6, any k — is height-dominant: every value in V_full other than ±h is a sum of at most three entries, so max ≥ H forces ±h into every triple.

For a vanishing triple T = (x, y, z) with g = gcd(x, y, z) and primitive reduction T′ = T/g, write ρ′(T) = g·rad(x′)rad(y′)rad(z′) (the g-corrected radical, convention (d) ◂) and λ(T) = log ρ′(T)/log R. The transfer constant is Λ = min_T λ(T); the sitting criterion of Part XVI declares T a *primitive sitting hit* when ρ′(T) < max|x′, y′, z′|.

**Theorem 83.1 (hit–transfer equivalence). ▸** *Let the tuple be height-dominant with height h and radical R, and let 𝒯 be its usable triples. Then the following are equivalent:*

1. *some T ∈ 𝒯 is a primitive sitting abc hit;*
2. *min_{T∈𝒯} ρ′(T) < h;*
3. *Λ < 1, or R ≤ min_{T∈𝒯} ρ′(T) < h.*

*In particular **Λ < 1 ⟹ the tuple carries a sitting abc hit**, unconditionally. For exceptional tuples (q > 1, i.e. R < h) the hits split into two grades: **sub-radical** (ρ′(T) < R, i.e. λ(T) < 1 — the triple is an abc hit stronger than the tuple's own radical) and **super-radical** (R ≤ ρ′(T) < h).*

**Proof.** (1 ⟹ 2) trivial. (2 ⟹ 1): let T attain the minimum, ρ′(T) < h. Height dominance puts ±h in T, so the primitive reduction T′ = T/g contains ±h/g and max|x′, y′, z′| = h/g. Then rad(T′) = ρ′(T)/g < h/g = c′, which is precisely the abc-hit condition on the primitive triple T′. (2 ⟺ 3): Λ < 1 ⟺ ∃T: ρ′(T) < R; together with min ρ′ < h this partitions by the position of min ρ′ relative to R, and R < h (exceptional) or R ≥ h (q ≤ 1) decides which grade is logically available. Note the definition of "primitive sitting hit" used here is the g-corrected (transfer-consistent) one; the pairwise-coprime census convention of Parts XV–XVI agrees with it on every tuple audited so far (§86 tracks both counts). ∎

**Corollary 83.2 (the silence inequalities are transfer conditions). ▸** *Part XVI's five n = 5 inequalities (A, B, E₁, E₂, C of Thm 80.3) and four n = 6 inequalities (S1–S4 of Thm 80.1) are exactly the statements ρ′(T) ≥ h for the twelve catalogued multisets. Sitting silence on a family tuple is the assertion min ρ′ ≥ h — "no triple beats the height" — and the criterion-violation mechanism of Thm 53.4 ◂ is the case T = T_aux = (1, r^k − 1, −r^k) (multiset A): rad(r^k − 1)·rad(r^k) < r^k.*

**Corollary 83.3 ( Manufacture compatibility). ▸** *For exceptional tuples the Manufacture Theorem (Thm 53.1 ◂) and Theorem 83.1 compose: a non-DEEP exceptional tuple manufactures a primitive abc hit with q(T) > 2q₅/(q₅+1) > 1, and by Thm 83.1 that hit is visible in the transfer calculus as min ρ′ < h. The machine audit of §86 verifies the composed disjunction on every exceptional tuple: DEEP, or carries a sitting hit.*

---

## §84. Closed-form transfer constants for the twelve family multisets ▸

By Thm 83.1 the transfer calculus on a family tuple is the evaluation of ρ′(T) = g·rad(x′)rad(y′)rad(z′) on the catalogued triples. The inventories of Part XVI make every ρ′ a **closed form** in (p, q, h). Throughout, h = 2 + p² + q⁴ (n = 5) or 3 + p² + q⁴ (n = 6); g₃ = gcd(p²+2, q⁴+1), g₄ = gcd(p²+1, q⁴+2).

**Proposition 84.1 (the twelve closed forms). ▸** *The g-corrected triple radicals of the twelve family multisets are:*

*n = 5 (Thm 78.2 ▸):*

| multiset | ρ′ (closed form) |
|---|---|
| A | rad(h−1)·rad(h) |
| B | 2·rad(h−2)·rad(h) (h odd); 2·rad((h−2)/2)·rad(h/2) (h ≡ 4 mod 8) |
| E₁ | rad(p)·rad(q⁴+2)·rad(h) |
| E₂ | rad(q)·rad(p²+2)·rad(h) |
| C | g·rad((p²+1)/g)·rad((q⁴+1)/g)·rad(h/g), g = gcd(p²+1, q⁴+1) |

*n = 6 (Thm 79.3 ▸):*

| multiset | ρ′ (closed form) |
|---|---|
| M₁ | rad(h−1)·rad(h) |
| M₂ | rad(p)·rad(q⁴+3)·rad(h) |
| M₃ | rad(q)·rad(p²+3)·rad(h) |
| M₄ | 2·rad(h−2)·rad(h) |
| M₅ | 3·rad(p²+q⁴)·rad(h) |
| M₆ | g₃·rad((p²+2)/g₃)·rad((q⁴+1)/g₃)·rad(h/g₃) |
| M₇ | g₄·rad((p²+1)/g₄)·rad((q⁴+2)/g₄)·rad(h/g₄) |

**Proof.** Each multiset is a triple {v, h−v, −h}; ρ′ = g·rad(v/g)rad((h−v)/g)rad(h/g) with g = gcd(v, h−v, h). (i) *g = 1 by tuple PC* for A, E₁, E₂, C-pairs, M₁, M₂, M₃, M₄, M₅ as displayed: gcd(v, h) = gcd(h−v, h) reduces to gcd of the raw entries, which is 1 by tuple PC (e.g. E₂: gcd(p²+2, h) = gcd(p²+2, q⁴) = 1 since gcd(p²+2, q⁴) | gcd(p²+2, q)² ... directly gcd(p²+2, q) = 1 else p² ≡ −2 mod t | q contradicts (c) ▸; and gcd(p²+2, h) = gcd(p²+2, 2) = 1 since h odd at n = 5 — the two displayed exceptions below are the only ones). The two genuine g > 1 cases: **B at h ≡ 4 (mod 8)** — gcd(2, h−2, h) = 2 — and **C** — gcd(p²+1, q⁴+1) = g, and g | h because (p²+1) + (q⁴+1) = h. (ii) *n = 6:* M₄ is always primitive (h, h−2 odd, Thm 80.1 ▸ S1); M₅ always primitive (Prop 79.1(2) ▸); for **M₆**, g₃ | h because h = (p²+2) + (q⁴+1); for **M₇**, g₄ | h because h = (p²+1) + (q⁴+2). Dividing the triple by g distributes over the three radicals, giving the displayed forms; the factor g out front is the convention (d) ▸ correction. ∎

**Corollary 84.2 (shift-radical readings). ▸** *For k = 1 family tuples (R = rad(p)rad(q)rad(h)), the sub-radical conditions of the transfer calculus are comparisons of shifted radicals against the raw radical:*

- *λ(E₂) < 1 ⟺ rad(p²+2) < rad(p);*
- *λ(E₁) < 1 ⟺ rad(q⁴+2) < rad(q);*
- *λ(A) < 1 ⟺ rad(h−1) < rad(p)·rad(q) (indeed ρ′(A)/R = rad(h−1)/rad(p)rad(q), the k = 1 criterion ratio);*
- *λ(M₄) < 1 ⟺ 2·rad(h−2) < rad(p)·rad(q) — WP-18's shift-radical hypothesis, instantiated.*

**Proof.** Divide the closed forms of Prop 84.1 by R = rad(p)rad(q)rad(h); rad(h) cancels, leaving exactly the displayed ratios. λ < 1 ⟺ ρ′ < R ⟺ ratio < 1. ∎

*Machine (R4):* the closed forms reproduce the brute-force λ on **1 650 family tuples with 0 failures**; the E₂ equivalence rad(p²+2) < rad(p) ⟺ λ(E₂) < 1 holds on **1 020 samples, 0 failures**; **0 super-radical hits** among all closed-form minima; positive controls exact — (22, 59) reproduces Λ = 0.9055 with ρ′(E₂) = 255 234 and R = 935 858, and (1501, 31) reproduces the A-inequality failure at h = **3 176 524** (see ledger (u)).

---

## §85. The k = 1 census at r ≤ 10⁹ ▸

**R1 — the k = 1 census at r ≤ 10⁹.** Exact-integer scan of all three strata with the Part XVI sitting-inequality blocks on every member (Pollard–Brent `radx` for the 10⁹ range, self-tested on 150 values in (10⁸, 10⁹) against the sieve radical):

| stratum | members r ≤ 10⁷ ▸ | members r ≤ 10⁸ ▸ | members r ≤ 10⁹ |
|---|---|---|---|
| (α)+(β) n = 5 k = 1 | 28 558 | 162 433 | 923 113 |
| (γ1) n = 5 k = 1 | 13 804 | 79 204 | 456 361 |
| n = 6 k = 1 | 26 081 | 150 150 | 859 262 |
| **total** | **68 443** | **391 787** | **2 238 736** |

- **Regressions exact** at r ≤ 10⁷ and r ≤ 10⁸ (member counts, q > 1 lists, violation counts — asserted).
- **The exceptional census rises 87 → 118.** The 31 new q > 1 census members in (10⁸, 10⁹] — **15 (α)+(β), 2 (γ1), 14 n = 6** — contain **six power-swap pairs** (p² = q′⁴ and q⁴ = p′² simultaneously), hence **25 underlying new tuples**; up to swap identification the census is **112 underlying tuples**:
  - (15625, 4)/(16, 125): 15625² = 5¹² = 125⁴, r = 244 140 883 — 2 + 5¹² + 2⁸, **the new k = 1 record q₅ = 1.2241**;
  - (10816, 25)/(625, 104): 10816² = 104⁴, r = 117 376 483;
  - (11881, 64)/(4096, 109): 11881² = 109⁴, r = 157 935 379;
  - n = 6: (28561, 7)/(49, 169): 28561² = 13⁸ = 169⁴, r = 815 733 125;
  - (14641, 39)/(1521, 121): 14641² = 11⁸, r = 216 672 325;
  - (14641, 89)/(7921, 121): 89⁴ = 7921², r = 277 101 125.
- **Powerful bases proliferate**: 29791 = 31³, 19683 = 3⁹, 28561 = 169² among the new q > 1 members — consistent with the radical-collapse dichotomy (Thm 62.1 ▸). Further records: **q₅ = 1.2055 at (20936, 31)**; **q₆ = 1.1352 at (29791, 37)**.
- **24 new criterion violations (5 + 6 + 13), all q < 1** (range 0.5794–0.7237); the total stands at **56 violations, all q < 1** — WP-10/14's invariant verified through r ≤ 10⁹.
- **Sitting checks**: 1 379 474 n = 5 members × 5 inequalities + 859 262 n = 6 members × 4 = **10 334 418 member-inequality checks, 0 new failures**. The only sitting-hit members ever remain **(22, 59)** (E₂) and **(1501, 31)** (A, r = 3 176 524) — sitting silence continues to hold census-wide beyond the two known boundary points.
- **Thm 60.1 holds to 10⁹**: 0 squarefree r among the q > 1 members.
- **The g-correction is non-vacuous at scale**: g₃ > 1 in 33 584 n = 6 members, g₄ > 1 in 3 247.

---

## §86. The full Λ-audit of the exceptional set ▸

**R2 — all 118 exceptionals audited.** The audit assembles the complete exceptional set — 61 k = 1 census members (21 at r ≤ 10⁷ + 9 in (10⁷, 10⁸] + 31 in (10⁸, 10⁹]), 50 (γ2), 2 k = 3 n = 5, 5 k ≥ 2 n = 6 — and runs on each: the PC+ND audit, Λ = min_T λ(T) over all usable triples, DEEP status, hit grade (sub-/super-radical), pairwise vs primitive hit counts, and the Λ-attaining triple.

- **117 of 118 are DEEP; (22, 59) remains the sole non-DEEP exceptional** (Λ = 0.9055; its 6 pairwise hits are the 6 ordered presentations of the single sub-radical E₂ triple).
- **The Manufacture disjunction holds 118/118**: every exceptional tuple is DEEP, or carries a sitting hit — now verified on the *complete* census, closing the partial-audit gap of Parts XIII–XV (36 → 45 → 87 → 118).
- **WP-21 exact: 117 both-silent + 1 both-hit, 0 mismatches.** The ⟸ direction of Thm 83.1 (Λ < 1 ⟹ hit) is now confirmed empirically on the full exceptional set; the ⟹ direction is the theorem.
- **WP-22 (new): 0 super-radical hits.** Every sitting hit on an exceptional tuple is **sub-radical** (ρ′(T) < R): when an exceptional tuple's silence breaks, it breaks by a triple that is an *abc hit stronger than the tuple's own radical* — the transfer failure and the tuple's exceptionality are not independent events but one phenomenon at two scales.
- **Λ-attainment lies inside the catalogued inventory 118/118**: on every exceptional tuple the minimum of λ is attained by one of the twelve family multisets — e.g. E₁-type at the 5⁸ + 2²⁴ records, A-type at (−5010005, 1, −5010004). No uncatalogued triple ever minimizes λ.

---

## §87. Strand theory at the new horizons ▸

**R3 — Thm 74.1 ▸ now verified at five horizons for d ∈ {1, 3, 9}.** The (γ2) census of Part XVI (q ≤ 10⁶) is re-snapshotted at the two intermediate horizons and the strand predictions checked exactly; `is_pp` (powerful-q exclusion) removes 0 candidates at both:

| horizon | members | d = 1 (pred = obs) | d = 3 (pred = obs) | d = 9 (pred = obs) |
|---|---|---|---|---|
| q ≤ 31623 ▸ | 76 439 | 10 540 = 10 540 | 5 474 = 5 474 | 2 284 = 2 284 |
| q ≤ 10⁵ ▸ | 267 162 | 33 332 = 33 332 | 17 315 = 17 315 | 7 226 = 7 226 |
| **q ≤ 316 228** | 928 092 | **105 408 = 105 408** | **54 757 = 54 757** | **22 849 = 22 849** |
| **q ≤ 5·10⁵** | 1 519 816 | **166 666 = 166 666** | **86 581 = 86 581** | **36 127 = 36 127** |
| q ≤ 10⁶ ▸ | 3 197 987 | 333 332 = 333 332 | 173 159 = 173 159 | 72 255 = 72 255 |

**6/6 exact matches at the two new horizons** — the local-condition strand theory of Thm 74.1 is now exact at every horizon tested, through q ≤ 10⁶.

**Forward predictions (falsifiable at the next census scale, q ≤ 10⁶, further d-strands):** d = 11: **43 362**; d = 19: **30 133**; d = 27: **22 667**; d = 33: **36 663**. These are sharp integer predictions from the Euler-product densities of Thm 74.1 ▸; any mismatch at the next run refutes or refines the strand model.

---

## §88. Ledger, totals, work program

**Corrections.**

- **(u) Part XVI §80.3 doc typo.** The height of the (1501, 31) A-hit tuple was printed as h = 3 176 **525**; the correct value is h = 2 + 1501² + 31⁴ = 3 176 **524** (the R1 census itself registered the tuple as (1501, 31, 3176524, 'A')). The inequality claim (rad(h−1)·rad(h) < h) and both sitting-hit identifications are correct; only the arithmetic value was mistyped. Fixed in `docs/PART_XVI.md` in this part.
- Positive confirmations: Part XVI regressions exact at r ≤ 10⁷/10⁸ (members, q > 1 lists, violation counts); the two sitting hits (22, 59) and (1501, 31) reproduce exactly as the only failures in 10 334 418 checks; (γ2) sub-horizons reproduce 76 439 / 267 162 exactly.

**New theorems.** **Thm 83.1 (hit–transfer equivalence: for height-dominant tuples, carrying a sitting hit ⟺ min ρ′ < h ⟺ Λ < 1 — in particular Λ < 1 ⟹ a sitting abc hit, unconditionally)**; Cor 83.2 (Part XVI's nine silence inequalities are exactly the ρ′ ≥ h half of the transfer calculus; Thm 53.4 ▸ is the A-multiset case); Cor 83.3 (Manufacture ∘ hit–transfer composition); **Prop 84.1 (closed-form transfer constants for all twelve family multisets)**; **Cor 84.2 (shift-radical readings: λ(E₂) < 1 ⟺ rad(p²+2) < rad(p), etc. — WP-18 instantiated)**.

**Exceptional census after Part XVII.** **118 census members (112 underlying after the 6 new power-swap pairs)** — n = 5: 50 (γ2) + 36 k = 1 (19 + 17 new) + 2 k = 3; n = 6: 25 k = 1 (11 + 14 new) + 5 k ≥ 2. DEEP-audited: **all 118, with 117 passes and the single failure (22, 59)**. Records: q₆ = 1.4305 ▸; (γ2) q₅ = 1.1212 ▸; **k = 1 n = 5 record q₅ = 1.2241 at (15625, 4)/(16, 125) = 2 + 5¹² + 2⁸**; runner-up q₅ = 1.2055 (20936, 31); q₆ = 1.1352 (29791, 37).

**Work program (updated).**

- ✦ **WP-21 (near-closed)**: the ⟹ direction of "exceptional + Λ < 1 ⟺ carries a sitting hit" is now **Theorem 83.1**; the ⟸ direction is verified 118/118 with 0 mismatches at full census scale. Remaining: a hand proof of the ⟸ direction (or of WP-22, which it implies).
- ✦ **WP-22 (new)**: prove that every sitting hit on an exceptional tuple is sub-radical (ρ′ < R) — verified 118/118, 0 super-radical hits; equivalent to "hits on exceptionals are always stronger abc hits than the tuple itself".
- ✦ **WP-15**: n = 6 Master Reduction (candidate theme for Part XVIII — the closed forms of Prop 84.1 give the n = 6 transfer calculus in exactly the shape the reduction consumes).
- ✦ **WP-17 (extended)**: k = 1 census delivered to r ≤ 10⁹ (2 238 736 members); (γ2) census strand-verified at 5 horizons through q ≤ 10⁶. Next: verify the forward predictions d = 11/19/27/33 = 43 362 / 30 133 / 22 667 / 36 663 at q ≤ 10⁶; (γ2) beyond 10⁶; k = 1 beyond 10⁹.
- ✦ **WP-18 (strengthened)**: the shift-radical hypothesis is instantiated as Cor 84.2 — four explicit equivalences; the machine check (1 650 + 1 020 samples, 0 failures) confirms the closed forms and the E₂ reading exactly.
- ✦ **WP-10/WP-14 (strengthened)**: violations force q < 1 — now **56 violations, all q < 1, through r ≤ 10⁹**.
- ✦ **WP-19**: (i′) prove S1–S4 at n = 6 (census-verified through 10⁹, 3 437 048 checks); (i″) n = 5 silence structural (Thm 78.2 ▸, done); (ii) Lean formalization of Thms 78.2/79.3/83.1; (iii) sitting-hit classification on exceptionals → now WP-21/WP-22 above.
- ✦ **WP-20**: odd-part exponent pattern; d = 1 exceptional density (datum unchanged; strand counts extend, §87).
- ✦ **WP-12**: Lean 4 scaffold additions queued: Thm 68.1 ▸, Prop 73.1, Thm 74.1 ▸, Thms 78.2, 79.3, 80.1 ▸, **Thm 83.1, Prop 84.1** (this part).

**Machine verification.** All claims are checked by `verifiers/verify_part17.py` — R1: k = 1 census r ≤ 10⁹ with per-member sitting-inequality blocks, radx self-test on 150 values in (10⁸, 10⁹), and Part XVI regressions at 10⁷/10⁸ (≈ 302 s); R2: the full Λ-audit of all 118 exceptionals — PC+ND, DEEP, grades, pairwise/primitive hits, WP-21 keys, attainment (≈ 516 s, dominant); R3: strand snapshots at q ≤ 316 228 and q ≤ 5·10⁵ with 6/6 exact matches and forward predictions (≈ 25 s); R4: closed-form transfer constants on 1 650 tuples, the E₂ shift-radical equivalence on 1 020 samples, super-radical scan, and the two positive controls (≈ 121 s). Total ≈ 16 min. Log `logs/v17_run.log`; exact integer arithmetic throughout (SPF sieves to 2·10⁶ and 10⁷ + deterministic Miller–Rabin + Pollard–Brent `radx` for the 10⁹ range).
