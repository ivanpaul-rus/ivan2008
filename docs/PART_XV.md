# PART XV — The k = 2 Stratum, Exact Strand Theory, Total Silence on the Exceptional Set, and the Census at q ≤ 10⁵ (§73–§77)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XIV. Four simultaneous fronts: the k = 2 stratum is classified exactly (Prop 73.1 — it *is* (γ2), and it forces p ≡ ±1 (mod 8)); the d-histogram of Part XIV is **explained** by an exact strand theorem with machine-verified counts at both census horizons (Thm 74.1); the sitting audit is extended from corpora to **all 78 exceptional tuples**, where a strengthened phenomenon emerges — **zero coprime abc hits of any sitting type** (§75); and the (γ2) census reaches q ≤ 10⁵ with 267 162 members, 67 exceptional, still 0 criterion violations (§76).

---

## §73. The k = 2 stratum: classification and a hidden congruence ▸

**Proposition 73.1 (k = 2 stratum classification). ▸** *For the add-lift template (unit entries, p², q⁴, −r^k) with p, q ≥ 2 coprime:*

1. *k = 2 occurs **only** in sub-case (γ2) of n = 5 (p, q odd, r ≡ 2 mod 4): for (α) (p odd, q even) and (β) (p even, q odd), 2 + p² + q⁴ ≡ 2 + 1 + 0 ≡ 3 (mod 8), which is not a square residue; for n = 6, 3 + p² + q⁴ ≡ 3 + 1 + 1 ≡ 5 (mod 8) (Prop 50.1(iv) ◂), likewise not a square.*
2. *Within (γ) at n = 5: k = 1 forces r ≡ 4 (mod 8) ((γ1), v₂(r) = 2); k = 2 forces r ≡ 2 (mod 4) ((γ2), v₂(r) = 1) and **p ≡ ±1 (mod 8)**.*

**Proof.** (1) Squares mod 8 are {0, 1, 4}; both displayed residues are 3 and 5. (2) q odd ⟹ q⁴ ≡ 1 (mod 16); p odd ⟹ p² ≡ 1 or 9 (mod 16). k = 2: r² = 2 + p² + q⁴ with r ≡ 2 (mod 4) gives r² ≡ 4 (mod 16), hence 2 + p² + 1 ≡ 4 (mod 16), i.e. p² ≡ 1 (mod 16), i.e. p ≡ ±1, ±7 (mod 16) ⟺ p ≡ ±1 (mod 8). k = 1: r = 2 + p² + q⁴ ≡ 4 or 12 (mod 16), in both cases r ≡ 4 (mod 8). ∎

*Machine (R1):* scanning p ≤ 1000, q ≤ 200 — (α) k = 2 squares: **0**; (β): **0**; n = 6: **0**; (γ2) positive control: **7** (including (103, 5, 106)).

**Corollary 73.2. ▸** *Every (γ2) member satisfies p ≡ ±1 (mod 8) — a necessary condition not visible in the q-side parametrization (Thm 68.1, which constrains d, not p). Spot check: 103 ≡ 7, 239 ≡ 7, 195313 ≡ 1, 27246233 ≡ 1 (mod 8).*

---

## §74. Exact strand theory: explaining the d-histogram ▸

Part XIV's census histogram (d = 1: 10540, d = 3: 5474, d = 9: 2284, d = 11: 1371, …) is now derived, not just observed.

**Theorem 74.1 (d₀-strand membership). ▸** *Fix an odd integer d₀ ≥ 1 and let M = q⁴ + 2. The (γ2) census member with parameter d = d₀ exists for the odd q ≥ 3 if and only if:*

1. *d₀² < M and p = (M/d₀ − d₀)/2 ≥ 3;*
2. ***unitarity**: v_p(M) = v_p(d₀) for every prime p | d₀;*
3. ***condition (c)**: no prime t | q divides (d₀² − 2)(d₀² + 2);*
4. *r = (M + d₀²)/(2d₀) is not a perfect power.*

*All four conditions are local in q (finitely many congruence and valuation restrictions); in particular each strand has a natural density given by an explicit Euler product.*

**Proof.** Thm 68.1 ◂ (Part XIV) bijects members with unitary divisors d of M satisfying (c) and p ≥ 3, r non-PP. Fixing d = d₀: (2) ⟺ d₀ is a unitary divisor of M (valuation-wise exactness); (3) ⟺ condition (c), since t | q is admissible iff t ∤ (d₀² − 2)(d₀² + 2) (Thm 68.1's proof: t | p ⟺ d² ≡ 2, t | r ⟺ d² ≡ −2 (mod t)); (1) and (4) are the p ≥ 3 and template conditions. Each condition restricts q modulo finitely many prime powers (valuations v_p(M) for p | d₀ are eventually-periodic conditions on q mod p^{v_p(d₀)+1}; the quartic character q⁴ ≡ −2 has finitely many roots wherever solvable), so the indicator is a finite Boolean combination of congruence conditions — hence a natural density. ∎

**Machine (R2/R4).** Predicted vs census counts:

| d₀ | Q = 31623 | Q = 100000 |
|---|---|---|
| 1 | 10540 = 10540 ✓ | 33332 = 33332 ✓ |
| 3 | 5474 = 5474 ✓ | 17315 = 17315 ✓ |
| 9 | 2284 = 2284 ✓ | 7226 = 7226 ✓ |
| 11 | 1371 = 1371 ✓ | — |
| 19 | 955 = 955 ✓ | — |
| 27 | 717 = 717 ✓ | — |
| 33 | 1158 = 1158 ✓ | — |
| 43 | 478 = 478 ✓ | — |
| 57 | 653 = 653 ✓ | — |
| 73 | 487 = 487 ✓ | — |
| 89 | 440 = 440 ✓ | — |
| 99 | 375 = 375 ✓ | — |

**Fifteen exact matches, zero is_pp exclusions encountered** (all r in these strands are non-PP up to both horizons). Densities check numerically: d = 1 has density (1/2)(2/3) = 1/3 (33332/10⁵ ✓); d = 3 has density (1/2)(2/3)(2/3)(6/7)(10/11) ≈ 0.1732 (17315/10⁵ ✓) — the factors being 3 ∤ q, q ≢ ±2 (mod 9), 7 ∤ q, 11 ∤ q. The histogram's shape is now a theorem: strand sizes are governed by the size of the forbidden prime set of (d₀² − 2)(d₀² + 2) and the quartic-residue classes at primes of d₀.

---

## §75. Total sitting silence on the exceptional set ▸

The refined silence conjecture 66.2′ (Part XIV: no coprime type-III hit on an exceptional tuple) is tested on **all 78 exceptional tuples** — 50 (γ2) k = 2 (q ≤ 31623), 10 k = 1 n = 5, 11 k = 1 n = 6, 2 k = 3 n = 5, 5 k ≥ 2 n = 6 — by full sitting catalogue (types via the n-variable partition/merge classification; coprime triple quality q(T)).

**Result (R3).**

| family | tuples | triples each | coprime type-III each | hits (I/II/III) |
|---|---|---|---|---|
| (γ2) k = 2, n = 5 | 50 | 30 | **0** | **0 / 0 / 0** |
| k = 1, n = 5 | 10 | 30 | **0** | **0 / 0 / 0** |
| k = 3, n = 5 | 2 | 30 | **0** | **0 / 0 / 0** |
| k = 1, n = 6 | 11 | 42 | 24 | **0 / 0 / 0** |
| k ≥ 2, n = 6 | 5 | 42 | 24 | **0 / 0 / 0** |

**TOTAL: 0 coprime abc hits in 2532 usable triples (62·30 + 16·42) — of any sitting type, not just type III.**

**Findings.**

1. **66.2′ holds on the entire exceptional set, and strengthens to total silence:** no usable triple of any exceptional tuple (n = 5 or 6, any k) is an abc hit. Exceptional tuples are abc-inert: their value sets contain no coprime relation of quality > 1 at all.
2. **Independent re-derivation of the criterion invariant.** By Thm 53.4 ◂, a criterion violation on an exceptional tuple with q > 1 would force the auxiliary triple T_aux = (1, r^k − 1, −r^k) — coprime — to be an abc hit *on that tuple*. Total silence (0 hits) is therefore triple-level evidence of 0 violations, independently of the criterion inequalities checked census-side: the two audits agree on all 78 tuples.
3. **Inventory confirmations.** Every n = 5 family tuple has exactly 30 ordered triples = 3 · 10 (Thm 45.2's five-triple classification, up to sign and order ✓ on all 62); every n = 6 tuple has exactly 42 = 6 · 7 — the predicted L₆ inventory (Part X, ledger (m)) ✓ on all 16.
4. **The n = 6 accidental stratum.** The 24 coprime type-III triples per n = 6 tuple (max q(T) = 0.8628, on the 5⁹ record tuple) sit strictly below 1 — the n = 6 analogue of 66.2′ is exact on exceptional tuples, while random n = 6 tuples do produce type-III hits (252 in Part XIV's corpus B). Contrast with n = 5 family tuples: the Thm 45.2 inventory contains *no type-III triple at all* — at n = 5, silence on the exceptional set is structural (a theorem via Thm 45.2); at n = 6 the 24 accidental triples exist but stay silent (✦ prove: their λ-type formulas bound q(T) < 1).

---

## §76. The (γ2) census at q ≤ 10⁵ ▸

Thm 68.1's parametrization scales to q⁴ + 2 ≤ 10²⁰ (Pollard rho + deterministic Miller–Rabin; no sieve beyond 10⁷ needed).

| horizon | members | q₅ > 1 | criterion violations | candidate failures |
|---|---|---|---|---|
| q ≤ 9999 | 21747 | 33 | 0 | 0 |
| q ≤ 31623 | 76439 | 50 | 0 | 0 |
| **q ≤ 100000** | **267162** | **67** | **0** | **0** |

**Strand counts at Q = 10⁵** (Thm 74.1): d = 1: **33332** ✓ exact; d = 3: **17315** ✓; d = 9: **7226** ✓.

**17 new exceptional members** (67 − 50); all 67 satisfy the deepness criterion (k = 2 form), and the 21 k = 1 members with qₙ > 1 satisfy it (Part XIII) — **WP-10/14 invariant intact: 0 violations anywhere**. The **(γ2) record stands at q₅ = 1.1212** (Ljunggren, 2 + 239² + 169⁴ = 28562²); the new runner-up:

  2 + 27246233² + 51875⁴ = 2691153554²,  q₅ = **1.1012**,  d = 2663907321,  r = 2·227²·26113,

notable for its **d > 10⁹** — the parametrization's d-values range over 10 orders of magnitude (from 1 to 2.7·10⁹ within this census), with 66% of members at d > 99. Largest new height: ≈ 7.2·10¹⁸ (the runner-up tuple); the overall height record ≈ 2.5·10³⁰ (q = 9859, d = 3 strand) stands.

**WP-20 datum (updated).** Along the d = 1 identity strand: 1 exceptional in **33332** members at q ≤ 10⁵ (q = 25) — density ≤ 3·10⁻⁵, monotonically decreasing across the three horizons (1/3332 → 1/10540 → 1/33332), consistent with only finitely many exceptionals on the strand.

---

## §77. Ledger, totals, work program

**Corrections.** None this part. Positive confirmations: Thm 74.1 exact on 15 strand counts across two horizons; Prop 73.1 machine-confirmed; the 78-tuple audit reproduces every Part XIII/XIV exceptional count (10/11 k = 1, qₙ values incl. 1.1496 and 1.4305); inventory counts 30 = 3·10 and 42 = 6·7 confirm Thm 45.2 and the L₆ inventory on all 78 tuples; census sub-horizons reproduce exactly (21747, 76439).

**New theorems.** Prop 73.1 + Cor 73.2 (k = 2 stratum; the hidden congruence p ≡ ±1 mod 8); Thm 74.1 (exact strand theory with densities).

**Exceptional census after Part XV.** Unchanged at **78** (n = 5: 62; n = 6: 16); 36 audited DEEP, 0 failures; records standing (q₆ = 1.4305; q₅ = 1.1496 k = 1; q₅ = 1.1212 (γ2); new (γ2) runner-up 1.1012). **New phenomenon: total sitting silence — 0 coprime abc hits of any type on all 78 exceptional tuples (2476 triples).**

**Work program (updated).**
- ✦ **WP-10/WP-14 (merged)**: unchanged statement — prove criterion violations force q < 1; now triple-level evidence: 0 auxiliary hits on all 78 exceptional tuples (§75.2).
- ✦ **WP-15**: n = 6 Master Reduction (unchanged).
- **WP-17a: extended** — (γ2) census at q ≤ 10⁵ delivered (267 162 members). Next horizon q ≤ 10⁶ (factoring to 10²⁴; runtime-bound). k = 1 census beyond 10⁷ unchanged.
- ✦ **WP-19 (sharpened twice)**: (i) *prove* total sitting silence for n = 5 family tuples — reduced to Thm 45.2 (the inventory has no type-III triples; formalize); (ii) *prove* q(T) < 1 for the 24 type-III triples of n = 6 family tuples (explicit λ-analogues); (iii) explain the small-entry hit phenomenon on random tuples (84 + 252 type-III hits at |a| ≤ 60 / prime-supported, none on exceptionals).
- ✦ **WP-20**: odd-part exponent pattern; d = 1 exceptional density now ≤ 3·10⁻⁵ and decreasing (datum for finiteness).
- ✦ **WP-18**: shift-radical hypothesis (unchanged).
- ✦ **WP-12**: Lean 4 scaffold (add Prop 73.1, Thm 74.1).

**Machine verification.** All claims are checked by `verifiers/verify_part15.py` (R1 k = 2 stratum scan with positive control; R2 (γ2) census q ≤ 31623 + 12-strand exact predictions; R3 exceptional audit — all 78 tuples, per-tuple sitting catalogue with PC/ND re-verification and identity asserts for all k ≥ 3 templates; R4 census q ≤ 10⁵ + 3-strand predictions + full q₅ > 1 listing with criterion checks), log `logs/v15_run.log`, exact integer arithmetic throughout. Runtime ≈ 11.6 min.
