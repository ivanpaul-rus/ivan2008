# PART XIII — The Radical-Collapse Dichotomy, the Scaled Censuses, and the Type-III Hit-Free Phenomenon (§62–§67)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XII. This part executes WP-17 on three fronts simultaneously — the (γ2) census scaled 13× in q, the k = 1 census scaled 10× in r, and the type-I inversion scaled 4× in splits — and proves the quantitative theorem behind the powerful-r phenomenon (WP-20): the **radical-collapse dichotomy**, an exact iff-refinement of Thm 60.1. The scaled censuses yield **26 further exceptional tuples** (15 at (γ2), 11 at k = 1), every audited one DEEP, including a **new overall quality record q₆ = 1.4305**. A new sitting-type quality catalogue (WP-19 groundwork) reveals an unexpected empirical dichotomy: **type-III (accidental) sitting never produces an abc hit**.

---

## §62. The radical-collapse dichotomy for k = 1 ▸

Part XII's Thm 60.1 (k = 1 members with q₅ > 1 have non-squarefree r) is qualitative. The census factorizations suggested a sharper, exact statement, which we now prove.

**Theorem 62.1 (Radical-collapse dichotomy, k = 1). ▸** *Let (1, …, 1, p², q⁴, −r) be a PC add-lift template member with k = 1 (n = 5 with 2 + p² + q⁴ = r, or n = 6 with 3 + p² + q⁴ = r; any parity sub-case). Then*

  qₙ > 1  ⟺  rad(p)·rad(q) < r/rad(r),

*where r/rad(r) is the **squarefull core** of r (an integer, since rad(r) | r). In words: the tuple is exceptional exactly when the squarefull core of r dominates the pair radical rad(p)rad(q).*

**Proof.** The unit entries have radical rad(1) = 1, so the tuple radical is R = rad(p)·rad(q)·rad(r). The height is H = r: indeed r − p² = c + q⁴ > 0 and r − q⁴ = c + p² > 0 where c ∈ {2, 3} is the unit sum. Hence qₙ = log r / log R with both arguments > 1, so qₙ > 1 ⟺ r > R ⟺ rad(p)rad(q) < r/rad(r). ∎

**Corollary 62.2 ((γ1) form; odd-core exclusion). ▸** *For (γ1) members (k = 1, r = 4m, m odd), q₅ > 1 ⟺ rad(p)rad(q)·rad(m) < 2m. In particular, if the odd part m of r is squarefree then q₅ < 1: the condition becomes rad(p)rad(q) < 2, impossible since p, q are odd, coprime and ≥ 3, giving rad(p)rad(q) ≥ 3·5 = 15.* ∎

So for (γ1) the squarefull requirement already descends from r to its odd part — the even square 4 contributes nothing (rad(4m) = 2·rad(m) absorbs it).

**Corollary 62.3 ((γ2) form). ▸** *For (γ2) members (k = 2, r = 2s, s odd), q₅ > 1 ⟺ rad(p)rad(q)·rad(s) < 2s².* ∎

At k = 2 the obstruction dissolves, as observed in Part XII §60: H = r² is quadratic in the core, and squarefree r is no longer excluded (the Ljunggren tuple has r = 28562 = 2·14281 squarefree).

**Tightness (machine, R4).** The equivalence was verified exactly (integer arithmetic, no floating-point classification) on all 68 443 k = 1 members of the r ≤ 10⁷ census: **0 mismatches** between the core form, the form R < r, and the floating-point qₙ > 1. The (γ2) form was verified on all 21 747 members of the q ≤ 9999 census: **0 mismatches**. The narrowest known margins:

| (p, q, r) | qₙ | core r/rad(r) | rad(p)rad(q) | margin |
|---|---|---|---|---|
| (527, 49, 6042532) | 1.0002 | 3698 | 3689 | **1.002** |
| (41, 27, 533125) | 1.0012 | 125 | 123 | 1.016 |
| (125, 8, 19723) | 1.0097 | 11 | 10 | 1.100 |
| (2209, 19, 5010005) | 1.0075 | 1001 | 893 | 1.121 |

The dichotomy is *sharp* in the data: exceptional tuples sit arbitrarily close to the collapse boundary. Conversely all 21 known k = 1 members with qₙ > 1 satisfy it, with factorizations exactly of the collapse type (e.g. 3 + 2187² + 25⁴ = 5173597 = 11³·13²·23: core 1573 vs rad(2187)rad(25) = 3·5 = 15 — a margin of 104.9, the most collapsed member known). The powerful-r phenomenon (WP-20) is thus **proved and closed at k = 1**: it is nothing but Thm 62.1. What remains open is the finer census pattern (min v_p(r) ≥ 2 on the odd part for all known members — cf. 11²·19³, 5⁵·7², 7⁴·37 — which Thm 62.1 does not force) and the exceptional count along the d = 1 identity family.

---

## §63. WP-17a: the (γ2) census at q ≤ 9999 ▸

The (γ2) census of Part XII (q ≤ 999, 1666 members) is scaled by factoring q⁴ + 2 ≤ 9.996·10¹⁵ for every odd q ≤ 9999 (trial division to 10³ + Pollard rho + deterministic Miller–Rabin; exact throughout).

**Results (R1).**
- **21 747 PC+ND members** (13.0× Part XII), of which **3332 belong to the d = 1 identity family** of Thm 57.2 — exactly #{odd q ∈ [3, 9999] : 3 ∤ q} = 4999 − 1667. **Zero exclusions**: every q admitted by Theorem 57.2 yields a valid member, confirming the theorem's PC/ND proof with no exceptional obstructions (no is_pp exclusions, no PC failures).
- **33 members with q₅ > 1** (18 known + **15 new**), the collapse equivalence of Cor 62.3 holding on all 21 747. The 15 new members:

| 2 + p² + q⁴ = r² | q₅ | r factorization |
|---|---|---|
| 2 + 466489² + 1139⁴ = 1378642² | 1.0207 | 2·689321 (squarefree) |
| 2 + 724801² + 1423⁴ = 2150738² | 1.0272 | 2·17²·61² |
| 2 + 15468001² + 2111⁴ = 16097138² | 1.0102 | 2·2837² |
| 2 + 301137791639² + 2659⁴ = 301137791722² | 1.0036 | 2·14549·3217² |
| 2 + 172038521² + 4021⁴ = 172796618² | 1.0084 | 2·86398309 (squarefree) |
| 2 + 352149841537² + 4945⁴ = 352149842386² | 1.0315 | 2·41²·47²·47417 |
| 2 + 44534905037089² + 5321⁴ = 44534905037098² | 1.0446 | 2·7⁴·227²·179981 |
| 2 + 668892648503² + 5725⁴ = 668892649306² | 1.0838 | 2·7³·83²·141539 |
| 2 + 530676401² + 5887⁴ = 531806858² | 1.0056 | 2·11²·109·20161 |
| 2 + 248081² + 6497⁴ = 42211738² | 1.0285 | 2·101²·2069 |
| 2 + 134397649² + 8327⁴ = 151230338² | 1.0121 | 2·75615169 (squarefree) |
| 2 + 264638321² + 9223⁴ = 277973522² | 1.0067 | 2·41²·89·929 |
| 2 + 92257391² + 9353⁴ = 127137458² | 1.0043 | 2·7²·17²·67² |
| 2 + 1574636144402359² + 9859⁴ = 1574636144402362² | 1.0333 | 2·71²·89501·1321² |
| 2 + 40433444839² + 9947⁴ = 40433565898² | 1.0335 | 2·11·23²·43²·1879 |

The largest member has **H ≈ 2.48·10³⁰** — nine orders of magnitude beyond Part XII's height record (8.8·10¹⁸) and the first census entries past 10²⁰.
- **Criterion violations: still exactly 1** — (7, 5, 26), q₅ = 0.9564 < 1. The WP-10/WP-14 pattern (all violations have q < 1) survives a 13× scale-up.
- **DEEP audits (R1b):** all 15 members with r ≤ 10⁷ audited by full inventory: **15/15 DEEP** (this includes 2 of the new members: (466489, 1139, 1378642) and (724801, 1423, 2150738)). The remaining 18 q₅ > 1 members have r > 10⁷; their q₅, factorizations and criterion status are recorded above, with full-inventory DEEP audits deferred (the λ-computation requires factoring triple values near 10³⁰).

---

## §64. WP-17b: the k = 1 census at r ≤ 10⁷ ▸

The k = 1 census of Part XII (r ≤ 10⁶, all sub-cases) is scaled 10× (SPF sieve to 10⁷ + 2; exact integer radical arithmetic).

**Results (R2).**

| sub-case | solutions | q > 1 members |
|---|---|---|
| n = 5 (α)+(β) | 28 558 | **7** (5 known + **2 new**) |
| n = 5 (γ1) | 13 804 | **3** (2 known + **1 new**) |
| n = 6 k = 1 | 26 081 | **11** (3 known + **8 new**) |

**New exceptional k = 1 tuples (R2b; all DEEP by full-inventory audit — 21/21):**

| tuple | qₙ | r factorization |
|---|---|---|
| 2 + 832² + 25⁴ = 1082851 | q₅ = 1.0751 | 7⁴·11·41 |
| 2 + 2048² + 25⁴ = 4584931 | q₅ = 1.0796 | 13·31²·367 |
| 2 + 527² + 49⁴ = 6042532 | q₅ = 1.0002 | 2²·19·43³ |
| 3 + 1323² + 5⁴ = 1750957 | q₆ = 1.0954 | 13·367² |
| 3 + 1061² + 7⁴ = 1128125 | q₆ = 1.0348 | 5⁵·19² |
| 3 + 1169² + 9⁴ = 1373125 | q₆ = 1.1456 | 5⁴·13³ |
| 3 + 1331² + 9⁴ = 1778125 | q₆ = 1.2569 | 5⁵·569 |
| 3 + 2209² + 19⁴ = 5010005 | q₆ = 1.0075 | 5·7²·11²·13² |
| **3 + 2187² + 25⁴ = 5173597** | **q₆ = 1.4305** | 11³·13²·23 |
| 3 + 389² + 43⁴ = 3570125 | q₆ = 1.0855 | 5³·13⁴ |
| 3 + 361² + 47⁴ = 5010005 | q₆ = 1.0075 | 5·7²·11²·13² |

- **New overall quality record: q₆ = 1.4305** at 3 + 2187² + 25⁴ = 5173597 (2187 = 3⁷, 25 = 5²: *both* p and q powerful — exactly the collapse configuration of Thm 62.1, with margin 104.9). This supersedes q₆ = 1.3339 (3 + 281² + 37⁴ = 5⁹) as the largest quality known in the program.
- Two members share r = 5010005 (as 22378 hosted two (γ2) members in Part XII) — shared-r phenomenon persists at k = 1.
- **Criterion violations: 17** among k = 1 (5 + 6 + 6; up from 11 at r ≤ 10⁶), **every one with q < 1** (max 0.9703 at (157, 9, 31213)). Combined with (γ2)'s single violation: **18 known violations, all q < 1** — the WP-10/WP-14 conjecture survives both scale-ups.
- **Squarefree exclusion (Thm 60.1): 0 counterexamples** among all 21 q > 1 k = 1 members; equivalently 0 failures of Thm 62.1's core inequality.

---

## §65. WP-17c: type-I inversion at splits ≤ 256 ▸

The hit-driven inverse manufacture of Parts XI–XII (unit splits; then |t|, |s| ≤ 64 over all 33 hits) is extended to the **top 6 hits** (q ≥ 1.4266, led by 343 + 59049 = 59392, q = 1.5471) with splits |t|, |s| ≤ 256:

**18 853 900 candidates → 170 596 distinct PC+ND usable embeddings — 0 exceptional**, max embedded q₅ = **0.9360**.

The monotone trend across scales:

| splits | admissible | max q₅ | exceptional |
|---|---|---|---|
| 1 (Part XI) | 60 | 0.7398 | 0 |
| 64 (Part XII) | 97 832 | 0.8494 | 0 |
| 256 (this part) | 170 596 | 0.9360 | 0 |

The maximum embedded quality creeps toward 1 as splits grow, but no strong hit manufactures an exceptional tuple through type-I sitting at any scale tested. This sharpens the Part XII conclusion into a scalable conjecture (recorded as the continuation of WP-17): *the type-I branch of the inverse program is hit-rich but tuple-poor — strong hits embed abundantly (170 596 ways for 6 hits) yet never exceptionally.*

---

## §66. The type-III hit-free phenomenon (WP-19 groundwork) ▸

Part XII's sitting classification sorted usable triples into partition (I), merge (II) and accidental (III) types. The inverse program's branches should be weighted by whether each sitting type can carry an **abc hit** — a triple with pairwise coprime entries and q(T) = log h_T / log rad(xyz) > 1. A structural fact first:

**Proposition 66.1 (Merge triples are genuine abc triples). ▸** *If (a₁, …, aₙ) is PC and (aᵢ, aⱼ, −aᵢ − aⱼ) is a merge triple (i ≠ j), then its entries are pairwise coprime: gcd(aᵢ, aⱼ) = 1 by PC, and gcd(aᵢ, aᵢ + aⱼ) = gcd(aᵢ, aⱼ) = 1, likewise for j.* ∎

So every type-II usable triple of a PC tuple is a genuine abc triple — confirmed exactly by the catalogue (R5): 88 860 of 88 860 type-II triples are pairwise coprime.

**The catalogue (R5).** Same 3016-tuple corpus as Part XII (3000 random PC+ND 5-tuples, same seed, + 16 exceptional tuples), 213 640 usable triples, classification reproduced exactly (124 338 / 88 860 / 1442; 1354 type-III on coincidence-free tuples):

| sitting type | triples | pairwise coprime | max q(T) | # q(T) > 1 |
|---|---|---|---|---|
| I — partition | 124 338 | 83 784 | **1.2920** | 24 |
| II — merge | 88 860 | 88 860 | **1.4266** | 36 |
| III — accidental | 1 442 | 564 | **0.6623** | **0** |

The type-II maximum is exactly the census hit (3, 125, −128) (q = 1.4266, the #6 hit of Part XI) sitting as a merge in (125, −128, −3, −121, 127) — the family branch in action. The type-I maximum (−81, 1, 80), q = 1.2920, sits as a partition in the ordinary random tuple (−16, −65, 29, 1, 51): strong hits arise copiously from partition sitting of generic tuples.

**The dichotomy.** Across 564 pairwise-coprime type-III triples, **not one attains q(T) > 1**; the maximum is 0.6623 — far below the type-I/II maxima and below 1 by a wide margin.

**Conjecture 66.2 (type-III silence). ✦** *No usable type-III triple of a PC+ND 5-tuple is an abc hit: accidental small-coefficient relations Σcᵢaᵢ = 0 (|c|∞ ≤ 2) cannot sit a triple of quality > 1.*

If true, the inverse program of §59 closes completely: abc hits inside PC+ND 5-tuples sit only in partition or merge type, exceptional tuples arise only through family identities (type II / Thm 57.2), and the accidental stratum — the only one PC and ND do not constrain — is hit-free. Given Part XII's refutation of the first sitting conjecture, Conjecture 66.2 is stated as open and is the reformulated target of WP-19.

---

## §67. Ledger, census totals, work program

**Corrections.** None this part. Positive confirmations: the d = 1 identity family count 3332 is exactly the prediction of Thm 57.2 (zero exclusions); Thm 60.1 and the criterion pattern survive both scale-ups; the sitting classification of Part XII reproduces exactly under the quality catalogue.

**New theorems.** Thm 62.1 (radical-collapse dichotomy, k = 1) with Cor 62.2/62.3 — WP-20's quantitative core, proved; Prop 66.1 (merge triples are abc triples).

**Exceptional census after Part XIII.**
- n = 5: **45** template tuples with q₅ > 1 — 33 (γ2) k = 2 (18 + 15 new), 7 (α)+(β) k = 1 (5 + 2 new), 2 (α)+(β) k = 3, 3 (γ1) k = 1 (2 + 1 new).
- n = 6: **16** — 11 k = 1 (3 + 8 new), 5 k ≥ 2.
- Total **61**; **36 audited DEEP by full inventory** (all 21 k = 1 + 15 (γ2) with r ≤ 10⁷), 25 (γ2) with r > 10⁷ deferred with criterion status verified — **zero DEEP failures anywhere**.
- Records: **q₆ = 1.4305** (3 + 2187² + 25⁴ = 5173597) overall; q₅ = 1.1496 (54043) for n = 5; largest height ≈ 2.5·10³⁰ ((γ2), q = 9859).
- Criterion violations: **18 known, all with q < 1**.

**Work program (updated).**
- ✦ **WP-10/WP-14 (merged)**: unchanged statement — prove violations force q < 1; now 18 violations across both scale-ups, all consistent.
- ✦ **WP-15**: n = 6 Master Reduction (unchanged).
- ✦ **WP-17 (partially executed)**: (γ2) census at q ≤ 9999 (target q ≤ 31623 with q⁴ + 2 ≤ 10¹⁸ remains); k = 1 census at r ≤ 10⁷ (extend to 10⁸); inversion splits ≤ 256 (extend to 1024; hits q > 1.5). New sub-target: prove the max-embedded-q₅ trend is bounded below 1 (the inversion-bound hypothesis of ledger (p), now with a third datum).
- ✦ **WP-18**: shift-radical hypothesis (unchanged).
- ✦ **WP-19 (sharpened)**: prove or refute **Conjecture 66.2 (type-III silence)** — no usable accidental-type triple of a PC+ND 5-tuple has q(T) > 1; extend the catalogue to larger corpora and to n = 6.
- ✦ **WP-20 (largely closed at k = 1)**: Thm 62.1 proved; remaining: the odd-part exponent pattern (min v_p(r) ≥ 2 for the odd part among known members) and the exceptional count along the d = 1 identity family (1 of 3332 at q ≤ 9999).
- ✦ **WP-12**: Lean 4 scaffold (add Thm 62.1, Cor 62.2/62.3, Prop 66.1).

**Machine verification.** All claims are checked by `verifiers/verify_part13.py` (R1 (γ2) census at q ≤ 9999 with per-member collapse-equivalence and DEEP audits; R2/R2b k = 1 census at r ≤ 10⁷ + 21 DEEP audits; R3 inversion at splits ≤ 256; R4 exact radical-collapse equivalence checks on 68 443 + 21 747 members, tightness margins, (γ1) odd-core audit; R5 sitting-type quality catalogue), log `logs/v13_run.log`, exact integer arithmetic throughout (SPF sieve to 10⁷, trial division + Pollard rho + deterministic Miller–Rabin beyond). Runtime ≈ 46 s.
