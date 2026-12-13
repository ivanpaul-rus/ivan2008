# PART IX — Family-Level Classification of the Add-Lift Template (§45–§48)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–VIII. The **add-lift template** is the 5-tuple

**a = (1, 1, p², q⁴, −r^k)**, 2 + p² + q⁴ = r^k,

with p, q ≥ 2, k ≥ 1, the tuple PC (p, q, r pairwise coprime) and r odd. Both n = 5 orphans (Parts V, VII) are members: (p, q, r, k) = (485, 16, 67, 3) and (20816, 119, 859, 3).

**Proposition 45.0 (Parity, non-degeneracy, ND).** *For every template tuple: (i) exactly one of p, q is even, and it is the unique even entry; (ii) p ≠ q², and in fact |p² − q⁴| ≥ 2q² − 1 ≥ 7 whenever p ≠ q²; (iii) the tuple is ND; (iv) k is odd and r ≡ 3 or 7 (mod 8).*
**Proof.** (i) If p, q both odd then r^k = 2 + p² + q⁴ is even, contradicting r odd; if both even then gcd(p², q⁴) ≥ 4 violates PC. The even entry is the even one of p², q⁴, agreeing with Thm 35.1. (ii) p = q² forces r^k = 2 + 2q⁴ = 2(1 + q⁴), even — contradiction. If p > q² then p² − q⁴ ≥ (q²+1)² − q⁴ = 2q² + 1; if p < q² then q⁴ − p² ≥ q⁴ − (q²−1)² = 2q² − 1 ≥ 7. (iii) A proper subsum not containing a₅ is a sum of positive entries, hence > 0; a proper subsum containing a₅ has positive part strictly less than r^k (equality would force all four positive entries, i.e. the full sum), hence is < 0. No proper subsum vanishes. (iv) The even one of p², q⁴ is ≡ 0 (mod 4) or ≡ 4 (mod 16)-type, and the odd square is ≡ 1 (mod 8); in every case r^k = 2 + p² + q⁴ is odd and ≡ 3 or 7 (mod 8), which forces k odd (an even power of an odd number is ≡ 1 (mod 8)), and then r ≡ 3 or 7 (mod 8) accordingly. ∎

Proposition 45.0(iv) is what licenses the search domain of Test T9c: r odd, r ≡ 3, 7 (mod 8), non-perfect-power.

> **[CORRECTION — Part XII, ledger (q)]:** the proofs of (i) and (iv) are circular: the case p, q both odd was excluded *by assuming r odd*. That case is inhabited: v₂(2+p²+q⁴) = 2 exactly, forcing (k, v₂(r)) ∈ {(1,2), (2,1)} — sub-families (γ1) (k = 1, r ≡ 4 mod 8) and (γ2) (k = 2, r ≡ 2 mod 4), e.g. (1, 1, 313², 5⁴, −314²) with k = 2. Statements (ii), (iii) survive (re-derive (ii) from PC). The family machinery below (Lemma 45.1, Thm 45.2, Λ⁵, Cor 46.1) is parity-free and carries over verbatim; but every search in Parts IX–XI licensed by this proposition covered only (α) ∪ (β). Corrected statement: Prop 57.1 of Part XII, with the missing censuses and 26 new exceptional tuples (all DEEP).

---

## §45. The five-triple classification ▸

Write 𝒱₅ = {±aᵢ} ∪ {±s_ij : i < j} as in Part VII. A vanishing triple is **usable** if max|x,y,z| ≥ H = r^k.

**Lemma 45.1 (Only r^k reaches the height).** *The only elements of 𝒱₅ with absolute value ≥ r^k are ±r^k itself. Hence every usable triple is, up to overall sign, of the form (−r^k, y, z) with y + z = r^k, y, z positive values of 𝒱₅.*
**Proof.** Entries: 1, 1, p², q⁴ < r^k. Pair sums of two positive entries are at most p² + q⁴ = r^k − 2 < r^k. Mixed pair sums aᵢ + a₅ = aᵢ − r^k have absolute value r^k − aᵢ ∈ [r^k − q⁴, r^k − 1], all < r^k. ∎

The positive values of 𝒱₅ are exactly the 10 numbers: 1, p², q⁴ (entries); 2, 1+p², 1+q⁴, r^k−2 (pair sums of positive entries, up to the unit symmetries s₁₃ = s₂₃, s₁₄ = s₂₄); and r^k−1, r^k−p², r^k−q⁴ (the absolute values |s_i₅| = r^k − aᵢ). Each is a subset sum of the entries with coefficients in {0, 1} — with coefficient −1 on a₅ for the last three.

**Theorem 45.2 (Five-triple classification, coefficient-uniqueness).** *Every template tuple has exactly five usable vanishing triples up to overall sign and permutation — all of them already in the original 5-tuple, no merge needed:*

- **T₁ = (−r^k, 1, r^k−1)** — the pair-trivial triple (a₅, a₁, −s₁₅) (and (a₅, a₂, −s₂₅));
- **T₂ = (−r^k, 2, r^k−2)** — (a₅, s₁₂, −s₃₄);
- **T₃ = (−r^k, p², r^k−p²)** — the pair-trivial triple (a₅, a₃, −s₃₅);
- **T₄ = (−r^k, q⁴, r^k−q⁴)** — the pair-trivial triple (a₅, a₄, −s₄₅);
- **T₅ = (−r^k, 1+p², 1+q⁴)** — (a₅, s₁₃, s₁₄) up to the unit symmetries.

**Proof.** By Lemma 45.1 a usable triple is (up to sign) (−r^k, y, z), y + z = r^k, where each of y, z is a value of 𝒱₅ whose coefficient vector c is one of: χᵢ (i ≤ 4, an entry), χᵢ + χⱼ (i < j ≤ 4, a positive pair sum), or −χᵢ − χ₅ (i ≤ 4, a mixed pair sum taken positively). Set C = c_y + c_z; then

C₁ + C₂ + C₃p² + C₄q⁴ − C₅r^k = r^k,  C₅ ∈ {−2, −1, 0}, Cᵢ ∈ [−1, 2] (i ≤ 4).

*Case C₅ = −2* (both values of mixed type): y + z = 2r^k − (aᵢ + aⱼ) = r^k forces r^k = aᵢ + aⱼ ≤ p² + q⁴ = r^k − 2, absurd. *Case C₅ = −1* (one mixed value y = r^k − aᵢ, one non-mixed value z): y + z = r^k forces z = aᵢ exactly. The triple is then (a₅, aᵢ, −s_i₅): i ∈ {1, 2} gives **T₁**, i = 3 gives **T₃**, i = 4 gives **T₄**. *Case C₅ = 0* (both values supported on positions 1–4, coefficients in {0, 1} and total support ≤ 4):

C₁ + C₂ + C₃p² + C₄q⁴ = 2 + p² + q⁴,  ΣCᵢ ≤ 4,  Cᵢ ∈ {0, 1, 2}.

If C₃ = C₄ = 1: C₁ + C₂ = 2, and since four positions are used by two values of ≤ 2 terms each, all four coefficients equal 1 and the partitions of {a₁, a₂, a₃, a₄} into two pairs give (y, z) = (2, r^k−2) → **T₂** and (1+p², 1+q⁴) → **T₅**. If C₃ = 2, C₄ = 1: p² = 2 − (C₁+C₂) ≤ 2 < 4, absurd (p ≥ 2). If C₃ = 1, C₄ = 2: q⁴ = 2 − (C₁+C₂) ≤ 2 < 16, absurd (q ≥ 2). If C₃ = 2, C₄ = 0: q⁴ = p² + (C₁+C₂) − 2, so 0 < q⁴ − p² ≤ 2, contradicting Prop 45.0(ii) (|p² − q⁴| ≥ 7). If C₃ = 0, C₄ = 2: symmetric contradiction. If C₃ = 2, C₄ = 2: ΣCᵢ = 4 forces C₁ = C₂ = 0 and 2p² + 2q⁴ = 2 + p² + q⁴, i.e. p² + q⁴ = 2, absurd. If C₃, C₄ ∈ {0, 1} not both 1: reduction gives p² ≤ 2, or q⁴ ≤ 2, or C₁ + C₂ = 2 + p² + q⁴ ≥ 22 > 4 — each absurd. This exhausts all cases: the usable triples are exactly T₁, …, T₅. ∎

**Remark (merges add nothing).** The PC-merged 4-tuples are M₁ = (1, p², 1+q⁴, −r^k) (merging the even entry with a unit; both unit-merges give the same tuple) and M₂ = (1, 1, r^k−2, −r^k) (merging it with the other perfect power). Applying the same coefficient-gap argument to their explicit positive value lists: M₁ yields only T₁, T₃, T₅; M₂ yields only T₁, T₂. No new abs-multisets — the classification is merge-stable. Machine-verified on both orphans: the brute-force usable-triple set **equals** the predicted 5-pair list, |brute| = 5 (Test T9a).

---

## §46. The explicit Λ⁵ and conditional silence ▸

For Tᵢ as in §45 write λᵢ = Λ⁺(Tᵢ). Under PC the triples T₁–T₄ are primitive (each contains a unit entry, or has coprime extremes), so:

| triple | Λ⁺ (closed form) |
|---|---|
| T₁ = (−r^k, 1, r^k−1) | λ₁ = log(rad(r)·rad(r^k−1))/log R |
| T₂ = (−r^k, 2, r^k−2) | λ₂ = log(2·rad(r)·rad(r^k−2))/log R |
| T₃ = (−r^k, p², r^k−p²) | λ₃ = log(rad(p)·rad(r)·rad(r^k−p²))/log R |
| T₄ = (−r^k, q⁴, r^k−q⁴) | λ₄ = log(rad(q)·rad(r)·rad(r^k−q⁴))/log R |
| T₅ = (−r^k, 1+p², 1+q⁴) | λ₅ = log(g·rad(x′)rad(y′)rad(z′))/log R, g = gcd(1+p², 1+q⁴, r^k) corrected |

with R = rad(p)·rad(q)·rad(r) (Correction (e): no factor 2 for the unit entries).

**Theorem 45.3 (Explicit Λ⁵).** *Λ⁵ = min(λ₁, …, λ₅) together with the merge-branch terms of the Master Reduction (Thm 37.4), all of which equal λ₁ on the template. For both orphans the closed-form formula was checked against brute force and λ₁ binds strictly:*

| orphan (p, q, r, k) | λ₁ | λ₂ | λ₃ | λ₄ | λ₅ | Λ⁵ formula = brute | ε⁵ | (q₅−1)/2 | class |
|---|---|---|---|---|---|---|---|---|---|
| (485, 16, 67, 3) | **1.2429** | 1.5802 | 1.8391 | 1.5580 | 2.4962 | 1.2429 = 1.2429 ✓ | 0.2429 | 0.0691 | DEEP |
| (20816, 119, 859, 3) | **1.3364** | 1.4288 | 1.6824 | 1.6198 | 2.3589 | 1.3364 = 1.3364 ✓ | 0.3364 | 0.0224 | DEEP |

**Corollary 46.1 (Deepness criterion).** *With λ₁ binding, ε⁵ = λ₁ − 1 and q₅ = k·log r/log R, so the orphan is DEEP (ε⁵ ≥ (q₅−1)/2) if and only if*

**rad(r)·rad(r^k−1)² ≥ rad(p)·rad(q)·r^k.**

*When r is squarefree (as for both orphans: r = 67, 859) this reads* **rad(r^k−1)² ≥ rad(p)·rad(q)·r^{k−1}**.
**Proof.** 2Λ⁵ − q₅ − 1 = [2 log(rad(r)rad(r^k−1)) − log r^k − log R]/log R = log[rad(r)²rad(r^k−1)²/(r^k·rad(p)rad(q)rad(r))]/log R; cancelling one factor rad(r) gives the stated criterion, and the squarefree specialization substitutes rad(r) = r. ∎

**Theorem 46.2 (Conditional silence along the family).** *Assume abc and {A₅(δ) : δ > 0}. Then every PC+ND template tuple satisfying the deepness criterion of Cor 46.1 is silenced by the Master Reduction Thm 37.4: it is DEEP, hence transfers to a strictly lower counterexample and cannot be a minimal counterexample to S(5). Consequently any counterexample to S(5) inside the add-lift family must violate rad(r)·rad(r^k−1)² ≥ rad(p)·rad(q)·r^k — the burden shifts to the explicit Diophantine inequality WP-10.*
**Proof.** Thm 45.2 gives the complete usable-triple inventory; Thm 45.3 gives Λ⁵ = λ₁; Cor 46.1 gives DEEP; Thm 37.4 silences DEEP tuples under abc + {A₅(δ)}. ∎

**Test T9c (search extension).** The equation 2 + p² + q⁴ = r^k was searched over r odd, r ≡ 3, 7 (mod 8), r non-perfect-power, r ≤ 4999, r^k ≤ 10¹⁸ (domain licensed by Prop 45.0(iv)):

| solution | q₅ | R₅ | ND |
|---|---|---|---|
| 2 + 485² + 16⁴ = 67³ | 1.1383 | 64 990 | ✓ |
| 2 + 20816² + 119⁴ = 859³ | 1.0448 | 265 979 042 | ✓ |

**Exactly two solutions, both with k = 3** — the two known orphans; no third member exists below r = 4999.

---

## §47. Companion triples: WP-4 closed ▸

The one structural worry left by Part VI was the *companion* branch: triples of the diagonal-companion type (v, v, −2v) with 2|v| ≥ H, which could in principle be usable while invisible to the pairing inventory.

**Proposition 47.1 (No usable companions on the MITM stratum).** *On the entire MITM q₄ > 1 stratum (136 tuples), no tuple admits a usable companion triple: the count of v > 0 with 2v in the value set and 2v ≥ H is zero on every tuple. The companion branch binds nowhere and the Part VI classification lost nothing.*
**Proof.** Exhaustive scan (verify_part9.py, Test T9b): over all 136 tuples, #{v > 0 : 2v ∈ 𝒱, 2v ≥ H} = 0. ∎ (machine-verified)

---

## §48. Verification summary, ledger, and the Part X work program

| Test | Object | Result |
|---|---|---|
| T9a | orphan-1 (485, 16, 67, 3) | usable triples = exactly {T₁,…,T₅}; Λ⁵ formula = brute (1.2429); λ₁ binds; 3 merge branches all = λ₁; DEEP |
| T9a | orphan-2 (20816, 119, 859, 3) | usable triples = exactly {T₁,…,T₅}; Λ⁵ formula = brute (1.3364); λ₁ binds; 3 merge branches all = λ₁; DEEP |
| T9b | 136 MITM tuples | **0** usable companion triples |
| T9c | 2 + p² + q⁴ = r^k, r ≤ 4999, r^k ≤ 10¹⁸ | exactly **2** solutions, both k = 3 |

**Corrections ledger, new entries:**

- **(j)** Family-level classification supersedes per-tuple brute force: Thm 45.2 classifies *every* template member at once (the five-triple list), the coefficient-uniqueness proof requiring nothing beyond PC + r odd; verified against brute force on both orphans.
- **(k)** WP-4 is **closed**: the companion-triple branch is empty on the entire MITM stratum (Prop 47.1).

**Part X work program (open):**

- **WP-10** ✦ Prove or refute the deepness inequality rad(r^k−1)² ≥ rad(p)·rad(q)·r^{k−1} for *all* solutions of 2 + p² + q⁴ = r^k (equivalently, by Cor 46.1: unconditional silence of the whole family under abc + {A₅(δ)}).
- **WP-11** ✦ General parity theorem (n even ⟹ all entries odd; n odd ⟹ exactly one even) as a single statement, plus the n = 6 merge inventory.
- **WP-12** ✦ Lean 4 scaffold for the two pillar theorems (Thm 45.2, Thm 37.4).
- **WP-13** ✦ Second-order lifting: the template (1, 1, 1, p², q⁴, −r^k) from 3 + p² + q⁴ = r^k — does the five-triple classification degenerate at n = 6?
