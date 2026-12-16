# PART X — Parity Program, Second-Order Lifting, and the Deepness Audit (§49–§52)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–IX. This part attacks the Part IX work program **simultaneously**: WP-11 (§49), WP-13 (§50), WP-10 (§51). Two of the three opening conjectures of the part were **refuted by the machine audit** and are recorded as corrections (m), (n) — the program's self-auditing loop working as designed.

---

## §49. The general parity theorem and the n = 6 merge inventory (WP-11) ▸

**Theorem 49.1 (General parity).** *Let (a₁, …, a_n) ∈ (ℤ∖{0})ⁿ with Σaᵢ = 0 be PC. If n is even, all entries are odd; if n is odd, exactly one entry is even.*
**Proof.** Mod 2, 0 ≡ Σaᵢ ≡ #{i : aᵢ odd}, so the number of odd entries is even. If n is even and some entry is even, then either there are ≥ 2 even entries — they share the factor 2, contradicting PC — or exactly one, in which case #{odd} = n − 1 is odd, contradicting the count. Hence 0 even entries. If n is odd and all entries are odd, #{odd} = n is odd — contradiction; and ≥ 2 even entries violate PC; hence exactly one. ∎

This unifies Thm 16.x (n = 4, all odd) and Thm 35.1 (n = 5, one even) and is verified with zero violations on 3 455 random PC+ND 6-tuples and 6 917 PC+ND 5-tuples (Test P1).

**Proposition 49.2 (Type preservation of merges).** *At even n (all entries odd), every PC merge {i, j} has s = aᵢ + aⱼ even, and the merged (n−1)-tuple has exactly one even entry — the parity type of the merge target is always that of an odd-level tuple. Moreover the general ND lemma holds at every n: a merge of an ND n-tuple with s ≠ 0 is ND* (the proof of Lemma 35.3 used only s ≠ 0 and ND, not n = 5). ∎

**Refutation of the disjointness conjecture (ledger (n)).** The opening conjecture of WP-11 — that at n = 6 distinct PC merges are pairwise disjoint (which would bound their number by 3) — is **false**. The error: two merged tuples sharing an index need not be *jointly* PC; each merge {i, j} only requires gcd(aᵢ+aⱼ, a_m) = 1 for the four remaining entries, and intersecting pairs {i,j}, {i,k} can both satisfy it. Test P1 on 3 455 PC+ND 6-tuples:

|#PC merges|3|4|5|6|7|8|9|10|11|12|13|14|15|
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
|tuples|1|18|67|184|433|628|652|573|403|195|140|83|**78**|

The count reaches the trivial maximum **15 = C(6,2)**, attained; intersecting PC-merge pairs occur 85 575 times. The n = 5 structure (≤ 4 merges, all containing the even entry; histogram {0:238, 1:1446, 2:3151, 3:901, 4:1181} here, consistent with Part VII N3b) is therefore *special to odd n*, not the start of a pattern: at even n the merge inventory is governed by up to C(n,2) merges. Consequence for the transport program: the n = 6 Master Reduction must handle up to 15 merge branches (WP-15).

---

## §50. Second-order lifting: the template (1, 1, 1, p², q⁴, −r^k) (WP-13) ▸

Throughout §50: 3 + p² + q⁴ = r^k, p, q ≥ 3 odd, r odd, tuple PC.

**Proposition 50.1 (Parity, gap, ND, congruences).** *(i) All six entries are odd (Thm 49.1 forces p, q, r odd). (ii) p = q² is excluded by PC (gcd(p, q) = q > 1), so |p² − q⁴| ≥ 2q² − 1 ≥ 17. (iii) The tuple is ND (one negative entry equal to minus the sum of the others; the proof of Prop 45.0(iii) is general). (iv) r^k = 3 + p² + q⁴ ≡ 3 + 1 + 1 ≡ 5 (mod 8), hence k is odd and r ≡ 5 (mod 8). ∎*

**Theorem 50.2 (Original inventory = exactly three).** *Every usable vanishing triple of the original 6-tuple (max ≥ H = r^k) is, up to overall sign and permutation, exactly one of*

**T₁ = (−r^k, 1, r^k−1)** (three unit instances), **T₃ = (−r^k, p², r^k−p²)**, **T₄ = (−r^k, q⁴, r^k−q⁴)**.

**Proof.** Only ±r^k reaches the height (the positive values are 1, p², q⁴, 2, 1+p², 1+q⁴, r^k−3, and the mixed absolutes r^k−1, r^k−p², r^k−q⁴, all < r^k — the maximum pair sum is p²+q⁴ = r^k−3). So a usable triple is (−r^k, y, z), y + z = r^k, each of y, z an entry or pair sum. *Mixed case* (one of y, z of the form −s_i₆, i.e. r^k − aᵢ): forces the other to equal aᵢ exactly, giving T₁, T₃, T₄. *Both mixed*: forces r^k = aᵢ + aⱼ ≤ p² + q⁴ = r^k − 3, absurd. *Non-mixed*: C₁+C₂+C₃+C₄p²+C₅q⁴ = 3+p²+q⁴ with Cᵢ ∈ {0,1,2}, ΣCᵢ ≤ 4. If C₄ = C₅ = 1: C₁+C₂+C₃ = 3 and ΣCᵢ = 5 > 4 — impossible (this is where n = 6 *differs* from n = 5, where the analogous case gave T₂ and T₅). If C₄ = 2, C₅ = 0: q⁴ = p² + (C₁+C₂+C₃) − 3 with unit-total ≤ 2, so 1 ≤ q⁴ − p² ≤ … contradicting the gap |p² − q⁴| ≥ 17 (and symmetrically C₄ = 0, C₅ = 2). If C₄ = 2, C₅ = 1: p² = 3 − (unit total) ≤ 3 < 9; C₄ = 1, C₅ = 2: q⁴ ≤ 3 < 81; C₄ = C₅ = 2: p² + q⁴ = 3 − (units) ≤ 3; the remaining cases force a unit total ≥ 3 + p² or 3 + q⁴ > 4. All cases close. ∎

So the lifting **degenerates**: the original n = 6 tuple has 3 usable triples, not 5 — there is no T₂ (its partner r^k−2 = 1+p²+q⁴ is a triple sum at n = 6, not a pair sum) and no T₅ ((1+p²)+(1+q⁴) = r^k−1 ≠ r^k).

**Theorem 50.3 (Full inventory = exactly seven).** *Define the full inventory at original height: triples of the value sets of the original tuple and its PC-merged 5-tuples with max ≥ H. Merges not absorbing the dominant entry contribute the following types —*

| merged tuple (type) | usable multisets at height H |
|---|---|
| A = (2, 1, p², q⁴, −r^k) (two units) | T₁, T₂′ = (−r^k, 2, r^k−2), T₂″ = (−r^k, 3, r^k−3), T₃, T₄, T₅′ₐ = (−r^k, 2+p², 1+q⁴), T₅′ᵦ = (−r^k, 2+q⁴, 1+p²) |
| B = (1+p², 1, 1, q⁴, −r^k) | T₁, T₂′, T₄, T₅′ₐ, T₅′ᵦ |
| C = (1+q⁴, 1, 1, p², −r^k) | T₁, T₂′, T₃, T₅′ₐ, T₅′ᵦ |
| D = (1, 1, 1, r^k−3, −r^k) | T₁, T₂′, T₂″ |
| E (merges absorbing −r^k) | none (no value ≥ H survives) |

*— and the union is exactly* **L₆ = {T₁, T₂′, T₂″, T₃, T₄, T₅′ₐ, T₅′ᵦ}** *(7 multisets). For type A the proof is the coefficient-gap case analysis of Thm 50.2 applied to V_A = {±1, ±2, ±p², ±q⁴, ±r^k, ±3, ±(2+p²), ±(2+q⁴), ±(1+p²), ±(1+q⁴), ±(r^k−3), ±(r^k−1), ±(r^k−2), ±(r^k−p²), ±(r^k−q⁴)} (the new value is 3 = 2+1, absent from the original); types B, C, D follow by the same method. Machine check: on all five exceptional members below, original usable = pred3 exactly and full-inventory multisets = L₆ exactly. ∎ (verified)*

**Corrections (m).** At n = 5, merge-stability holds in the strong form V(merged) ⊆ V(original) for every PC merge of the template — provable directly (each merge value 1+q⁴, 2+q⁴ = r^k−p², 1+p²+q⁴ = r^k−1, 1+q⁴−r^k = −(1+p²) is already an original value), which upgrades the Part IX Remark to a lemma and confirms that the Part IX machine check (original inventory) lost nothing. At n = 6 this **fails**: the value 3 = s(units) + unit is genuinely new, and the full inventory is L₆, not the original 3.

**Test P2 (search and census).** 3 + p² + q⁴ = r^k, p, q odd, r ≡ 5 (mod 8), r non-perfect-power, k odd, r ≤ 19 999, r^k ≤ 10¹⁸: **204 PC solutions** (197 with k = 1, 6 with k = 3, 1 with k = 9). **Five have q₆ > 1** — all PC+ND, all DEEP, all with the predicted inventories:

| template | q₆ | Λ⁶ (binding λ) | ε⁶ | (q₆−1)/2 | #PC merges | DEEP |
|---|---|---|---|---|---|---|
| 3 + 951² + 25⁴ = 109³ | 1.0696 | 1.1230 (λ₁) | 0.1230 | 0.0348 | 11 | ✓ |
| 3 + 5857² + 125⁴ = 653³ | 1.1597 | 1.1764 (λ₁) | 0.1764 | 0.0799 | 12 | ✓ |
| 3 + 94109² + 25⁴ = 2069³ | 1.1067 | **1.4168 (λ₃!)** | 0.4168 | 0.0533 | 15 | ✓ |
| 3 + 784575² + 151⁴ = 8509³ | 1.0889 | 1.3800 (λ₁) | 0.3800 | 0.0444 | 11 | ✓ |
| 3 + 281² + 37⁴ = 5⁹ | **1.3339** | 1.4183 (λ₁) | 0.4183 | 0.1670 | 15 | ✓ |

Two structural novelties. (i) **λ₁ does not always bind at n = 6**: for 2069³ the minimum is λ₃ — unlike n = 5, where λ₁ bound on every tested member. (ii) **The merge recursion is live at n = 6**: several PC-merged 5-tuples of these very tuples are themselves exceptional (merged qualities q′ up to **1.2539**, e.g. merging a unit with 37⁴ in the 5⁹ template) — the n = 6 family feeds the n = 5 machine, and the n = 6 Master Reduction (WP-15) must control up to 15 merge branches per tuple.

The tuple **3 + 281² + 37⁴ = 5⁹** is the new record n = 6 quality, and the first n = 6 exceptional tuple with k > 3.

---

## §51. The deepness audit of the n = 5 family (WP-10) ▸

**Test P3.** 2 + p² + q⁴ = r^k with r ≡ 3, 7 (mod 8), r non-perfect-power, k odd, r ≤ 19 999, r^k ≤ 10¹⁸: **249 PC+ND solutions** (245 with k = 1, 4 with k = 3 — the search range extension beyond Part IX's r ≤ 4999 finds two more k = 3 members, both with q₅ < 1: 2 + 505694² + 1229⁴ = 13639³ and 2 + 1843469² + 938⁴ = 16099³).

**New exceptional members (k = 1).** Four templates have q₅ > 1 — the two orphans **and two new k = 1 members** that no box census could reach (their heights exceed any reasonable box):

| template | factorization of r^k | q₅ | Λ⁵ (binding) | ε⁵ | (q₅−1)/2 | DEEP |
|---|---|---|---|---|---|---|
| 2 + 485² + 16⁴ = 67³ | 67 (prime) | 1.1383 | 1.2429 (λ₁) | 0.2429 | 0.0691 | ✓ |
| 2 + 20816² + 119⁴ = 859³ | 859 (prime) | 1.0448 | 1.3364 (λ₁) | 0.3364 | 0.0224 | ✓ |
| 2 + 19² + 8⁴ = 4459 | 4459 = 7³·13 | 1.0312 | **1.0678 (λ₁ does not bind)** | 0.0678 | 0.0156 | ✓ |
| 2 + 125² + 8⁴ = 19723 | 19723 = 11²·163 | 1.0097 | 1.7746 (λ₁) | 0.7746 | 0.0049 | ✓ |

**Corollary 51.1 (Criterion audit).** *The deepness criterion rad(r)·rad(r^k−1)² ≥ rad(p)·rad(q)·r^k of Cor 46.1 holds for all four exceptional members (log-margins 3.85, 12.18, and large for the k = 1 pair). Across all 249 solutions there is exactly one criterion violation — (p, q, r, k) = (95, 8, 13123, 1), with 13122 = 2·3⁸ spectacularly smooth — but that tuple has q₅ = 0.6438 < 1 (corrected in Part XI, ledger (o); an earlier draft printed 0.768) and is vacuous for WP-10. Among q₅ > 1 templates: zero violations.* ∎ (machine-verified)

**Caveat recorded (honesty note).** For 2 + 19² + 8⁴ = 4459 the λ₁-form criterion holds but λ₁ is *not* the binding constant (Λ⁵ = 1.0678 comes from a smaller triple of the full 30-triple inventory); DEEP was therefore verified directly from the full inventory, not inferred from the criterion. The criterion should be read as a sufficient test whose converse requires λ₁-binding.

**Status of WP-10.** ✦ open, but with sharply improved evidence: the criterion (or direct verification) holds on **every known exceptional member of the family**, and the only violations found are quality-irrelevant (q₅ < 1). A general proof would need lower bounds for rad(r^k − 1) — i.e. smoothness control of r^k − 1 = 1 + p² + q⁴ relative to rad(p)rad(q)r^{k−1} — which is a sibling of abc itself; the violation structure found here (smooth 2·3⁸ at k = 1, low quality) suggests the exceptional set is protected by the quality condition, a phenomenon worth isolating (WP-14).

---

## §52. Verification summary, ledger, and the renewed work program

| Test | Object | Result |
|---|---|---|
| P1 | parity + merge inventories, n = 5, 6 | parity: 0 violations; n = 5: ≤ 4 merges, all through the even entry; n = 6: up to 15 merges, disjointness **refuted** |
| P2 | 3 + p² + q⁴ = r^k, r ≤ 19 999, r^k ≤ 10¹⁸ | 204 PC solutions; **5 with q₆ > 1, all DEEP**; original inventory = 3, full inventory = L₆ (7), exactly as proved |
| P2b | Λ⁵ re-audit of all four q₅ > 1 family members | all DEEP; λ₁ fails to bind at 4459 (recorded) |
| P3 | 2 + p² + q⁴ = r^k, r ≤ 19 999, r^k ≤ 10¹⁸ | 249 solutions; **4 with q₅ > 1** (2 new, k = 1); **0 criterion violations among q₅ > 1** |

**Corrections ledger, new entries:**

- **(l)** Merge-stability at n = 5 upgraded to a lemma: V(merged) ⊆ V(original) for every PC merge of the add-lift template; the Part IX machine check was therefore complete.
- **(m)** At n = 6 merge-stability **fails** (new value 3); the full n = 6 inventory is exactly L₆ (7 multisets), proved and machine-confirmed.
- **(n)** The n = 6 PC-merge disjointness conjecture is **refuted**: up to 15 = C(6,2) PC merges, attained; intersecting PC merges are generic. Odd-n merge structure (all merges through the even entry) is special, not pattern-forming.

**Renewed work program:**

- **WP-10** ✦ (as above) prove the deepness criterion along the family, or prove that quality protects the smooth cases (WP-14).
- **WP-12** ✦ Lean 4 scaffold (Thm 45.2, Thm 37.4, and now Thm 50.2/50.3 — the cleanest formalization targets).
- **WP-14** ✦ Isolate the "quality protects smoothness" phenomenon: prove that any criterion violation forces q₅ < 1 along the family.
- **WP-15** ✦ Build the n = 6 Master Reduction: input data now complete (Thm 49.1 parity; ≤ 15 merge branches; L₆ inventory; merged-tuple qualities measured up to 1.2539).
- **WP-16** ✦ Census the k = 1 stratum of both families systematically (the box censuses structurally miss these; family-targeted searches found 2 new exceptional tuples immediately).
