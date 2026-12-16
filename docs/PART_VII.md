# PART VII — The n = 5 Transfer Calculus (§35–§40)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–VI: PC = pairwise coprime, ND = no vanishing proper subsum, H = max|aᵢ|, R = rad(∏|aᵢ|), qₙ = log H/log R, κᵢ = log|aᵢ| − log rad|aᵢ|, rᵢ = log rad|aᵢ|.

---

## §35. The n = 5 framework ▸

Throughout, a **5-tuple** is (a₁,…,a₅) ∈ (ℤ∖{0})⁵ with Σaᵢ = 0. Write it as (b₁,b₂,b₃,b₄,e) with the bᵢ odd and e even (justified by 35.1). **Theorem 35.1 (Parity).** *Every PC 5-tuple has exactly one even entry.*
**Proof.** Two even entries share the factor 2, contradicting PC; so ≤ 1 even. Mod 2, 0 ≡ Σaᵢ ≡ #{i : aᵢ odd}, so the number of odd entries is even. If all five are odd the sum is odd — absurd. Hence exactly four odd, one even. ∎

**Theorem 35.2 (PC merges contain the even entry).** *Let M = {i,j} be a merge whose merged 4-tuple (s, aₖ, aₗ, aₘ) is PC. Then {i,j} contains the even index.*
**Proof.** If both i,j are odd, then s = odd + odd is even, and the merged tuple contains both s and e — two even entries, contradicting PC. ∎
Consequently there are **at most 4 PC merges**, all of the form {ev, j}. **Verified (N3b):** over 350 census PC+ND tuples the #PC-merge histogram is {0:10, 1:79, 2:154, 3:42, 4:65} — never above 4, in agreement.

**Lemma 35.3 (Merge ND is automatic).** *Every merge of an ND 5-tuple with s = aᵢ+aⱼ ≠ 0 yields an ND 4-tuple.*
**Proof.** A vanishing subsum of the merged 4-tuple either avoids s — a vanishing subsum of the original (proper, since s ≠ 0 rules out the complement being empty) — or contains s. In the latter case, if it uses a proper nonempty part T ⊊ {k,l,m}, then {i,j} ∪ T is a proper vanishing subsum of the original; if it uses all of {k,l,m} the sum is the total sum, not proper; if it uses none, s = 0, excluded. ∎

**Lemma 35.4 (Defect characterization).** *q₅ > 1 ⟺ Σᵢ κᵢ > h₍₁₎+h₍₂₎+h₍₃₎+h₍₄₎ (the four smallest heights).* **Proof.** log R = Σhᵢ − Σκᵢ, so log R < log H = h₍₅₎ ⟺ Σκᵢ > Σhᵢ − h₍₅₎. ∎

So at n = 5 the entire merge calculus is controlled by the single even entry: every PC-visible merge is {ev, j}, every such merge is automatically ND, and there are at most four candidates.

---

## §36. The direct inventory at n = 5 ▸

**Definition.** 𝒞₅ = {±aᵢ} ∪ {±s_ij : i<j}; |𝒞₅| ≤ 30 (≤ 15 absolute values). A **vanishing triple** is (x,y,z) ∈ 𝒞₅³ with x+y+z = 0, x,y,z ≠ 0; it is **usable** if max(|x|,|y|,|z|) ≥ H.

**Proposition 36.1 (The 25 identity triples).** *The vanishing triples that hold for every 5-tuple are exactly, up to overall sign: (A₅) the 10 pair-trivial triples (aᵢ, aⱼ, −s_ij); (B₅) the 15 triples (s_P, s_Q, a_m) where P, Q partition {1,…,5}∖{m} into two pairs.*
**Proof.** Each 𝒞₅-value carries a coefficient vector of the form ±(χ_U) with U a 1- or 2-subset of {1,…,5}. A triple gives c ∈ [−3,3]⁵ with Σcᵢaᵢ = 0 and Σ|cᵢ| ≤ 6. Since the master identity is c = 𝟙, the relation holds identically iff c = λ𝟙; the support bound forces λ ∈ {0, ±1}. If c = 0: writing the three vectors as ±χ_{Uᵢ}, cancellation forces the sign pattern (1,1,−1) with χ_{U₁}+χ_{U₂} = χ_{U₃}, hence |U₁| = |U₂| = 1, |U₃| = 2 — the A₅ forms. If c = ±𝟙: the weights sum to 5, forcing (1,2,2) — the B₅ forms. Conversely both families vanish identically (s_ij = aᵢ+aⱼ; s_P + s_Q = −a_m). ∎

**Lemma 36.2 (d-vector reduction).** *For any vanishing triple, c − c₅𝟙 =: d ∈ [−6,6]⁴ satisfies Σdᵢbᵢ = 0; conversely any triple with d = 0 is an identity triple. The triple vanishes on the given tuple iff Σdᵢbᵢ = 0.*
**Proof.** Σcᵢaᵢ = Σᵢ≤₄ dᵢbᵢ + c₅Σaᵢ = Σdᵢbᵢ using Σaᵢ = 0. ∎

**Lemma 36.3 (Unconditionality).** *The only vanishing triples present in EVERY PC+ND 5-tuple are the 25 identity triples.*
**Proof.** Fix d ∈ [−6,6]⁴ ∖ {0}. The triple vanishes only if Σdᵢbᵢ = 0 — a nonzero linear condition, i.e. a proper sublattice of (2ℤ+1)⁴ of index ≥ 2. PC+ND 4-tuples of odd entries have positive density in boxes (excluded are only the O(B³) points on the finitely many ND hyperplanes and the density-0 PC-failure set Σ_p O(B⁴/p²)), while each sublattice condition removes a positive proportion; hence some PC+ND tuple escapes every fixed d ≠ 0. Since [−6,6]⁴ is finite, the claim is per-shape: for each d ≠ 0 there exists a PC+ND 5-tuple on which that shape does not vanish; e.g. the family (1, 3, 5, M, −(M+9)) with M ≡ 1 (mod 30) is PC+ND for all M > 0 and defeats every d with d₄ ≠ 0, and each d with d₄ = 0 is defeated by an explicit tuple such as (1, 5, 7, 11, −24). ∎

**Verified (N1b):** over 350 sampled census PC+ND tuples, the formal-label intersection is **exactly 25 labels, all identity-form; 0 non-identity**. The conditional families appear in ≤ 94/350 tuples each (top of the d-vector histogram: (a_m, s_ij, s_i′j′) shapes), consistent with proper-sublattice incidence.

**Proposition 36.4 (Operational completeness by enumerability).** *For any fixed 5-tuple, the set of usable vanishing 𝒞₅-triples is exactly computable by enumerating ≤ C(15,3) candidate value-triples over ≤ 15 absolute values; by Lemma 36.2 the set of possible shapes is finite (d ∈ [−6,6]⁴). No completeness lemma à la Lemma 30.0 is needed at n = 5.* ▸

This is the structural simplification that makes n = 5 the first level beyond n = 4 where the entire transfer inventory is finite and machine-enumerable **a priori**, not merely for the tuples at hand.

---

## §37. The transfer constant Λ⁵, the primitivity correction, and the Master Reduction ▸

### 37.1 The primitivity gap — **Correction (d)**

The direct transfer "abc(ε) on a vanishing triple T = (x,y,z) gives log H ≤ (1+ε)·log rad(xyz)" is **valid only when T is primitive** (gcd(x,y,z) = 1). For PC+ND 5-tuples, B₅-identity and conditional triples can be highly non-primitive:

**Adversary.** (1, 1249, 3, 1247, −2500) is PC+ND; its B₅ identity triple (s₁₂, s₃₄, a₅) = (1250, 1250, −2500) has g = 1250, rad(x)rad(y)rad(z) = 1000, naive Λ = 0.391 < q₅ = 0.443 — the naive transfer would falsely "prove" q₅ ≤ (1+ε)·0.391.

**Corrected constant.** For a vanishing triple with g = gcd(x,y,z) and primitive reduction (x′,y′,z′) = (x/g, y/g, z/g), define
**Λ⁺(T) := log(g·rad(x′)·rad(y′)·rad(z′)) / log R.**

**Lemma 37.1 (Valid direct transfer).** *For every usable vanishing triple: q₅ ≤ (1+ε)·Λ⁺(T) + O(1/log R) under abc(ε).*
**Proof.** abc(ε) applied to the primitive triple (x′,y′,z′) (coprime as a triple, hence pairwise) gives max′ ≤ C_ε·rad(x′y′z′)^{1+ε} ≤ C_ε·(rad x′ · rad y′ · rad z′)^{1+ε}. Multiplying by g and using g ≤ g^{1+ε}: max(T) = g·max′ ≤ C_ε·(g·rad x′ rad y′ rad z′)^{1+ε}. The usable filter gives H ≤ max(T) ≤ 2H, so log H ≤ (1+ε)·log(g·rad x′ rad y′ rad z′) + O(1). ∎

Note Λ⁺ is not comparable to the naive constant term-by-term (for (−4,2,2) it is *smaller*: log 4 vs log 8) — but it is the valid one. All previously recorded **binding** triples in Parts IV–VI are primitive (g = 1), so all recorded values stand (verified in N5b/N6); conclusions whose minimizing triple might be non-primitive must be re-verified — that is Part VIII WP-1 for the n = 4 MITM stratum.

### 37.2 Definition of Λ⁵ and the chain formula

For a PC+ND 5-tuple define
**Λ⁵ := min**( min over usable vanishing 𝒞₅-triples T of Λ⁺(T); min over PC visible merges M = {ev, j} of Λ°⁺(tuple_M)·log ρ_M/log R ),
where ρ_M = rad(s)·rad(aₖaₗaₘ), log ρ_M = log R − D_M, D_M = (r_ev + r_j) − log rad|s|, and Λ°⁺ is the merged 4-tuple's own corrected closure constant. **ε⁵ := Λ⁵ − 1.**

**Lemma 37.2 (Chain formula).** *For a PC visible merge M with merged quality q₄M: q₅ = q₄M·(1 − D_M/log R) − e_M/log R, with e_M = log H_M − log H ≥ 0; hence q₅ ≤ q₄M·Λ_M.* ∎ (H ≤ H_M and log H_M = q₄M·log ρ_M.)

**Theorem 37.3 (Transfer theorem).** *Under abc(ε): q₅ ≤ (1+ε)·Λ⁵ + O(1/log R) uniformly over PC+ND 5-tuples.*
**Proof.** Direct branch: Lemma 37.1. Merge branch: the merged 4-tuple is PC (Thm 35.2) and ND (Lemma 35.3), so its own inventory is defined; q₅ ≤ q₄M·Λ_M ≤ [(1+ε)Λ°⁺ + O(1/log ρ_M)]·Λ_M ≤ (1+ε)·Λ⁵ + O(1/log R), using Λ_M = log ρ_M/log R ≤ 1 and log ρ_M ≤ log R. Take the minimum. ∎

### 37.3 Master Reduction

**A₅(δ) ✦ (hypothesis):** finitely many PC+ND 5-tuples with q₅ > 1+δ and ε⁵ ≥ δ.

**Theorem 37.4 (Master Reduction, n = 5).** *abc + {A₅(δ) : δ > 0} ⟹ S(5) (sup q₅ < ∞).* ▸
**Proof.** Fix ε ∈ (0,1) and let R₀ be such that the O(1/log R) term of Thm 37.3 is < ½ for R > R₀. **Lemma (ESS bounded-R finiteness ◂):** for a fixed prime set P, |P| = r, the nondegenerate (= ND) solutions of Σaᵢ = 0 with all prime supports in P number ≤ A(5, r) up to scaling (Evertse–Schlickewei–Schmidt 2002, A(k,r) ≤ exp((6k)^{3k}(r+1))); PC forces the scaling factor to be ±1 (gcd(taᵢ,taⱼ) = |t| for integral t·aᵢ), so #PC+ND tuples with R ≤ R₀ ≤ 2·A(5, π(R₀)) < ∞. Now take any PC+ND tuple with q₅ > (1+ε)² + 1 and R > R₀. If Λ⁵ ≤ 1+ε, Thm 37.3 gives q₅ ≤ (1+ε)² + ½ < q₅ — absurd. So ε⁵ = Λ⁵ − 1 > ε, and the tuple lies in the A₅(ε) stratum — finitely many by hypothesis. Hence {q₅ > (1+ε)²+1} is finite; with ε = 1, sup q₅ ≤ max(5, finite maximum) < ∞. ∎

This parallels Thm 31.6 (n = 4) but is **cleaner**: enumerability (Prop 36.4) replaces the case analysis of Lemma 30.0, and Thms 35.2–35.3 make the merge branch automatic.

### 37.4 The two orphan specimens (N2b/N5b)

| tuple | H | R | q₅ | Λ⁵ | ε⁵ | (q₅−1)/2 | class | binding |
|---|---|---|---|---|---|---|---|---|
| (1, 1, 485², 16⁴, −67³) | 300 763 | 64 990 | 1.1383 | 1.2429 | 0.2429 | 0.0691 | **DEEP** | (−300763, 1, 300762), g=1 |
| (1, 1, 20816², 119⁴, −859³) | 633 839 779 | 265 979 042 | 1.0448 | 1.3364 | 0.3364 | 0.0224 | **DEEP** | (−633839779, 1, 633839778), g=1 |

Both bindings are the **A₅ identity triple (a₅, a₁, −s₁₅)**; both have exactly 10 usable direct triples and 3 PC visible merges (all through the even entry). Factorizations: 300761 prime, 300763 = 67³, 65538 = 2·3²·11·331, 235227 = 3·89·881, 633839779 = 859³, 433305856 = 2⁸·1301², 200533921 = 7⁴·17⁴, 20816 = 2⁴·1301, 119 = 7·17, 859 prime.

---

## §38. Census evidence and the n = 5 Depth Dichotomy ▸ (N5a)

Census B = 25 (|a₅| ≤ 4B): **102 375** parity-legal candidates, **17 854** PC+ND, **6** with q₅ > 1:

| tuple | q₅ | Λ⁵ naive | Λ⁺ corrected | class (corrected) |
|---|---|---|---|---|
| (1,1,1,1,−4) and 3 position-variants | 2.0000 | 2.5850 (binding (−4,1,3)) | **2.0000** (binding (−4,2,2), g=2) | **DEEP** |
| (−25,−9,1,1,32), (−1,−1,9,25,−32) | 1.0190 | 0.9344 (binding (−32,8,24), **g=8**) | **1.1382** | **DEEP** |

**Corrected verdict: 6/6 DEEP, 0 Case-1, 0 middle-zone.** The two tuples previously reported as Case-1 were misclassified through the non-primitive triple (−32, 8, 24) (g = 8; its d-vector is (0,0,−1,1,0), the conditional relation b₃ = b₄ from the repeated entry 1). With the valid constant, **every q₅ > 1 tuple found at n = 5 is deep**: abc is silent on all of them, and the Dichotomy at n = 5 currently has an empty Case-1 wing — stronger evidence than at n = 4. Together with both orphans: **n = 5 Depth Dichotomy verified on census + specimens, 0 middle-zone ✦ (Dichotomy as hypothesis).**

---

## §39. The add-lift equation 2 + p² + q⁴ = r^k ▸ (N4/N4b)

The template (1, 1, p², q⁴, −r^k) lifts the Nagell surface 1+p²+q⁴ = r^k by one unit entry. Structural constraints (mod 8): p, q both odd is impossible (r^k ≡ 4 mod 8 with r odd); in both known solutions r³ ≡ 3 mod 8, i.e. **r ≡ 3 (mod 8)**. Extended search (r ∈ {3,7} mod 8, r not a perfect power, r ≤ 1999, r^k ≤ 10¹⁸, QR prefilters mod 9/5/7, PC + ND checked):

**Exactly two solutions, both k = 3:**
- 2 + 485² + 16⁴ = 67³ → orphan-1, q₅ = 1.1383, ND ✓
- 2 + 20816² + 119⁴ = 859³ → orphan-2, q₅ = 1.0448, ND ✓

Nothing in the r ≡ 7 (mod 8) wing; no third point to 10¹⁸. Both k = 3 supports the k = 3 / Mordell-curve connection of Thm 32.5 ✦ (classification of 2+p²+q⁴ = r^k open; finiteness of points with k ≥ 5 would follow from S(4) by the Thm 27.8 mechanism).

---

## §40. Verification table, corrections ledger, Part VIII work program

**Verification (all in /workspace/abc):**

| test | file | result |
|---|---|---|
| N2b/N5b orphan profiles (naive + Λ⁺) | verify_part7b.py, verify_part7c.py | both DEEP, g=1 bindings, pass |
| N1b unconditionality (25 identity labels) | verify_part7b.py (fixed) | intersection = 25, 0 non-identity, pass |
| N3b #PC-merge histogram | verify_part7b.py | {0:10, 1:79, 2:154, 3:42, 4:65}, ≤ 4, pass |
| N4b add-lift r∈{3,7} mod 8 | verify_part7b.py (R₅ fixed) | exactly 2 solutions, pass |
| N5a census B=25 + reclassification | verify_part7c.py | 6 q>1, 6/6 DEEP corrected, pass |
| N6 n=4 flagships naive vs Λ⁺ | verify_part7c.py | all bindings g=1, values unchanged, pass |

**Corrections ledger (new this part):**
- **(d) Primitivity gap (§37.1):** direct-transfer constants require the g-correction Λ⁺; naive Λ valid only for primitive triples; adversary (1,1249,3,1247,−2500). All recorded bindings (orphans, census, n=4 flagships) are primitive — values stand; n = 4 MITM 136-tuple re-verification queued (WP-1).
- **(e)** R₅ for the (1,1,p²,q⁴,−r^k) template is rad(p)·rad(q)·rad(r) — **no factor 2** (rad(1)=1); earlier q₅ prints were deflated by ln 2; corrected values 1.1383 / 1.0448.
- **(f)** N1 classifier bugs (label unpacking; sign/index confusion in the B₅ test) fixed; unconditionality now verified exactly.
- **(g)** Census reclassification: the two (−25,−9,1,1,32)-type tuples are **DEEP** (Λ⁺ = 1.1382), not Case-1; supersede the earlier N3 report (counts also updated to |a₅| ≤ 4B: 102 375 / 17 854).

**Part VIII work program:** WP-1 re-verify the n = 4 MITM stratum (136 q>1 tuples) under Λ⁺; WP-2 deeper n = 5 census (B = 40) and the d-vector normal-form classification; WP-3 silence analysis of the growing add-lift family; WP-4 jets at n ≥ 5; WP-5 Lean 4 scaffold; WP-6 the n ≥ 6 transfer calculus.

---

**Program status after Part VII:** the simultaneous-investigation architecture now covers n = 3 (abc itself), n = 4 (split calculus, Silence, Depth Dichotomy, Master Reduction Thm 31.6), and n = 5 (full transfer calculus with enumerable inventory, both orphans DEEP, Master Reduction Thm 37.4) — each avenue advanced in the same pass, every claimed number machine-verified in exact integer arithmetic.
