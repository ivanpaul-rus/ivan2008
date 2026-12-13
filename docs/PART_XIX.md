# PART XIX — The Universal Identity Census at All n (the Vacuum at n ≥ 7), the Odd-Level Merge Structure, the Tower at n = 7 with Full Telescoping, and the n = 7 Master Reduction (§94–§98)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XVIII. Four simultaneous fronts: the **identity-triple census is completed at every n ≥ 4** by the coefficient calculus (Thm 94.1): A-type C(n, 2) forms at every n, the D-type (2,1,1 full-sum) **iff n = 4**, the B-type iff n = 5, the C-type iff n = 6, and **nothing but A-type for all n ≥ 7** (Cor 94.3 — the *identity vacuum*), machine-exact against a brute-force signed enumeration at n = 4..10 and against label intersections on 63 + 92 + 160 + 86 + 227 samples; a **proof repair is recorded (ledger (w))**: Prop 89.3's n = 4 total is **12, not 6** (its λ = 1 case omitted the (2,1,1) full-sum family; the n = 5/6 counts 25/30 and every downstream conclusion stand); the **odd-level merge structure is proved** (Cor 95.2: at odd n every PC merge consumes the even entry — ≤ n − 1 branches, children all-odd; Prop 95.3: the tower levels alternate), giving the **tower Λ⁷** (Thm 95.4) with the **full telescoping now proved and machine-exact** (Prop 96.1: recursive tower ≡ fully telescoped chain minimum on 86/86 + 44/44 tuples, any sign of D_M), whence the **n = 7 Master Reduction** (Thm 96.2: abc + {A₇(δ)} ⟹ S(7) — WP-23's core) and **enumerability through the tower at all n** (Cor 96.3 — WP-24's structural half); and the **first n = 7 data** are logged: family census 3 492 PC+ND tuples at r ≤ 10⁶ with **3 members of q₇ > 1** (family record q₇ = 1.0786), D_M < 0 on **235/377** sampled odd-level PC merges (the ledger (v) phenomenon is *stronger* at odd levels), and merge-branch liveness 31/86 (vs 0/60 at n = 6).

---

## §94. The universal identity census at all n ▸

**Definition (labels; as in Parts XI and XVIII).** For a zero-sum PC+ND n-tuple **a** the value set is V(**a**) = {±aᵢ} ∪ {±(aᵢ + aⱼ)}. A *coefficient vector* of a value v ∈ V is a vector c ∈ {−1, 0, 1}ⁿ with v = Σᵢ cᵢaᵢ; the value set carries exactly the vectors ±eᵢ (singletons) and ±χᵢⱼ = ±(eᵢ + eⱼ) (pairs). A *label* is a triple of sign-normalized coefficient vectors (canon c₁, canon c₂, canon c₃), canon c = max(c, −c) lexicographically, arising from a vanishing triple x + y + z = 0 of value-set elements. A label is *universal* if it occurs at **every** pair-nondegenerate PC+ND zero-sum n-tuple (pair-nondegenerate: aᵢ + aⱼ ≠ 0 for all i < j — the reducible ±1-cancellation stratum is excluded, as in Parts VII/XI).

**Lemma 94.0 (master identity). ▸** *A label is universal iff its coefficient vectors admit signs with c₁ ± c₂ ± c₃ = λ·𝟙 for some λ ∈ {0, ±1}.* *Proof.* A triple of values sums to zero at the tuple **a** iff Σₖ Σᵢ (cₖ)ᵢaᵢ = 0; universality forces the linear form Σₖcₖ to vanish on the full hyperplane Σaᵢ = 0, i.e. Σₖcₖ = λ𝟙. Each coordinate of Σₖcₖ is a sum of ≤ 3 signs, so |λ| ≤ 3; λ = ±2 requires total weight ≥ 2n ≥ 8 > Σ|cₖ|ᵢ ≤ 6. ∎

**Theorem 94.1 (complete universal census). ▸** *For n ≥ 4 the universal labels are, up to sign and permutation, exactly:*

- *A-type (eᵢ, eⱼ, χᵢⱼ): C(n, 2) forms — at every n;*
- *D-type (eₘ, eᵢ, χⱼₖ), {j, k} = [n] ∖ {m, i}: 6 forms — exists **iff n = 4**;*
- *B-type (eₘ, χ_P, χ_Q), {P, Q} a partition of [n] ∖ {m} into two pairs: 15 forms — exists **iff n = 5**;*
- *C-type (χ_P, χ_Q, χ_R), {P, Q, R} a partition of [n] into three pairs: 15 forms — exists **iff n = 6**.*

***In particular, for every n ≥ 7 the universal labels are exactly the C(n, 2) A-type forms.***

**Proof.** λ = 0: c₁ + c₂ + c₃ = 0 with each cₖ ∈ {±eᵢ, ±χᵢⱼ}. If both c₁, c₂ are singletons σeᵢ, τeⱼ: i = j gives c₃ = (σ + τ)eᵢ ∉ the set (0 or ±2eᵢ); i ≠ j gives c₃ = σeᵢ + τeⱼ, which lies in the set iff σ = τ (then c₃ = −σχᵢⱼ — the A-type; σ = −τ is a mixed-sign pair, not a value vector). If c₁ = σχᵢⱼ and c₂ = τeₘ: m ∈ {i, j} collapses to the A-type after re-labeling (τ = −σ: c₃ = −σeⱼ with c₂ = −σeᵢ); m ∉ {i, j} gives support 3. Two pair-vectors give ±2χ, mixed support, or support 4 — none in the set. So λ = 0 ⟺ A-type. λ = ±1: every coordinate must have net sign λ; a coordinate covered twice has net ∈ {0, ±2} ≠ ±1, so the three supports are **disjoint**, each of size 1 or 2, with all signs = λ, and their union is [n]. Hence n = |supp|₁ + |supp|₂ + |supp|₃ ∈ {3, 4, 5, 6} with weight partitions: (2, 1, 1) → D-type, only n = 4 (choose the pair: C(4, 2) = 6); (2, 2, 1) → B-type, only n = 5 (singleton: 5; pair-partition of the remaining 4: 3 → 15); (2, 2, 2) → C-type, only n = 6 (pair-partitions of 6: 15); (1, 1, 1) would be n = 3, outside the statement. For n ≥ 7 no partition of n into three parts of size ≤ 2 exists — both cases yield only A-type. Conversely every listed form is realized at every pair-nondegenerate zero-sum tuple: its three values lie in V (nonzero by pair-nondegeneracy) and sum to 0 identically (λ = 0) or to the total sum = 0 (λ = 1). ∎

**Corollary 94.2 (totals). ▸** *The census sizes at n = 4, 5, 6, 7, 8, 9, 10 are 12, 25, 30, 21, 28, 36, 45 — i.e. 6 + 6, 10 + 15, 15 + 15, then exactly C(n, 2).*

**Corollary 94.3 (the identity vacuum at n ≥ 7). ▸** *For n ≥ 7 the only vanishing triples present in every PC+ND n-tuple are the trivial A-type identities aᵢ + aⱼ − (aᵢ + aⱼ) = 0. Every other vanishing triple is a tuple-specific sublattice condition.*

**Proof repair — ledger (w). ▸** Part XVIII's Prop 89.3 recorded the n = 4 total as **6**. Its λ = 1 case analysis enumerated only the weight shapes (2,2,·) and omitted **(2,1,1)** — which covers all n = 4 coordinates exactly once and yields 6 further universal labels (eₘ, eᵢ, χⱼₖ) with {j,k} the complement of {m,i}: the full-sum identities aₘ + aᵢ + (aⱼ + aₖ) = 0. The corrected total is **12** (6 A + 6 D). The n = 5/6 counts are untouched — (2,1,1) covers only 4 < 5, 6 coordinates — and both were machine-exact on samples; Prop 36.1, the B-iff-n=5 / C-iff-n=6 dichotomy, the vacuum prediction of §93, and all downstream conclusions stand. The D-type is the n = 4 shadow of the n = 5 B-type: both are c = 𝟙 (full-sum) identities, differing only in the weight partition — which is why the census is 12 = 6 + 6 at n = 4, symmetric to 25 = 10 + 15 at n = 5 (A + B) rather than to the A-only pattern that begins at n = 7.

**Proposition 94.3 (machine-exactness). ▸** *An independent brute-force enumeration of all signed coefficient-vector triples with Σ ∈ {0, ±𝟙} reproduces the constructive census exactly at n = 4..10 (sizes 12/25/30/21/28/36/45); the label intersections over 63, 92, 160, 86, 227 pair-nondegenerate PC+ND samples at n = 4, 5, 6, 7, 8 equal the constructive sets exactly (including all family members and, at n = 6, all 30 exceptionals).*

*Remark (Manufacture at n ≥ 7).* The vacuum says the Manufacture template has **no forced auxiliary structure at n ≥ 7**: the only universal triples are the trivial ones consumed by the direct branch. Machine (R4): a generic 7-tuple carries mean 57.3 non-A labels (max 180; 13/86 tuples with none), and non-A labels are shared across independent random tuples in 68/190 pairs — subloci overlap, but the intersection over all samples is exactly A-type: each non-A label lives on a finite union of proper hyperplanes (the Lemma 36.3 ◂ defeat mechanism), none universal.

---

## §95. The odd-level merge structure ▸

**Lemma 95.1 (parity dichotomy). ◂** *A PC zero-sum n-tuple has all entries odd iff n is even, and exactly one even entry iff n is odd.* (Part X, Thm 49.1: PC forces ≤ 1 even entry; the sum being zero forces an even number of odd entries.) Machine: holds on all 628 samples at n = 4..8.

**Corollary 95.2 (odd-level PC merges consume the even entry). ▸** *At odd n, every PC merge of a PC+ND n-tuple merges the even entry with an odd entry. Consequently there are at most n − 1 PC merges, and every merged child is an all-odd (n − 1)-tuple.*

**Proof.** Merging two odd entries gives s = aᵢ + aⱼ even while the child retains the even entry — two even entries share the factor 2, contradicting PC. So every PC merge involves the even index (≤ n − 1 pairs), and the child's entries s = even + odd = odd and n − 2 odds are all odd. ∎

*Machine (R2):* on all 86 sampled PC+ND 7-tuples every PC merge consumes the even entry; #PC-merges per tuple ∈ [1, 6] (the bound n − 1 = 6 is attained); all children all-odd.

**Proposition 95.3 (alternation of the tower levels). ▸** *Along any PC-merge chain the levels alternate between the two parity states: odd levels carry exactly one even entry and all their PC merges consume it; even levels are all-odd and their PC merges (odd + odd → even s) create the unique even entry of the next odd level. With the H-guard (child height ≥ parent height) composed level-wise, the branching factor is ≤ C(n, 2) at level n and ≤ n − 1 at odd n.*

**Theorem 95.4 (the tower at n = 7; chain formula at the odd level). ▸** *For PC+ND 7-tuples define*

  Λ⁷(**a**) = min( min over the L₇ inventory of Λ⁺,  min over PC+ND H-guarded merges **w** of Λ⁶(**w**)·Λ_M ),  Λ_M = log ρ_M / log R,  ρ_M = R(**w**).

*Then the chain formula q₇ = q₆(**w**)·Λ_M − e_M/log R holds for every branch, for any sign of D_M* (Lemma 89.1 and the repaired Lemma 89.2 ◂ are level-free: the ledger (v) repair absorbed Λ_M into the branch value with error exactly O(1/log R), independently of the level's parity).

*Machine (R2/R3):* the D_M < 0 phenomenon is **stronger at the odd level**: 235/377 sampled n = 7 PC merges have Λ_M > 1 (rad(s) > rad(aᵢ)·rad(aⱼ)), against 116/259 = 45% at n = 5 and 349/1483 = 24% at n = 6 (both regressions reproduced exactly). The odd level is precisely where the absorbed bookkeeping does the most work — and Prop 96.1 below verifies it exactly.

---

## §96. Full telescoping at n = 7 and the Master Reduction (WP-23 core) ▸

**Proposition 96.1 (full telescoping at n = 7). ▸** *Λ⁷(**a**) equals the minimum, over all merge chains **a** → **w**₆ → **u**₅ → **v**₄ → (t₃) (PC+ND-filtered with H-guards at every level; at 4 → 3 the PC-free g-corrected merges of tower4), of the fully telescoped leaf value log ρ′/log R(**a**), where ρ′ = ρ₃⁺(t₃) for 4 → 3 leaves and ρ′ = ρ(t) for direct leaves t in the L₄(**v**₄)…L₇(**a**) inventories.*

**Proof.** Induction down the chain: a level-k branch value is (level-(k−1) value)·log Rₖ₋₁/log Rₖ, so every leaf's λ, computed against its own level's radical, is re-expressed against R(**a**) by the exact cancellation log ρ′/log R₄ · log R₄/log R₅ ⋯ log R₆/log R₇ = log ρ′/log R(**a**); the 4 → 3 g-correction telescopes identically (log ρ₃⁺ survives, log R₃ cancels) — Prop 89.5 ◂ is level-free, and at n = 7 the recursion bottoms out after four steps (7 → 6 → 5 → 4 → 3). ∎

*Machine (R3/R4):* an **independently implemented** fully telescoped chain search (each leaf evaluated directly as log ρ′/log R(a), no intermediate radical ratios) agrees with the recursive tower7 to < 10⁻⁹ on **86/86** sampled and **44/44** family 7-tuples — through merge trees containing hundreds of D_M < 0 branches. This upgrades Prop 89.5 from machine-checked-on-exceptionals to *proved and machine-exact on generic input*.

**Assumption A₇(δ) ✦ (hypothesis):** finitely many PC+ND 7-tuples with q₇ > 1 + δ and ε₇ := Λ⁷ − 1 ≥ δ.

**Theorem 96.2 (Master Reduction, n = 7). ▸** ***abc + {A₇(δ) : δ > 0} ⟹ S(7) (sup q₇ < ∞).***

**Proof.** Verbatim Thm 90.1 with Λ⁷ in place of Λ⁶. Direct branch: Lemma 37.1 ◂ (n-free). Merge branches: ≤ 6 of them (Cor 95.2), each child an all-odd PC+ND 6-tuple (Prop 49.2 ◂), each branch value Λ⁶(**w**)·Λ_M with the absorbed bookkeeping of Lemma 89.2 ◂ — total error O(1/log R) after the telescoping of Prop 96.1, which is now proved rather than recorded. Bounded-R finiteness: ESS ◂ at n = 7 (ND solutions with supports in a fixed prime set P number ≤ A(7, |P|)); PC forces the scaling factor ±1. Any PC+ND 7-tuple with q₇ > (1+ε)² + 1 and R > R₀ has Λ⁷ > 1 + ε (else Thm 95.4's O(1/log R) bound contradicts q₇), so it lies in the finite A₇(ε) stratum. Hence sup q₇ ≤ max((1+ε)² + 1, finite) < ∞. ∎

**Corollary 96.3 (enumerability through the tower; WP-24 structural half). ▸** *For every n ≥ 4 the level-n transfer candidate set — the direct Lₙ inventory plus the PC+ND H-guarded merge children, ≤ C(n, 2) of them (≤ n − 1 at odd n) — is finite and recursively enumerable through the tower; by the vacuum (Cor 94.3) no level n ≥ 7 contributes any forced auxiliary structure, so the completeness analyses of Parts IX/XVI (Props 36.4, 78.2, 79.3 ◂) remain the entire forced structure of the whole tower, at every level.*

**First n = 7 data (WP-25 inputs). ▸** The identity family (1, 1, 1, 1, p², q⁴, −r), r = 4 + p² + q⁴ ≤ 10⁶, has **3 492** PC+ND members with q₇ ∈ [0.5832, 1.0786] — **3 with q₇ > 1**:

| q₇ | tuple | identity |
|---|---|---|
| **1.0786** | (1, 1, 1, 1, 1, 4⁴, −261) | 5·1 + 256 = 261 = 3²·29 |
| 1.0583 | (1, 1, 1, 1, 193², 16⁴, −102789) | 4 + 193² + 16⁴ = 102789 = 3⁷·47 |
| 1.0395 | (1, 1, 1, 1, 13², 18⁴, −105149) | 4 + 13² + 18⁴ = 105149 = 11³·79 |

On the 44 sampled family tuples the full-tower margins Λ⁷ − (q₇+1)/2 are positive 44/44, and the abc-shadow sup (q₇ − Λ⁷)·log R = 0 on all 86 + 44 audited tuples (the transfer defect is empirically O(1/log R) with room to spare). Merge-branch liveness: the full tower is strictly below the direct branch on 31/86 generic 7-tuples (against 0/60 at n = 6 — the odd level's even-entry branches are genuinely alive, exactly as the absorbed-Λ_M bookkeeping predicts).

---

## §97. Machine verification ▸

All claims are checked by `verifiers/verify_part19.py` (machinery = Parts XVI–XVIII block; new: tower7, the independent fully telescoped chain search tel_level/tower7_tel, the generalized census id_labels with the D-type, and the brute-force signed enumeration brute_universal).

| Round | Content | Result |
|---|---|---|
| R1 | universal census: brute-force signed enumeration vs constructive census at n = 4..10; label intersections over 63/92/160/86/227 pair-nondegenerate PC+ND samples at n = 4..8 (random at three scales + families + all 30 n = 6 exceptionals + both orphans) | sizes 12/25/30/21/28/36/45, brute ≡ constructive at all seven n; intersections **exactly** 12 (n = 4 — **ledger (w)**), 25, 30 (regressions), **21 and 28 = C(n,2) A-only (vacuum)** |
| R2 | parity dichotomy on all 628 samples; n = 7 PC-merge structure (even-entry consumption, ≤ 6 merges, all-odd children); D_M < 0 census at n = 5/6/7 with exact Part XVIII replication (seed 181) | dichotomy 628/628; every n = 7 PC merge consumes the even entry, #merges ∈ [1, 6]; **Λ_M > 1: 235/377 (n = 7), 349/1483 and 116/259 regress exact** |
| R3 | tower Λ⁷ on 86 7-tuples vs the independent fully telescoped chain search; liveness; abc-shadow; A₇ margins; recorded-value regressions (orphan Λ⁵, 5⁹ Λ⁶, k = 1 record q₆) | telescoping **86/86 exact (< 10⁻⁹)**; liveness 31/86; sup (q₇ − Λ⁷)·log R = 0; margins ∈ [−0.3764, 0.5955] off-stratum; Λ⁵(67³) = 1.2429, Λ⁵(859³) = 1.3364, q₆ = 1.3339/Λ₆ = 1.4183 at 5⁹, q₆ = 1.4305 record — all exact |
| R4 | n = 7 family census (r ≤ 10⁶): PC+ND count, q₇ range, q₇ > 1 members; tower + telescoping on 44 sampled; non-A label census (vacuum in action) | **3 492 members, q₇ ∈ [0.5832, 1.0786], 3 with q₇ > 1** (table §96); telescoping 44/44; family margins positive 44/44; non-A labels mean 57.3/max 180, 0 on 13/86 tuples; non-A sharing 68/190 pairs (subloci, none universal) |

Runtime ≈ 8 s; log `logs/v19_run.log`.

---

## §98. Ledger, new theorems, work program

**Corrections ledger entry (w). ▸** *Part XVIII Prop 89.3's n = 4 identity census undercounts: the total is **12, not 6**.* The λ = 1 (full-sum) case of its proof enumerated only weight shapes (2,2,·) and omitted (2,1,1), which covers all 4 coordinates exactly once — the 6 universal labels (eₘ, eᵢ, χⱼₖ), {j,k} = [4] ∖ {m,i}, i.e. the identities aₘ + aᵢ + aⱼ + aₖ = 0 (the total sum split as 1 + 1 + 2 weights). Machine: the label intersection over 63 pair-nondegenerate PC+ND 4-tuples is exactly these 12 forms, and the brute-force signed enumeration (n = 4..10) confirms 12/25/30/21/28/36/45. Unaffected: the n = 5/6 counts (25/30 — machine-exact, re-verified on 92 + 160 samples), the B-iff-n=5 / C-iff-n=6 dichotomy, the vacuum prediction at n ≥ 7 (now proved, Thm 94.1), and every downstream application (the census feeds only the *vacuum* and the n = 5/6 Manufacture analyses). With (w) the census table reads: **12 / 25 / 30 / C(n,2) for n ≥ 7** (D-type iff n = 4, B-type iff n = 5, C-type iff n = 6).

**New theorems.** Lemma 94.0 (master identity); **Thm 94.1 (complete universal census at all n ≥ 4)**; Cor 94.2 (totals 12/25/30/C(n,2)); **Cor 94.3 (identity vacuum at n ≥ 7)**; Prop 94.3 (brute-force + intersection machine-exactness); **Cor 95.2 (odd-level PC merges consume the even entry)**; **Prop 95.3 (alternation of tower levels)**; Thm 95.4 (tower Λ⁷, chain formula at the odd level); **Prop 96.1 (full telescoping at n = 7 — proved, machine-exact 130/130)**; **Thm 96.2 (Master Reduction, n = 7: abc + {A₇(δ)} ⟹ S(7))**; **Cor 96.3 (enumerability through the tower at all n)**.

**Work program (updated).**

- ✔ **WP-24 closed (core):** the universal identity census is proved at every n ≥ 4 (Thm 94.1) — A-type C(n, 2) always; D-type iff n = 4; B-type iff n = 5; C-type iff n = 6; **vacuum at n ≥ 7** (Cor 94.3), machine-exact at n = 4..10 (brute force + intersections). The structural half of enumerability (no forced auxiliary structure above level 6) is Cor 96.3.
- ✔ **WP-23 closed (core):** telescoping is proved level-free and machine-exact at n = 7 (Prop 96.1, 130/130); the odd-level merge structure is Cor 95.2/Prop 95.3; the tower extends to Λ⁷ (Thm 95.4) and delivers the **n = 7 Master Reduction** (Thm 96.2). Remaining refinement ✦ **WP-25 (new)**: the n = 7 exceptional census — scale the family (1,1,1,1,p²,q⁴,−r) beyond r ≤ 10⁶ (3 492 members, 3 with q₇ > 1, family record **q₇ = 1.0786**), add k ≥ 2 shapes (r^k = 4 + p² + q⁴), tower-audit every q₇ > 1 find with DEEP (direct-branch) classification, and hunt off-family PC+ND 7-tuples; the A₇(δ) stratum of Thm 96.2 is then data-backed exactly as A₅/A₆ are.
- ✦ **WP-26 (new)**: Lean 4 formalization of this part's lattice: Thm 94.1 (+ Cor 94.3), Cor 95.2, Prop 96.1, Thm 96.2 (queued onto WP-12's scaffold).
- ✦ **WP-21/WP-22** (unchanged): ⟸ direction of the hit–transfer equivalence (118/118); no super-radical hits on exceptionals (118/118).
- ✦ **WP-18** (unchanged): shift-radical hypothesis (Cor 84.2 ◂; the tower now consumes it at n = 5, 6, 7 uniformly).
- ✦ **WP-17** (unchanged): forward strand predictions d = 11/19/27/33 = 43 362/30 133/22 667/36 663 at q ≤ 10⁶; (γ2) beyond 10⁶; k = 1 beyond 10⁹.
- ✦ **WP-10/WP-14** (unchanged): 56 criterion violations, all q < 1, through r ≤ 10⁹.
- ✦ **WP-12**: Lean additions queued: Thm 94.1, Cor 95.2, Prop 96.1, Thm 96.2 (this part), on top of the Part XVIII queue (Thm 89.4, Prop 89.5, Thm 90.1).

**Machine verification.** All claims are checked by `verifiers/verify_part19.py` — R1: universal census (brute-force ≡ constructive at n = 4..10; intersections 12/25/30/21/28 exact); R2: parity dichotomy + odd-level merge structure + D_M census with exact Part XVIII replication; R3: tower Λ⁷ vs fully telescoped chains (86/86), liveness, abc-shadow, recorded-value regressions; R4: n = 7 family census (3 492 members, 3 with q₇ > 1), tower + telescoping 44/44, non-A label census. Runtime ≈ 8 s; log `logs/v19_run.log`.
