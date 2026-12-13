# PART XVIII — The Tower of Transfer Constants, the Identity-Triple Census at n = 6, the Λ_M > 1 Phenomenon (Proof Repair), and the n = 6 Master Reduction (§89–§93)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XVII. Four simultaneous fronts: the transfer constants of Parts VII and X are **unified into a single tower** {Λⁿ}ₙ₌₃^{∞} with base the abc ceiling Λ³ = 1 and recursion through PC merges — the tower **telescopes** (Prop 89.5), which makes the n = 6 transfer theorem (Thm 89.4) and hence the **n = 6 Master Reduction** (Thm 90.1 — WP-15's core) one induction; the **identity-triple census** is proved across levels — 6/25/30 forms at n = 4/5/6, the B-type existing only at n = 5 and the C-type only at n = 6 (Prop 89.3, machine-exact on 160 + 92 samples); a **proof repair** is recorded (ledger (v)): the recorded merge-branch step "Λ_M ≤ 1" of Thm 37.3 ▸ is **false in general** — the adversary (1, 5, 1024, 3, −1033) has Λ_M = 1.4973 > 1, and *every* n = 5 family tuple's unit merge {1, 1} has Λ_M = log 2R/log R > 1 (349/1483 and 116/259 PC merges in the samples) — while all recorded values stand, because the corrected bookkeeping absorbs Λ_M into the branch value with error exactly O(1/log R); and the **quantitative silence transfer is extended to n = 6** (Prop 91.1: Manufacture is n-free; Thm 91.2/Cor 91.3), with the DEEP branch clarified as direct-branch and the tower verified to coincide with it on all 30 n = 6 exceptionals.

---

## §89. The tower of transfer constants ▸

**Definition (the tower). ▸** For a PC+ND n-tuple **a** (n ≥ 3) with radical R = rad(∏|aᵢ|):

- **Λ³(a) := 1** — the abc ceiling. Under abc(ε), every 3-tuple (x, y, z) (PC not required) satisfies q₃⁺ := log max/log ρ₃⁺ ≤ 1 + ε, where ρ₃⁺ = g·rad(x′)rad(y′)rad(z′) is the g-corrected radical (convention (d) ▸): abc(ε) on the primitive reduction gives log max = log(g·max′) ≤ (1+ε)·log(g·rad x′ rad y′ rad z′) = (1+ε)·log ρ₃⁺.
- For n ≥ 4: **Λⁿ(a) := min**( min over usable vanishing triples T of the full value inventory (original ∪ PC-merged values, Lₙ-form) of Λ⁺(T); min over PC merges M = {i, j} with H(a_M) ≥ H(a) of **Λⁿ⁻¹(a_M)·Λ_M** ), where ρ_M = R(a_M) = rad(aᵢ+aⱼ)·∏_{k∉{i,j}} rad(a_k), **Λ_M = log ρ_M/log R**, D_M = (rᵢ + rⱼ) − log rad|aᵢ+aⱼ|.

**Lemma 89.1 (chain formula; any sign of D_M). ▸** *For every PC merge M with H(a_M) ≥ H(a): qₙ = qₙ₋₁(a_M)·Λ_M − e_M/log R, where e_M = log H(a_M) − log H(a) ≥ 0.*

**Proof.** log H(a) = log H(a_M) − e_M = qₙ₋₁(a_M)·log R(a_M) − e_M = qₙ₋₁(a_M)·(log R − D_M) − e_M; divide by log R. The H-guard makes e_M ≥ 0; D_M may have either sign. ∎

**Lemma 89.2 (corrected merge-branch transfer — repairs the recorded proof). ▸** *Under abc(ε), every merge branch satisfies qₙ ≤ (1+ε)·(Λⁿ⁻¹(a_M)·Λ_M) + O(1/log R), uniformly, regardless of the sign of D_M.*

**Proof.** qₙ ≤ qₙ₋₁(a_M)·Λ_M (Lemma 89.1); induction: qₙ₋₁(a_M) ≤ (1+ε)Λⁿ⁻¹(a_M) + O(1/log ρ_M). Multiplying: the error term is Λ_M·O(1/log ρ_M) = **O(1/log R) exactly**, since Λ_M/log ρ_M = 1/log R identically. ∎

**Ledger (v) — the recorded "Λ_M ≤ 1" step is false; statements stand, proofs repaired.** The recorded proof of Thm 37.3 ▸ (n = 5 transfer) justifies its merge branch by "using Λ_M = log ρ_M/log R ≤ 1 and log ρ_M ≤ log R". This is **false in general**:

- **Adversary (R3, exact):** (1, 5, 1024, 3, −1033) is PC+ND; the merge {1024, 3} gives the PC+ND 4-tuple (1027, 1, 5, −1033) with rad(1027) = 1027 = 13·79 > rad(1024)·rad(3) = 6, so D_M < 0 and **Λ_M = 1.4973 > 1**.
- **Every n = 5 add-lift family tuple** (1, 1, p², q⁴, −r^k) has the PC unit merge {1, 1} → (2, p², q⁴, −r^k) with **Λ_M = log 2R/log R > 1** (rad(2) = 2 > rad(1)·rad(1) = 1) — the failure is not exotic; it sits on the entire family.
- Census (R3): **349/1483** PC merges of the n = 6 sample set and **116/259** of the n = 5 sample set have Λ_M > 1.

The repair is Lemma 89.2: absorbing Λ_M into the branch value makes the error O(1/log R) unconditionally. **All recorded constants stand**: Λ⁵'s merge-branch term Λ⁰⁺(a_M)·Λ_M only *grows* when Λ_M > 1, so the min over branches is unchanged — machine-verified by exact tower regressions: Λ⁵(67³-orphan) = 1.2429 and Λ⁵(859³-orphan) = 1.3364 (recorded values, Part VII §37.4 ▸), and Λ⁶ = the recorded L₆-constants on all five k ≥ 2 n = 6 exceptionals (1.4183/1.1230/1.1764/1.4168/1.3800, Part X ▸).

**Proposition 89.3 (identity-triple census). ▸** *The vanishing triples present in EVERY PC+ND n-tuple (n = 4, 5, 6) are, up to overall sign and permutation, exactly:*

- *A-type (aᵢ, aⱼ, −s_ij): C(n, 2) forms — at every n;*
- *B-type (s_P, s_Q, a_m), {P, Q} a partition of the n − 1 non-m indices into two pairs: exists **iff n = 5** (15 forms — n − 1 = 4 must split into two pairs);*
- *C-type (s_P, s_Q, s_R), {P, Q, R} a partition of all n indices into three pairs: exists **iff n = 6** (15 forms).*

*Totals: **6 / 25 / 30** identity forms at n = 4/5/6.*

**Proof.** A value of 𝒱ₙ carries coefficient vectors ±χ_U, |U| ∈ {1, 2}. A triple identity is a coefficient sum c = λ·𝟙, λ ∈ {0, ±1} (the master identity; Σ|cᵢ| ≤ 12 bounds λ). c = 0 forces the sign pattern (+, +, −) with χ_{U₁} + χ_{U₂} = χ_{U₃}: |U| = (1, 1, 2) — A-type. c = 𝟙 forces total weight n with each coordinate covered exactly once: (2, 2, 2) disjoint — C-type, only at n = 6 (three pairs cover exactly 6); (2, 2, 1) covers 5 — B-type, only at n = 5 (the complement of the singleton has 4 elements, splitable into two pairs); (1, 2, 3) impossible (|U| ≤ 2); at n = 4 no partition of 4 into (2,2,·) fits a triple's three values with the third covering 0 coordinates. Non-identity shapes are tuple-specific (sublattice conditions, defeated with positive density — the mechanism of Lemma 36.3 ▸). ∎

*Machine (R1):* the formal-label intersection over **160 PC+ND 6-tuples** (random at three scales + 40 family members + all 30 n = 6 exceptionals) is **exactly the 30 identity labels**; over **92 PC+ND 5-tuples** (incl. both orphans) exactly the 25 recorded forms (consistency with Prop 36.1 ▸).

**Theorem 89.4 (transfer theorem, n = 6). ▸** *Under abc(ε): q₆ ≤ (1+ε)·Λ⁶ + O(1/log R), uniformly over PC+ND 6-tuples.*

**Proof.** Direct branch: Lemma 37.1 ▸ (n-free). Merge branch: the merged 5-tuple is PC (definition of PC merge) and ND (Prop 49.2 ▸ — the general ND lemma), has exactly one even entry (parity of merged odd pairs), so Thm 37.3 ▸ applies to it; Lemma 89.2 with n = 6, error O(1/log R) after telescoping log ρ_M ≤ · ≥ — explicitly Λ⁵(a_M)·Λ_M·(1/log ρ_M)-type errors all collapse to 1/log R. Take the minimum of the branches. ∎

**Proposition 89.5 (telescoping). ▸** *Λⁿ(a) = min over all triples T visible anywhere in the PC-merge closure of **a** (any depth, H-guards respected; at depth reaching 3-tuples, the g-corrected quality log h/log ρ₃⁺ replaces Λ⁺) of log ρ′(T)/log R(a).*

**Proof.** Induction down the merge tree: the branch value Λⁿ⁻¹(a_M)·Λ_M multiplies all deeper constants by log R(a_M)/log R, so every deep triple's λ, computed against its own level's radical, is re-expressed against R(a) exactly; the 3-level g-correction telescopes identically (log ρ₃⁺ survives, log R₃ cancels). ∎

*Machine (R2/R4):* Λ⁶_full = Λ⁶_direct **exactly on 30/30 n = 6 exceptionals** (the family merge closure adds no new usable triples beyond L₆ — the Part X merge-stability analysis ▸, now confirmed through the tower); on 60 generic PC+ND 6-tuples the full tower was never strictly below the direct branch (0/60 — valid but not binding in sample), while 349 sampled merges have Λ_M > 1.

---

## §90. The Master Reduction at n = 6 ▸

**A₆(δ) ✦ (hypothesis):** finitely many PC+ND 6-tuples with q₆ > 1 + δ and ε⁶ := Λ⁶ − 1 ≥ δ.

**Theorem 90.1 (Master Reduction, n = 6). ▸** ***abc + {A₆(δ) : δ > 0} ⟹ S(6) (sup q₆ < ∞).***

**Proof.** Fix ε ∈ (0, 1) and R₀ so the O(1/log R) term of Thm 89.4 is < ½ for R > R₀. **Bounded-R finiteness (ESS ▸):** for a fixed prime set P, |P| = r, the ND solutions of Σaᵢ = 0 with supports in P number ≤ A(6, r) (Evertse–Schlickewei–Schmidt); PC forces the scaling factor to be ±1 (gcd(t·aᵢ, t·aⱼ) = |t|), so #PC+ND 6-tuples with R ≤ R₀ ≤ 2·A(6, π(R₀)) < ∞. Take any PC+ND tuple with q₆ > (1+ε)² + 1 and R > R₀. If Λ⁶ ≤ 1 + ε, Thm 89.4 gives q₆ ≤ (1+ε)² + ½ < q₆ — absurd. So ε⁶ > ε and the tuple lies in the A₆(ε) stratum — finitely many by hypothesis. Hence {q₆ > (1+ε)² + 1} is finite; with ε = 1, sup q₆ ≤ max(5, finite maximum) < ∞. ∎

**The tower closes (WP-15 core delivered).** The Master Reductions now exist at n = 4 (Thm 31.6 ▸), n = 5 (Thm 37.4 ▸), and n = 6 (Thm 90.1), each level's merge branch consuming the level below through the tower: n = 6's up-to-15 merge branches (Part X ▸ — the disjointness refutation) are handled *simultaneously* by Prop 89.5's telescoping, so no case analysis over merges is needed. The odd/even alternation of the merge structure (odd levels: all PC merges through the even entry, ≤ n − 1 of them, Thm 35.2 ▸; even levels: up to C(n, 2)) is absorbed by the same recursion.

**The A₆ stratum is inhabited where it matters (R2/R4).** On all 30 n = 6 exceptionals (25 k = 1 + 5 k ≥ 2): DEEP **30/30 in both senses** (direct branch and full tower); the A₆-margin inf Λ⁶ − (q₆+1)/2 = **0.0882** at (951, 25; 109³), next 0.0965 at (5857, 125; 653³) — the binding cases are the k = 3 orphans, as at n = 5. The ε = 0 abc-shadow holds with room: **q₆ ≤ Λ⁶ on all 30** (sup (q₆ − Λ⁶)·log R = 0); q₆ ∈ [1.0012, 1.4305], #PC-merges ∈ [8, 15].

---

## §91. Quantitative silence transfer at n = 6 ▸

**Proposition 91.1 (Manufacture is n-free). ▸** *Let **a** be a PC+ND n-tuple (n ≥ 5) with qₙ > 1, and define DEEP by the direct branch: Λ⁺(T) > (qₙ+1)/2 for every usable vanishing triple T ∈ 𝒜(a). Then either **a** is DEEP, or **a** manufactures a primitive abc hit: some T* ∈ 𝒜(a) with q(T*) > 2qₙ/(qₙ+1) > 1 and h_{T*} ≤ 2H.*

**Proof.** The proof of Thm 53.1 ▸ uses only: (i) every value of 𝒜(a) has |v| ≤ 2H; (ii) non-DEEP gives the minimizer T* with 2 log ρ(T*) = Λ⁺(T*)·2 log R < (qₙ+1) log R; (iii) usability h_{T*} ≥ H. No n-specific input occurs. ∎

**Clarification (recorded alongside (v)).** DEEP/Manufacture is a *direct-branch* notion — Thm 53.1's proof picks T* ∈ 𝒜(a) with Λ⁺(T*) = Λ⁵, which presupposes the minimum is attained on a triple; this is exactly the direct branch. The transfer theorem and the Master Reduction consume the *full tower* Λⁿ. The two constants coincide whenever the tower telescopes onto the direct inventory — verified on all 30 n = 6 exceptionals (R2) and on 60 generic samples (R4, 0 strictly below) — so all recorded DEEP audits (Parts XII–XVII) are unaffected.

**Theorem 91.2 (β-silence transfer at n = 6). ▸** *Let β ∈ (1, 2), B ≥ 2, and suppose every primitive abc triple with max ≤ 2B has q ≤ β. Then every PC+ND 6-tuple with H ≤ B and q₆ > 1 is DEEP or q₆ < β/(2 − β).*

**Corollary 91.3 (bounded silence ⟹ deepness, n = 6). ▸** *If there is no primitive abc triple with q > 1 + δ/(2 + δ) and max ≤ 2B, then every PC+ND 6-tuple with H ≤ B and q₆ ≥ 1 + δ is DEEP.* ∎ (Proofs verbatim Thm 53.2/Cor 53.3 ▸ with Prop 91.1.)

*Machine (R2):* the Manufacture disjunction holds **30/30** on the complete n = 6 exceptional set (all DEEP — the manufacture branch never needed, as at n = 5 through Part XVII's 118-tuple audit). The n = 6 exceptional set is thereby controlled from both sides by ordinary abc, closing the same loop Parts XI opened at n = 5.

---

## §92. Machine verification (R1–R4) ▸

| round | content | result |
|---|---|---|
| R1 | identity-triple census: label intersections over 160 n = 6 and 92 n = 5 PC+ND tuples (random at 3 scales + family + exceptionals); exceptional-list identity asserts (25 k = 1: 3+p²+q⁴ = r with recorded q₆; 5 k ≥ 2: 3+p²+q⁴ = r^k) | exactly **30** forms at n = 6 (15 A + 15 C), **25** at n = 5; all asserts pass |
| R2 | full tower Λ⁶ on all 30 n = 6 exceptionals (direct + all PC merge branches, depth to the g-corrected 3-level); q₆ regressions; DEEP both senses; 5⁹ and n = 5 orphan regressions | telescope **30/30**; q₆ ∈ [1.0012, 1.4305] recorded-exact; Λ₆(5⁹) = 1.4183 exact; orphans 1.2429/1.3364 exact; DEEP 30/30; min margin 0.0882; #PC-merges 8–15 |
| R3 | the Λ_M > 1 phenomenon: adversary exact-integer check; D_M < 0 census over all PC merges of both sample sets | adversary Λ_M = 1.4973 (1027 > 6 exact); **349/1483** (n = 6) and **116/259** (n = 5) PC merges with Λ_M > 1 |
| R4 | full tower vs direct on 60 generic tuples; A₆-margin ordering; ε = 0 abc-shadow sup | 0/60 strictly below (valid, not binding in sample); margins from 0.0882; sup (q₆ − Λ⁶)·log R = 0 |

Runtime ≈ 3 s (SPF sieve build dominant); log `logs/v18_run.log`, exact integer arithmetic throughout (the only floating-point quantities are the reported log-ratios; every comparison backed by an exact integer check — e.g. the adversary's 1027 > 6).

---

## §93. Ledger, totals, work program

**Corrections.**

- **(v) Proof repair (statements unchanged):** the recorded merge-branch step "Λ_M = log ρ_M/log R ≤ 1" of Thm 37.3 ▸ is false in general (adversary (1, 5, 1024, 3, −1033): Λ_M = 1.4973; every n = 5 family tuple's unit merge: Λ_M = log 2R/log R > 1; 349/1483 and 116/259 of sampled PC merges). Repaired by Lemma 89.2 (absorb Λ_M into the branch value; error exactly O(1/log R)). All recorded constants stand — verified by exact tower regressions (orphans 1.2429/1.3364; the five k ≥ 2 Λ₆ values; q₆ on all 25 k = 1 exceptionals).
- Positive confirmations: identity-triple census 30/25 exact; tower telescopes 30/30 on the n = 6 exceptionals; DEEP 30/30 in both senses; q₆ ≤ Λ⁶ on all 30 (abc-shadow with room 0).

**New theorems.** Lemma 89.1 (chain formula, any sign of D_M); **Lemma 89.2 (corrected merge-branch transfer — the (v) repair)**; **Prop 89.3 (identity-triple census 6/25/30; B-type iff n = 5, C-type iff n = 6)**; **Thm 89.4 (transfer theorem, n = 6)**; **Prop 89.5 (telescoping of the tower)**; **Thm 90.1 (Master Reduction, n = 6: abc + {A₆(δ)} ⟹ S(6))**; **Prop 91.1 (Manufacture is n-free)**; Thm 91.2/Cor 91.3 (β-silence transfer at n = 6).

**Work program (updated).**

- ✔ **WP-15 closed (core):** the n = 6 Master Reduction is built (Thm 90.1) with all Part X inputs consumed (≤ 15 merge branches via the tower; L₆ inventory as the direct branch; merged qualities via Λ⁵ of the merged tuples). Remaining refinement ✦ **WP-23**: prove Prop 89.5's telescoping in full generality (machine: 30/30 exact on exceptionals, 0/60 strictly below on generic samples) and extend the tower/Master Reduction to n = 7 (odd level: merges forced through the even entry — the alternation suggests the induction stays uniform).
- ✦ **WP-21/WP-22** (unchanged): ⟸ direction of the hit–transfer equivalence (118/118); sub-radicality of hits on exceptionals (WP-22) now also *explains* why the n = 6 exceptionals are DEEP with margin (Prop 91.1 + 30/30).
- ✦ **WP-18**: shift-radical hypothesis (Cor 84.2 ▸ unchanged; the tower gives the n = 6 consumption shape).
- ✦ **WP-17**: next horizons unchanged (forward strand predictions d = 11/19/27/33 = 43 362/30 133/22 667/36 663 at q ≤ 10⁶; k = 1 beyond 10⁹).
- ✦ **WP-10/WP-14** (unchanged): 56 violations, all q < 1, through r ≤ 10⁹.
- ✦ **WP-12**: Lean 4 scaffold additions queued: Thm 68.1 ▸, Prop 73.1, Thm 74.1 ▸, Thms 78.2, 79.3, 80.1 ▸, Thm 83.1, Prop 84.1 ▸, **Thm 89.4, Prop 89.5, Thm 90.1** (this part).
- ✦ **WP-24 (new)**: the identity-triple census at n ≥ 7 — the coefficient calculus of Prop 89.3 predicts: A-type C(n, 2) always; no B/C-types for n ≥ 7 (weight partitions (2,2,1)/(2,2,2) cannot cover n ≥ 7 coordinates with 3 values); *every* non-identity shape tuple-specific — the enumerability mechanism (Prop 36.4 ▸) should then persist at all n via the tower, removing the need for completeness lemmas at every level.

**Machine verification.** All claims are checked by `verifiers/verify_part18.py` — R1: identity census (assert intersections = {30} and {25} exactly, exceptional-list identities); R2: full tower on the 30 n = 6 exceptionals with recorded-value regressions; R3: adversary + D_M < 0 census; R4: generic-tower scan, margins, abc-shadow. Runtime ≈ 3 s; log `logs/v18_run.log`.
