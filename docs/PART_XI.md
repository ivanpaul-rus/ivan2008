# PART XI — The Manufacture Theorem, Extended Family Census, and the Hit-Driven Avenue (§53–§56)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–X. This part opens a *new* avenue — the **hit ↔ tuple duality** — and closes it against the machine on three simultaneous fronts: the Manufacture audit (Q1), the extended family census to r ≤ 49 999 (Q2), and the first inverse (hit-driven) search (Q3). One transcription error in Part X is corrected (ledger (o)).

---

## §53. The Manufacture Theorem and the hit ↔ tuple duality ▸

Fix a PC+ND 5-tuple **a** = (a₁, …, a₅), Σaᵢ = 0, with H = max|aᵢ|, R = ∏rad|aᵢ|, q₅ = log H/log R. Recall the **value set** 𝒱(a) = {±aᵢ} ∪ {±(aᵢ+aⱼ) : i<j, aᵢ+aⱼ ≠ 0} (both signs — Part X lesson) and the **full triple inventory**

  𝒯(a) = {(x, y, z) ∈ 𝒱(a)³ : x+y+z = 0, max|xᵢ| ≥ H},

whose elements are the **usable** triples. For T = (x, y, z) write g = gcd(x, y, z), (x′, y′, z′) = T/g, ρ(T) = g·rad(x′)rad(y′)rad(z′) (the Λ⁺ base), ρ′(T) = rad(x′)rad(y′)rad(z′) (the primitive radical), h_T = max|x, y, z|, and

  Λ⁺(T) = log ρ(T)/log R,  q(T) = log h_T/log ρ′(T)  (primitive abc-quality).

Λ⁵ = min_{T∈𝒯(a)} Λ⁺(T) when 𝒯(a) ≠ ∅ (the minimum is attained — 𝒯(a) is finite); if 𝒯(a) = ∅ set Λ⁵ = ∞, which makes the tuple DEEP vacuously. DEEP ⟺ ε = Λ⁵ − 1 ≥ (q₅−1)/2 (Part VII).

**Lemma 53.0 (Inventory non-emptiness when it matters).** *For every partition {i,j} | {k} | {l,m} of {1,…,5} with aᵢ+aⱼ ≠ 0 (guaranteed by ND), the triple (aᵢ+aⱼ, a_k, a_l+a_m) lies in 𝒱(a)³, sums to zero, and is usable whenever max(|aᵢ+aⱼ|, |a_k|, |a_l+a_m|) ≥ H.* Hence 𝒯(a) ≠ ∅ for every tuple possessing at least one such coarse partition triple of height ≥ H; in particular the minimum Λ⁵ is a true minimum, not an infimum. ∎

**Theorem 53.1 (Manufacture). ▸** *Let **a** be a PC+ND 5-tuple with Σaᵢ = 0 and q₅ = log H/log R > 1. Then either **a** is DEEP, or there exists T* ∈ 𝒯(a) with*

  q(T*) > 2q₅/(q₅+1) > 1,

*i.e. **a** manufactures a genuine primitive abc hit: a relation x′+y′+z′ = 0 with gcd 1 and radical product ρ′(T*) < h_{T*} ≤ 2H.*

**Proof.** First, R ≥ 2 and H ≥ 2: if all |aᵢ| = 1 then Σaᵢ is odd, not 0; so some |aᵢ| ≥ 2, whence H ≥ 2 and R ≥ 2, and both logarithms are positive.

Suppose **a** is not DEEP: Λ⁵ < 1 + (q₅−1)/2 = (q₅+1)/2. Since 𝒯(a) is finite and nonempty (Lemma 53.0), pick T* ∈ 𝒯(a) with Λ⁺(T*) = Λ⁵. Then

  2·log ρ(T*) = Λ⁺(T*)·2·log R < (q₅+1)·log R = log H + log R,

so log ρ(T*)² < log(HR), and by monotonicity of log on [1, ∞):

  ρ(T*)² < HR.                                            (★)

Now ρ(T*) = g·ρ′(T*) with g ≥ 1, so ρ′(T*) ≤ ρ(T*) < √(HR). Since T* is usable, h_{T*} ≥ H. Therefore

  q(T*) = log h_{T*}/log ρ′(T*) ≥ log H/log ρ(T*) > log H / [½(log H + log R)]
        = 2·log H/(log H + log R) = 2q₅/(q₅+1),

the middle step using log ρ′(T*) ≤ log ρ(T*) < ½(log H + log R) and the strict inequality from (★). Finally 2q₅/(q₅+1) > 1 ⟺ 2q₅ > q₅+1 ⟺ q₅ > 1, and q(T*) > 1 reads ρ′(T*) < h_{T*}: dividing x+y+z = 0 by g = gcd(x,y,z) yields a primitive abc relation with radical below height. The height bound h_{T*} ≤ 2H holds because every element of 𝒱(a) has absolute value ≤ 2H. ∎

**Theorem 53.2 (Manufacture dichotomy / quantitative silence transfer). ▸** *Let β ∈ (1, 2) and B ≥ 2. Suppose every primitive abc triple (x, y, z), x+y+z = 0, gcd = 1, with max|xᵢ| ≤ 2B has q ≤ β (a **β-silence region** at height 2B). Then every PC+ND 5-tuple with Σaᵢ = 0, H ≤ B, q₅ > 1 satisfies: either **a** is DEEP, or q₅ < β/(2−β).*

**Proof.** If **a** is not DEEP, Thm 53.1 gives T* with q(T*) > 2q₅/(q₅+1) and h_{T*} ≤ 2H ≤ 2B. The primitive triple (x′, y′, z′) has max ≤ h_{T*} ≤ 2B, so q(T*) ≤ β by hypothesis. Hence 2q₅/(q₅+1) < β; since 2−β > 0 this rearranges to q₅(2−β) < β, i.e. q₅ < β/(2−β). ∎

**Corollary 53.3 (Bounded silence ⟹ deepness, unconditional in form). ▸** *If there is **no** primitive abc triple with q > 1 + δ/(2+δ) and max ≤ 2B, then every PC+ND 5-tuple with H ≤ B and q₅ ≥ 1+δ is DEEP.* (Take β = 1 + δ/(2+δ); then β/(2−β) = 1+δ, so the alternative branch q₅ < β/(2−β) is empty.) ∎

**Reading.** The n = 5 exceptional set is now controlled from *both sides* by the ordinary abc conjecture: quality-silence for hits forces exceptional tuples into the DEEP class (Thm 53.2/53.3), while any exceptional tuple escaping DEEP *manufactures* a hit of explicitly comparable quality (Thm 53.1). A counterexample factory for S(5) is therefore also a hit factory: infinitely many non-DEEP tuples with q₅ ≥ 1+δ and unbounded H yield primitive hits with q > 2(1+δ)/(2+δ) = 1 + δ/(2+δ) at heights ≤ 2H. This upgrades the Part V Silence Theorem (a 0/1 statement at ε* = 0.4158) to a *graded transfer*, and it is the theoretical license for the searches of §55.

**Theorem 53.4 (Auxiliary hit along the add-lift family). ▸** *Let (1, 1, p², q⁴, −r^k) be PC with r non-PP, and suppose q₅ > 1 and the deepness criterion of Cor 46.1 is **violated**:*

  rad(r)·rad(r^k − 1)² < rad(p)·rad(q)·r^k.

*Then the auxiliary triple T_aux = (1, r^k−1, −r^k) lies in 𝒯(a) and is a primitive abc hit:*

  rad(r)·rad(r^k − 1) < r^k,  i.e.  q(T_aux) = log r^k / log(rad(r)·rad(r^k−1)) > 1.

**Proof.** The radical of the tuple is R = rad(1)·rad(1)·rad(p²)·rad(q⁴)·rad(r^k) = rad(p)·rad(q)·rad(r) (unit entries contribute 1; ledger (e)). So q₅ > 1 ⟺ r^k > R. The violation, multiplied by rad(r):

  rad(r)²·rad(r^k−1)² < rad(p)·rad(q)·rad(r)·r^k = R·r^k < r^{2k},

using r^k > R. Taking square roots (all factors positive): rad(r)·rad(r^k−1) < r^k. The quality of T_aux: g = gcd(1, r^k−1, r^k) = 1, ρ′(T_aux) = 1·rad(r^k−1)·rad(r^k) = rad(r^k−1)·rad(r), h = r^k; the displayed inequality is exactly ρ′ < h, i.e. q(T_aux) > 1. Membership: 1 and −r^k are entries of **a**, and r^k − 1 = (−r^k) + 1 is a pair sum of two entries, so both ±(r^k−1) ∈ 𝒱(a); max|xᵢ| = r^k = H, so T_aux is usable. ∎

**Reading.** WP-14 (do criterion violations force q₅ < 1?) is thereby *equivalent* to the statement that the S-unit-type relation 1 + (r^k−1) = r^k is never an abc hit on a violating member with q₅ > 1 — a smoothness statement about r^k−1, i.e. the same analytic core as WP-10 (Cor 46.1). The two work programs merge.

---

## §54. Q1 — Manufacture audit and Q2 — extended family census (r ≤ 49 999) ▸

**Q1: the Manufacture disjunction on the entire known exceptional set.** For each of the 16 known exceptional n = 5 tuples (the 12 census tuples of Part VIII + the 4 add-lift family members of Parts IX–X) the verifier computes ε₅ = Λ⁵−1 over the *full* inventory 𝒯(a) (value sets of the tuple and of all PC-merged tuples, both signs), the maximal primitive quality max_T q(T), and checks the disjunction of Thm 53.1.

| tuple | q₅ | ε₅ | DEEP | max q(T) | 2q₅/(q₅+1) |
|---|---|---|---|---|---|
| the 8 census tuples of the (9, 25, 32) system | 1.0190 | 0.1382 | ✓ | 1.9343 | 1.0094 |
| the 4 census tuples of the (1,1,1,1,4) system | 2.0000 | 1.0000 | ✓ | 2.0000 | 1.3333 |
| 2+485²+16⁴ = 67³ | 1.1383 | 0.2429 | ✓ | 0.9158 | 1.0647 |
| 2+20816²+119⁴ = 859³ | 1.0448 | 0.3364 | ✓ | 0.7818 | 1.0219 |
| 2+19²+8⁴ = 4459 | 1.0312 | 0.0678 | ✓ | 0.9658 | 1.0154 |
| 2+125²+8⁴ = 19723 | 1.0097 | 0.7746 | ✓ | 0.5690 | 1.0048 |

**Disjunction satisfied: 16/16.** All known exceptional tuples are DEEP, so the Manufacture branch is never *needed* — but the audit shows the two branches are not redundant: the census tuples manufacture strong hits anyway ((8, 24, −32) with g = 8, primitive (1, 3, −4), q = log 32/log 6 = 1.9343; and (2, 2, −4) with q = 2 for the (1,1,1,1,−4) system), while the family tuples manufacture nothing (max q(T) < 1 on all four) and are held up purely by the DEEP branch, with the largest margin at 19723 (ε₅ = 0.7746).

**Q2: extended census, both families, r ≤ 49 999, k odd, non-PP, r^k ≤ 10¹⁸.**

| family | solutions | q > 1 members | criterion violations (all) | violations with q > 1 |
|---|---|---|---|---|
| n = 5: (1, 1, p², q⁴, −r^k) | 505 | **4** (unchanged) | 2 | **0** |
| n = 6: (1, 1, 1, p², q⁴, −r^k) | 414 | **5** (unchanged) | 2 | **0** |

The exceptional sets are **stable** from r ≤ 19 999 (Part X) to r ≤ 49 999 — no new members in either family. All five n = 6 members re-verify DEEP under the full n = 6 inventory:

| 3 + p² + q⁴ = r^k | q₆ | Λ₆ | ε₆ | (q₆−1)/2 | DEEP |
|---|---|---|---|---|---|
| 3+281²+37⁴ = 5⁹ | 1.3339 | 1.4183 | 0.4183 | 0.1670 | ✓ |
| 3+951²+25⁴ = 109³ | 1.0696 | 1.1230 | 0.1230 | 0.0348 | ✓ |
| 3+5857²+125⁴ = 653³ | 1.1597 | 1.1764 | 0.1764 | 0.0799 | ✓ |
| 3+94109²+25⁴ = 2069³ | 1.1067 | 1.4168 | 0.4168 | 0.0533 | ✓ |
| 3+784575²+151⁴ = 8509³ | 1.0889 | 1.3800 | 0.3800 | 0.0444 | ✓ |

**The four criterion violations, all at k = 1 and all with q < 1** (consistent with WP-14 via Thm 53.4 — a violating member with q > 1 would force the auxiliary hit, and none is observed):

| violation | q | note |
|---|---|---|
| 2 + 95² + 8⁴ = 13123 | 0.6438 | 13122 = 2·3⁸ (Part X's violation; q corrected, ledger (o)) |
| 2 + 182² + 5⁴ = 33751 | 0.6048 | 33751 prime — new at r ≤ 49 999 |
| 3 + 103² + 3⁴ = 10693 | 0.7618 | new (n = 6) |
| 3 + 157² + 9⁴ = 31213 | 0.9703 | new (n = 6) |

---

## §55. Q3 — The hit-driven (inverse manufacture) avenue ▸

Thm 53.1 suggests *inverting* the pipeline: start from strong abc hits and reconstruct tuples. The prototype tested here is the **adjacency embedding**: given a hit (x, y, z), x+y+z = 0, insert two ±1 split entries,

  a = (u, v−t, t, w−s, s),  (u, v, w) a permutation of (x, y, z),  t, s ∈ {±1},

which preserves Σaᵢ = u+v+w = 0. Verified by hand: s₂₃ = (v−t)+t = v and s₄₅ = (w−s)+s = w, so the hit's two largest values survive as pair sums; the tuple is usable whenever max(|u|,|v|,|w|) ≥ H.

**Census.** A = {n ≤ 10⁶ : rad(n) ≤ 100}, |A| = 1884; over the C(1884, 2)-restricted pair scan (gcd = 1), **33 hits** with q > 1.25 were found. Top of the table:

| hit | q |
|---|---|
| 343 + 59049 = 59392 (7³ + 3¹⁰ = 2¹¹·29) | 1.5471 |
| 121 + 255879 = 256000 | 1.4889 |
| 37 + 32768 = 32805 | 1.4829 |
| 338 + 390625 = 390963 | 1.4451 |
| 7168 + 78125 = 85293 | 1.4350 |
| 3 + 125 = 128 | 1.4266 |

**Result: 60 embeddings pass PC+ND and usability, and none is exceptional.** The maximum embedded quality is q₅ = 0.7398 (from the hit 73 + 15552 = 15625, q = 1.2555: embedding (−15625, 72, 1, 15551, 1) has R = 5·6·15551 = 466 530 because the shift 15552 → 15551 replaces 2⁶·3⁵ by a prime). **0 exceptional embeddings in the entire scan.**

**Why the naive inversion fails, and what replaces it.** Embedding inflates the radical by rad(v−t)·rad(w−s) in place of rad(v)·rad(w), and a ±1 shift of a smooth number is typically much less smooth (15552 → 15551 above). No unconditional inequality rad(v−t)rad(w−s) ≥ c·rad(v)rad(w) holds in general, so the working-note "inversion bound q₅ < q/(2−q)" is **downgraded to a hypothesis** (ledger (p)) and not used. What the Manufacture Theorem actually licenses is a different, finite inverse problem:

**Proposition 55.1 (Finite inverse image). ▸** *For a fixed primitive abc hit T with h_T = max|x,y,z|, the set {a PC+ND 5-tuple : T ∈ 𝒯(a), H ≤ h_T} is finite — trivially bounded by (2h_T+1)⁵, since usability forces every |aᵢ| ≤ H ≤ h_T.* ∎

Structurally, T ∈ 𝒱(a) pins the entries of **a** to a small set: each aᵢ is either one of ±x, ±y, ±z or a summand of a pair summing to one of them, so the inverse image is enumerable in O(h_T²) with the partition analysis (the realized pattern in the census tuples is *hit-max as entry, hit-summands as pair sums*: (−25, −9, 1, 1, 32) manufactures (8, 24, −32) with 32 an entry and 8 = −(−9+1), 24 = −(−25+1) pair sums). This **inverse-manufacture enumeration** is WP-17: scan hits of quality > β, enumerate their inverse images, and test the resulting tuples directly — converting the hit tables of the ordinary abc conjecture into a *deterministic generator* of candidate exceptional n-tuples, complementary to the forward searches of Parts VII–X.

---

## §56. Ledger, work program, status

**Corrections.**
- **(o)** Part X, Cor 51.1 stated q₅ = 0.768 for the violation (95, 8, 13123, 1); the exact value is **q₅ = 0.6438** (R = rad(95)·rad(8)·rad(13123) = 2 493 370; the v10 run log printed only the margin −1.6635, which re-verifies exactly). Transcription error; PART_X.md corrected in this commit.
- **(p)** The "inversion bound q₅ < q/(2−q)" for adjacency embeddings is **downgraded from claim to hypothesis**: no proof is known and the Q3 scan is consistent with far stronger obstruction (max embedded q₅ = 0.7398 against source hits ≥ 1.25).

**New data.** Exceptional sets stable to r ≤ 49 999 in both add-lift families; 4 criterion violations known, all k = 1, all q < 1 (0 among q > 1, as WP-14 predicts); 33 hits with q > 1.25 at c ≤ 10⁶, rad(a)rad(b) ≤ 100; 60 admissible embeddings, 0 exceptional.

**Work program (updated).**
- ✦ **WP-10/WP-14 (merged)**: prove that criterion violations force q < 1 along the families — by Thm 53.4 this is exactly the non-hit property of 1 + (r^k−1) = r^k, i.e. lower bounds for rad(r^k−1); needs smoothness lower bounds for r^k−1.
- ✦ **WP-15**: n = 6 Master Reduction (≤ 15 merge branches; full inventory = L₆; measured merged qualities to 1.2539).
- ✦ **WP-16**: systematic k = 1 census (both new k = 1 violations are k = 1; the k = 1 stratum is where violations live).
- ▸/**✦ WP-17 (new)**: inverse manufacture — for hits of quality > β, enumerate the finite inverse image of Prop 55.1 with the O(h²) partition analysis, and test the tuples; scale the hit census (c ≤ 10⁸, relax rad(a)rad(b) ≤ 100).
- ✦ **WP-18 (new)**: decide the shift hypothesis (p): bound rad(w±1)/rad(w) along hit families, or prove embeddings exceptional only under structural coincidences (as in the census-tuple pattern).
- ✦ **WP-12** (unchanged): Lean 4 scaffold for Thm 45.2, 37.4, 50.2/50.3, and now Thm 53.1/53.2/53.4.

**Machine verification.** All claims of §§54–55 are checked by `verifiers/verify_part11.py` (Q1/Q2/Q3; log `logs/v11_run.log`), in exact integer arithmetic. The proofs of §53 are hand proofs in the established framework; their computational footprint (16/16 disjunction, DEEP re-verification of all five n = 6 members, 0 violations among q > 1) is exactly what the verifier outputs.
