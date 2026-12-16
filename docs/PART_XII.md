# PART XII — The Census Gap, the Sitting Classification, and Twenty-Six New Exceptional Tuples (§57–§61)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XI. This part is the self-auditing loop at its most productive: a **circular proof in Part IX** is exposed by machine-assisted re-derivation, repaired, and the repaired search domain immediately yields **26 new exceptional tuples — every one DEEP** — plus an infinite identity family and a connection to Ljunggren's equation. A secondary conjecture of the part (the sitting classification) was refuted in first form and replaced by a provable c-vector theorem.

---

## §57. The census gap: Prop 45.0 is circular, and the missing sub-families are real ▸

**Proposition 45.0 of Part IX** asserted, for the add-lift template (1, 1, p², q⁴, −r^k) with 2 + p² + q⁴ = r^k: *(i) exactly one of p, q is even; (iv) k is odd and r ≡ 3, 7 (mod 8)* — and every search built on the template (T9c, P3, Part XI Q2) used r odd, r ≡ 3, 7 (mod 8), k odd as its domain, "licensed by Prop 45.0(iv)". The proof of (i) reads: *"If p, q both odd then r^k = 2 + p² + q⁴ is even, contradicting r odd"* — **this assumes what it proves**: r-odd is a consequence of (i), not an input. The p, q both odd case is perfectly consistent, and it is inhabited:

**Counterexample to Prop 45.0(iv) (k even).** (p, q, r, k) = (313, 5, 314, 2): 2 + 313² + 5⁴ = 2 + 97 969 + 625 = 98 596 = 314², and (1, 1, 313², 5⁴, −314²) is PC (313 prime, 314 = 2·157, all pairwise coprime) and ND. Here k = 2, r even — both conclusions of Prop 45.0 fail. ∎ (machine-checked)

**Proposition 57.1 (Corrected parity trichotomy). ▸** *Let (1, 1, p², q⁴, −r^k) be PC with 2 + p² + q⁴ = r^k. Then exactly one of the following holds:*
- *(α) p odd, q even: r odd, k odd, r^k ≡ 3 (mod 8);*
- *(β) p even, q odd: r odd, k odd, r^k ≡ 3 or 7 (mod 8);*
- *(γ) p, q both odd: v₂(2 + p² + q⁴) = 2 exactly, hence (k, v₂(r)) ∈ {(1, 2), (2, 1)} — i.e. either k = 1 with r ≡ 4 (mod 8) **(γ1)**, or k = 2 with r ≡ 2 (mod 4) **(γ2)**.*

**Proof.** PC excludes p, q both even. (γ): p² ≡ 1 (mod 8) and q⁴ ≡ 1 (mod 16), so p² + q⁴ ≡ 2 (mod 8), whence (p²+q⁴)/2 ≡ 1 (mod 4) and 2 + p² + q⁴ = 2(1 + (p²+q⁴)/2) with the second factor ≡ 2 (mod 4): v₂ = 2 exactly. Since v₂(r^k) = k·v₂(r) = 2, we get (k, v₂(r)) ∈ {(1,2), (2,1)}. (α): r^k ≡ 2+1+0 ≡ 3 (mod 8) is odd, so r is odd; an even k would give r^k ≡ 1 (mod 8), so k is odd and r ≡ 3 (mod 8). (β): r^k ≡ 3 or 7 (mod 8) according as p ≡ 0 or 2 (mod 4); same conclusion. ∎

Parity is *not* violated in (γ): the unique even entry is −r (Thm 35.1/49.1 require exactly one even entry, and 1, 1, p², q⁴ are all odd). What fails is only Part IX's strengthened claim about p, q.

**Theorem 57.2 (The d = 1 identity family: infinitely many k = 2 members). ▸** *For every odd q ≥ 3 with 3 ∤ q, the tuple*

  (1, 1, ((q⁴+1)/2)², q⁴, −((q⁴+3)/2)²)

*is a PC+ND add-lift template member with k = 2 (case γ2).*

**Proof.** Put p = (q⁴+1)/2, r = (q⁴+3)/2. Since q odd, q⁴ ≡ 1 (mod 16), so p ≡ 1 (mod 8) is odd and r ≡ 2 (mod 8), i.e. v₂(r) = 1. The identity r² − p² = (r−p)(r+p) = 1·(q⁴+2) gives 2 + p² + q⁴ = r². PC: gcd(p, q) divides q⁴+1 and q, hence 1; gcd(p, r) = gcd(p, r−p) = gcd(p, 1) = 1; gcd(q, r) divides q⁴+3 and q, hence 3, and 3 ∤ q. ND is the parity-free argument of Prop 45.0(iii). ∎

**Corollary 57.3 (Carry-over of the family machinery). ▸** *Lemma 45.1, Theorem 45.2 (five-triple classification), the explicit Λ⁵ formula, and the deepness criterion (Cor 46.1) hold verbatim in all sub-cases (α), (β), (γ1), (γ2): their proofs use only p, q ≥ 2, the PC gap lemma |p² − q⁴| ≥ 2q² − 1 (itself parity-free once (ii) is re-derived from PC: p = q² forces gcd(p, q) = q > 1), and the identity r^k = 2 + p² + q⁴.* Machine confirmation (R5b): on members of all four sub-cases the brute-force full inventory equals the predicted T₁, …, T₅ (10 signed multisets) exactly. ∎

**Consequence for the record.** All previous family searches enumerated (α) ∪ (β) only. The corrected censuses (R3, R5):

**k = 1, r ≤ 10⁶ (all sub-cases; R3).**

| sub-case | solutions | q > 1 members | violations | q > 1 ∩ squarefree r |
|---|---|---|---|---|
| (α)+(β) | 4940 | **5** (2 known + 3 new) | 4 | 0 |
| (γ1) — new | 2280 | **2** (both new) | 4 | 0 |
| n = 6 k = 1 | 4457 | **3** (all new) | 3 | — |

New exceptional k = 1 tuples (all DEEP, R3b): 2+911²+2⁴ = 829 939 (q₅ = 1.0606; r = 11²·19³), **2+125²+14⁴ = 54 043 (q₅ = 1.1496, the k = 1 record; r = 11·17³)**, 2+128²+23⁴ = 296 227 (q₅ = 1.0491; r = 43·83²), 2+139²+25⁴ = 409 948 (q₅ = 1.1160; r = 2²·7·11⁴), 2+11²+31⁴ = 923 644 (q₅ = 1.0400; r = 2²·17³·47); n = 6: 3+297²+5⁴ = 88 837 (q₆ = 1.0686; r = 7⁴·37), 3+151²+19⁴ = 153 125 (q₆ = 1.0366; r = 5⁵·7²), 3+41²+27⁴ = 533 125 (q₆ = 1.0012; r = 5⁴·853). Every r is **powerful** (non-squarefree), as Thm 60.1 demands.

**k = 2 (γ2), q ≤ 999 (R5).** 1666 PC+ND members, of which 332 belong to the d = 1 identity family of Thm 57.2. **18 members with q₅ > 1 — all DEEP**, including:

| 2 + p² + q⁴ = r² | q₅ | note |
|---|---|---|
| 2 + 239² + 169⁴ = 28 562² | **1.1212** | 239² = 2·13⁴ − 1 (**Ljunggren's equation** 1+x² = 2y⁴); q = 13², r = 13⁴+1 |
| 2 + 22201² + 53⁴ = 22378² | 1.0548 | same r as 2+2809²+149⁴ (q₅ = 1.0548) |
| 2 + 771521² + 223⁴ = 773122² | 1.0961 | |
| 2 + 2998351² + 841⁴ = 3080642² | 1.0873 | |
| 2 + 195313² + 25⁴ = 195314² | 1.0140 | d = 1 identity family (q = 5², rad(q) = 5) |

The largest member, 2 + 2960513287² + 875⁴ = 2960513386², has H ≈ 8.8·10¹⁸ — far beyond the 10¹⁸ horizon of every earlier census. Criterion violations in (γ2): exactly 1 — (7, 5, 26): 2+7²+5⁴ = 26², q₅ = 0.9564 < 1 (consistent with WP-14; all 12 known violations now have q < 1).

---

## §58. The sitting classification of usable triples ▸

For the inverse program (§59) one must know *how* a hit triple can sit inside a tuple's value set. Call a representation of x ∈ 𝒱(a) an **entry form** ±aᵢ or a **pair form** ±(aᵢ+aⱼ). For T = (x, y, z) ∈ 𝒯(a) choose representations of x, y, z and let c(T) ∈ ℤ⁵, |c|∞ ≤ 2, be the total coefficient vector, so that x+y+z = Σcᵢaᵢ = 0.

**Theorem 58.1 (c-vector trichotomy). ▸** *Every T ∈ 𝒯(a) is of one of:*
- **(I) partition type**: *up to overall sign, (aᵢ, aⱼ+aₖ, aₗ+aₘ) with {i}, {j,k}, {l,m} a partition of {1,…,5} — automatically vanishing (Σa = 0); equivalently, some representation choice has c = ±(1,1,1,1,1) (supports of sizes 1, 2, 2 forced by Σcᵢ = 5);*
- **(II) merge type**: *up to overall sign, (aᵢ, aⱼ, −aᵢ−aⱼ) — equivalently some choice has c = 0;*
- **(III) accidental type**: *every representation choice has c ∉ {0, ±(1,1,1,1,1)}, and Σcᵢaᵢ = 0 is a **nontrivial small-coefficient linear relation** among the entries (|c|∞ ≤ 2), beyond the defining relation Σaᵢ = 0.*

*Proof sketch.* (I): a representation choice with c = (1,1,1,1,1) has three supports of sizes s₁+s₂+s₃ = 5, each sᵢ ∈ {1,2}, hence {1,2,2} — one entry, two disjoint pairs: a partition representation; conversely a partition representation gives c = (1,1,1,1,1). (II): if a choice has c = 0 and no xᵢ is an entry, then three signed pair values ±(eᵢ+eⱼ) sum to zero, which forces a repeated pair with cancelling signs — leaving a single pair, impossible; hence some xᵢ is an entry ±aₘ, its partner must supply ∓aₘ, and the only value forms doing so are ∓aₘ (giving z = 0, excluded) and ∓(aₘ+aₓ) — yielding the merge form. (III) is the negation of the two existence statements, and Σcᵢaᵢ = 0 holds for every choice by construction. ∎

**Refuted conjecture (ledger (r)).** The opening conjecture of this section — that type III forces an *entry coincidence* (aₖ = ±(aᵢ+aⱼ), duplicate unit entries, aₖ = ±2aᵢ, or a pair sum equal to ±2aᵢ) — is **false**: on 3016 tuples (R1), 1442 type-III triples occur, 1354 of them on coincidence-free tuples. The actual mechanism is small-coefficient relations: e.g. the tuple (107, 80, 89, −49, −227) admits the triple (−276, 138, 138) (138 = −(a₃+a₅) used twice), whose coefficient vector c = (0,0,−2,1,−1) encodes a₄ = 2a₃ + a₅ (indeed 2·89 − 227 = −49). Type III is thus governed by accidental ℤ-relations — precisely the kind of structure PC and ND do *not* forbid.

**R1 data.** 3000 random PC+ND 5-tuples (|aᵢ| ≤ 200) + the 16 exceptional tuples known before this part: 213 640 usable triples = 124 338 (I) + 88 860 (II) + 1442 (III); 370 tuples carry coincidences. Both census-tuple hits of Part XI are type I: (8, 24, −32) sits as (a₅, −(a₂+a₃), −(a₁+a₄)) in (−25, −9, 1, 1, 32), and (2, 2, −4) as (a₅, a₁+a₂, a₃+a₄) in (1, 1, 1, 1, −4).

---

## §59. Inverse manufacture at scale ▸

The type-I inversion of Part XI (splits t, s ∈ {±1}) is generalized: for each of the 33 hits (q > 1.25, c ≤ 10⁶) and each of the 12 signed arrangements (e, c₁, c₂) of the hit values as (entry, pair, pair), all splits a = (e, c₁−t, t, c₂−s, s) with 1 ≤ |t|, |s| ≤ 64 were generated: **6 479 872 candidates, 2 986 212 distinct tuples, 97 832 pass PC+ND and usability — and 0 is exceptional**, max q₅ = 0.8494 (up from 0.7394 at unit splits). The unit-split slice reproduces Part XI's 60 admissible embeddings up to the global sign flip (120 = 2·60), closing that consistency check.

**Proposition 59.1 (Type II inversion = the family searches). ▸** *Inverting a merge-type hit (aᵢ, aⱼ, −aᵢ−aⱼ) with a unit entry (aᵢ, aⱼ) = (±1, ±r^k−1-type) is exactly the add-lift template construction: the merge triple T_aux = (1, r^k−1, −r^k) of Thm 53.4 sits in (1, 1, p², q⁴, −r^k) as (a₁, −a₅, −s₄₅)-type. The forward searches of Parts IX–XII are therefore the completed type-II branch of the inverse program.* ∎ (structural)

The type-III branch (inverting accidental relations) is open — it is a higher-dimensional Diophantine problem and is recorded as WP-19. The empirical picture after 97 832 admissible inversions: **strong hits do not manufacture exceptional tuples through small type-I splits**; exceptional tuples arise through the arithmetic identity structure of the families (Thm 57.2), i.e. through type II.

---

## §60. The powerful-r phenomenon ▸

**Theorem 60.1 (k = 1 squarefree exclusion). ▸** *For every k = 1 template member (any sub-case) with q₅ > 1, r is not squarefree.*

**Proof.** R = rad(p)·rad(q)·rad(r) (unit entries contribute 1) and q₅ > 1 ⟺ R < H = r. Since rad(p)rad(q) ≥ 1, rad(r) ≤ R < r. ∎

Machine: 0 counterexamples among the 10 k = 1 members with q > 1 (7 for n = 5, 3 for n = 6); every listed r factorization in §57 is powerful. At k = 2 the obstruction dissolves — R < r² no longer forces rad(r) < r — and indeed the Ljunggren tuple (239, 169, 28562) has squarefree r = 28562 = 2·14281 with q₅ = 1.1212. The refinement worth chasing (WP-20): along (γ2), q₅ > 1 requires rad(p)rad(q)rad(r) < r², i.e. the *pair* (rad(p), rad(q)) must collapse while r² − 1 stays radical-heavy; the d = 1 identity family shows this happens (q = 25) but rarely (1 of 332).

**Exceptional census after Part XII.** n = 5 template members with q₅ > 1: 27 known (4 from (α)+(β) all-k r ≤ 49 999; 3 new (α)+(β) k = 1 to 10⁶; 2 new (γ1); 18 new (γ2)) — **all DEEP**. n = 6: 8 known (5 + 3 new k = 1) — **all DEEP**. The Manufacture Theorem's hit branch (Thm 53.1) remains unexercised across the entire known exceptional set: abc is silent on all 35 known exceptional n = 5/n = 6 template tuples.

---

## §61. Ledger, work program, status

**Corrections.**
- **(q)** Prop 45.0(i), (iv) of Part IX are **circular and false as stated**: case (γ) (p, q both odd) is inhabited, has k ∈ {1, 2} and r even (counterexample (313, 5, 314, k = 2)). Corrected trichotomy: Prop 57.1. All prior family searches covered (α) ∪ (β) only; (γ1), (γ2) censused here. PART_IX.md carries a correction notice. The family machinery (Lemma 45.1, Thm 45.2, Λ⁵, Cor 46.1) survives unchanged — its proofs were parity-free.
- **(r)** The sitting-classification conjecture of §58 (type III ⟹ entry coincidences (A)–(D)) is **refuted** (1354 counterexamples on coincidence-free tuples); replaced by the c-vector trichotomy (Thm 58.1): type III ⟺ nontrivial small-coefficient linear relations.

**New data.** 26 new exceptional template tuples (23 for n = 5: 3 (α)+(β) k = 1, 2 (γ1), 18 (γ2); 3 for n = 6 k = 1), all DEEP; k = 1 quality record q₅ = 1.1496 (54 043); the standing records are now q₅ = 1.1496 among k = 1 members and q₆ = 1.3339 (3+281²+37⁴ = 5⁹) overall; 12 criterion violations, all with q < 1; infinite k = 2 identity family (Thm 57.2); classification carry-over machine-verified on all sub-cases (R5b); inverse manufacture scaled to 97 832 admissible embeddings, 0 exceptional.

**Work program (updated).**
- ✦ **WP-10/WP-14 (merged, sharpened)**: all 12 known criterion violations have q < 1 and k = 1 or (γ2) k = 2 with small r; prove violations force q < 1 (equivalent, via Thm 53.4, to non-hit property of 1 + (r^k−1) = r^k).
- ✦ **WP-15**: n = 6 Master Reduction (unchanged).
- ✦ **WP-17**: scale the (γ2) census (q ≤ 999 → q ≤ 31623 requires factoring q⁴+2 ≤ 10¹⁸) and the n = 6 k = 1 census beyond 10⁶; extend the hit-driven type-I inversion (splits > 64, hits q > 1.4).
- ✦ **WP-18** (unchanged): shift-radical hypothesis.
- **✦ WP-19 (new)**: type-III inversion — enumerate tuples admitting a prescribed triple through small-coefficient relations Σcᵢaᵢ = 0 (|c|∞ ≤ 2).
- **✦ WP-20 (new)**: powerful-r phenomenon — prove that k = 1 members with q₅ > 1 have v₂(r) ≥ 2 with radical collapse ratios bounded away from 1 (Thm 60.1 gives rad(r) < r; the census suggests much more: min vₚ(r) ≥ 2 for the odd part too, cf. 11²·19³, 11·17³, 43·83², 5⁵·7², 7⁴·37, 2²·7·11⁴); and bound the exceptional-tuple count along the d = 1 identity family.
- ✦ **WP-12**: Lean 4 scaffold (now incl. Prop 57.1, Thm 57.2, Thm 58.1, Thm 60.1).

**Machine verification.** All claims are checked by `verifiers/verify_part12.py` (R1 sitting classification; R2 inverse scan; R3/R3b k = 1 census + DEEP audits; R5/R5b (γ2) census via factorization + classification carry-over; R4 consistency with Part XI: 501+4 = 505 and 405+9 = 414), log `logs/v12_run.log`, exact integer arithmetic throughout.
