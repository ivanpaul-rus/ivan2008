# PART VIII — Invariance Audit, Deeper Census, Shape Classification (§41–§44)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–VII: PC = pairwise coprime, ND = no vanishing proper subsum, H = max|aᵢ|, R = rad(∏|aᵢ|), q_n = log H/log R, κᵢ = log|aᵢ| − log rad|aᵢ|. Transfer constant with the primitivity correction (d) of Part VII: for a vanishing triple T = (x,y,z) with g = gcd(x,y,z) and primitive reduction (x′,y′,z′) = T/g,

**Λ⁺(T) = log(g·rad(x′)rad(y′)rad(z′))/log R.**

---

## §41. Λ⁺ invariance audit of the n = 4 MITM stratum ▸

Part VI classified the 136 q₄ > 1 tuples of the MITM stratum as 24 CASE-1 / 112 DEEP / 0 middle-zone, using the pairing+diagonal inventory with the naive constant. Correction (d) (Part VII) invalidates naive constants for non-primitive triples, so the entire classification must be re-audited.

**Proposition 41.1 (Pairing and diagonal triples are primitive-safe).** *At n = 4 with all entries odd (Thm 16.x parity): every pairing triple (aᵢ, aⱼ, −s_ij) has g = 1, so Λ⁺ = Λ_naive; every diagonal triple (aᵢ, aᵢ, −2aᵢ) has g = |aᵢ| and reduces to (ε, ε, −2ε), ε = sign(aᵢ), so Λ⁺(diag) = log(2|aᵢ|)/log R in closed form.*
**Proof.** Pairing: g = gcd(aᵢ, aⱼ, s_ij) divides gcd(aᵢ, aⱼ) = 1 by PC. Diagonal: g = gcd(aᵢ, aᵢ, 2aᵢ) = |aᵢ| since aᵢ is odd (gcd(aᵢ, 2) = 1); the reduction (ε, ε, −2ε) is primitive with rad(x′)rad(y′)rad(z′) = 1·1·2 = 2, whence Λ⁺ = log(|aᵢ|·2)/log R. ∎

Note Λ⁺(diag) = log(2|aᵢ|)/log R ≥ Λ_naive(diag) = log(2 rad aᵢ)/log R, with equality iff aᵢ is squarefree — so the correction can only *raise* the diagonal constant, never lower it. It is therefore plausible a priori that the classification is stable; Test M1 confirms it is, on the whole stratum.

**Test M1 (three-inventory re-audit of the 136 q₄ > 1 MITM tuples).**

| Inventory | CASE-1 | DEEP | middle |
|---|---|---|---|
| Part VI inventory (pairing+diagonal, naive Λ) | 24 | 112 | 0 |
| Full brute force over all vanishing triples (naive Λ) | 24 | 112 | 0 |
| Full brute force, g-corrected Λ⁺ | 24 | 112 | 0 |

Tuples whose class changes under the corrected constant: **0**. The full brute force coincides with the pairing+diagonal inventory (no additional usable triple exists on any of the 136 tuples — cf. Prop 47.1), and the g-correction is class-invariant. The closest corrected CASE-1 survivor to the DEEP threshold is **(343, 58081, 625, −59049)**, q₄ = 1.0836, Λ⁺ = 0.9542.

**Corollary 41.2 (WP-1 closed).** *The Part VI Depth Dichotomy (24/112/0) on the MITM stratum is invariant under Correction (d): the primitivity gap is inert at n = 4 on the entire tested exceptional set.* ∎ (machine-verified, M1)

---

## §42. The n = 5 census at B = 40 ▸

Part VII worked at box height B = 25. Test M2 extends the census to B = 40 (odd entries |bᵢ| ≤ 40; the even entry is then determined by the sum condition).

**Test M2.** Parity-legal candidates: **582 610**. PC+ND survivors: **103 632**. Tuples with q₅ > 1: **12**, in two orbits:

| Orbit (representative) | count | q₅ | Λ_naive (class) | Λ⁺ | ε⁵ = Λ⁺−1 | PC-visible merges |
|---|---|---|---|---|---|---|
| (−25, −9, 1, 1, 32) and sign/permutation variants | 8 | 1.0190 | 0.9344 (CASE-1) | **1.1382** | +0.1382 | **0** |
| (−1, −1, −1, −1, 4) and sign variants | 4 | 2.0000 | 2.5850 (DEEP) | **2.0000** | +1.0000 | **0** |

All 12 satisfy ε⁵ ≥ (q₅−1)/2: the first orbit has (q₅−1)/2 = 0.0095 < 0.1382; the second has (q₅−1)/2 = 0.5 < 1. All are **DEEP**.

**Corollary 42.1 (the known q₅ > 1 stratum is merge-frozen and silent).** *Every q₅ > 1 tuple found by the censuses B = 25 (Part VII) and B = 40 (here), together with the two add-lift orphans of Part V/IX, is DEEP under Λ⁺ and possesses no PC-visible merge. abc is silent on the entire known n = 5 exceptional set.* ∎ (machine-verified, M2 + N5a/N5b + T9a)

Two structural remarks. (i) The eight tuples of the first orbit are exactly the (−25,−9,1,1,32)-type tuples already reclassified in Part VII (N5a): their naive CASE-1 status came from the non-primitive triple (−32, 8, 24) with g = 8; under Λ⁺ they are DEEP. (ii) **No tuple of either orbit has a single PC-visible merge** — the merge branch of the Master Reduction binds on none of them; the exceptional stratum is invisible to the naive "large merge" heuristic.

---

## §43. Realizability of d-vectors: the shape classification ▸

By Lemma 36.2, every vanishing triple of a 5-tuple (b₁,b₂,b₃,b₄,e) determines d = c − c₅𝟙 ∈ [−6,6]⁴ with Σdᵢbᵢ = 0, and d = 0 exactly for the 25 identity triples. Part VII left open which d ∈ [−6,6]⁴ are *realizable*, i.e. arise from an actual 𝒱₅-triple. Test M3 settles this.

**Proposition 43.1 (Enumeration and count).** *The realizable d-vectors are exactly those produced by triples of the 30 signed subset-coefficient vectors ±χ_U (|U| ∈ {1,2}); enumerating all of them and forming c − c₅𝟙 yields* **781** *distinct realizable d-vectors (including d = 0), with support breakdown*

| support size | count |
|---|---|
| 0 | 1 (d = 0, the identity class) |
| 1 | 24 |
| 2 | 144 |
| 3 | 336 |
| 4 | 276 |

**Proposition 43.2 (Support-2 shapes confine two entries).** *Let d = (dᵢ, dⱼ, 0, 0) with dᵢdⱼ ≠ 0 be realized by a vanishing triple on a PC+ND 5-tuple. Then (bᵢ, bⱼ) = ±(β, −α) where g = gcd(dᵢ, dⱼ), (α, β) = (dᵢ/g, dⱼ/g); in particular |bᵢ| = |β| ≤ 6 and |bⱼ| = |α| ≤ 6.*
**Proof.** The vanishing condition is dᵢbᵢ + dⱼbⱼ = 0, i.e. αbᵢ = −βbⱼ with gcd(α, β) = 1. Hence α | bⱼ and β | bᵢ; write bᵢ = βt, bⱼ = −αt with t ∈ ℤ, t ≠ 0 (entries nonzero). Then gcd(bᵢ, bⱼ) = |t|·gcd(α, β) = |t|, and PC forces |t| = 1. ∎

Two boundary cases are worth isolating: if dᵢ = dⱼ then bᵢ = −bⱼ and the 2-subsum {i, j} vanishes — excluded by ND; if dᵢ = −dⱼ then bᵢ = bⱼ = ±1, which is PC-admissible. Shapes with mixed parity of α, β (e.g. (−2, 1, 0, 0), present in the enumeration) admit no odd solutions at all and are vacuous. Thus the 144 support-2 shapes are *effective*: each either never vanishes or pins its two positions to values of absolute value ≤ 6.

**Proposition 43.3 (Support-1 vacuity).** *No support-1 d-vector vanishes on any PC+ND 5-tuple: d = (d₁, 0, 0, 0) with d₁ ≠ 0 forces d₁b₁ = 0, absurd since b₁ is odd and nonzero. The 24 realized support-1 shapes are consequently vacuous — formal shapes with no instances.* ∎

**Proposition 43.4 (Effectivity of the n = 5 inventory).** *For any PC+ND 5-tuple, a non-identity vanishing triple can exist only if the tuple realizes one of the 780 nonzero shapes of Prop 43.1; support-1 shapes never vanish (43.3); support-2 shapes pin two entries to ±(≤6) (43.2); each of the 612 support-3/4 shapes is a single nonzero linear condition Σdᵢbᵢ = 0, cutting a proper sublattice of (2ℤ+1)⁴. The search for conditional triples is therefore effective, and this underlies the censuses of §42 and the finiteness architecture of Thm 37.4.* ∎

---

## §44. Verification summary, ledger, and the Part IX work program

| Test | Statement | Result |
|---|---|---|
| M1 | Depth Dichotomy invariant under Λ⁺ (136 MITM tuples, 3 inventories) | 24 / 112 / 0 in all three; **0 class changes** |
| M2 | n = 5 census B = 40 | 582 610 parity-legal; 103 632 PC+ND; **12 q₅ > 1, all DEEP, all with 0 PC-visible merges** |
| M3 | d-vector realizability | **781 shapes**: 1 (d=0) + 24 (vacuous) + 144 + 336 + 276 |

**Corrections ledger, new entries:**

- **(h)** WP-1 is **closed**: the primitivity correction (d) is inert at n = 4 — the Depth Dichotomy classification is identical under all three inventories (M1, Cor 41.2).
- **(i)** The q₅ > 1 census is extended from B = 25 to B = 40 with no change in status: the entire known n = 5 exceptional stratum is DEEP and merge-frozen (M2, Cor 42.1).

**Part IX work program (posed here, resolved in Part IX).** Three questions emerged from §§41–43: (1) the two add-lift orphans were classified per-tuple by brute force; can the classification be lifted to the *whole family* (1, 1, p², q⁴, −r^k)? (2) WP-4: does any MITM tuple admit a usable *companion* triple (v, v, −2v) that the pairing/diagonal inventory could have missed? (3) how rare are the template solutions 2 + p² + q⁴ = r^k? Part IX answers all three.
