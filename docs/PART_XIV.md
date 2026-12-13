# PART XIV — The Unitary-Divisor Parametrization, the Closed WP-17a Census, and the Refutation of Type-III Silence (§68–§72)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XIII. This part executes three work programs simultaneously: WP-17a is **closed** (the (γ2) census reaches q ≤ 31623, q⁴ + 2 ≤ 10¹⁸, through a new exact parametrization by **unitary divisors** — Thm 68.1 — which also generates the d = 1 identity family of Thm 57.2 and a previously invisible **d = 3 strand** of 5474 members); the sitting catalogue of WP-19 is scaled 30× and extended to n = 6 — with a **refutation**: Conjecture 66.2 (type-III silence) is **false** (ledger (s)), though a refined phenomenon survives; and the type-I inversion reaches splits ≤ 512, where the embedded-quality maximum **saturates** at 0.9360.

---

## §68. The unitary-divisor parametrization of (γ2) ▸

Throughout, a **(γ2) member** is a PC+ND add-lift template tuple (1, 1, p², q⁴, −r²) with p, q odd ≥ 3, 2 + p² + q⁴ = r², (p, q, r) pairwise coprime, r not a perfect power (template convention), which forces r ≡ 2 (mod 4) (Prop 57.1).

**Theorem 68.1 (Unitary-divisor parametrization). ▸** *The (γ2) members are in bijection with pairs (q, d) where q odd ≥ 3 and d is an **odd unitary divisor** of M = q⁴ + 2 (i.e. d | M with gcd(d, M/d) = 1), d < M/d, p = (M/d − d)/2 ≥ 3, satisfying the **coprimality condition***

  **(c)** *for every prime t | q: d² ≢ ±2 (mod t).*

*Explicitly d = r − p, M/d = r + p. The correspondence (q, d) ↦ (1, 1, p², q⁴, −r²) produces a (γ2) member if and only if (c) holds, and every member arises from exactly one pair. Both the odd-parity requirement and the (γ2) condition r ≡ 2 (mod 4) are **automatic** — no congruence condition on d beyond oddness is needed.*

**Proof.**

*(a) Passage from a member to a unitary divisor.* Given a member, factor r² − p² = q⁴ + 2 = M as (r − p)(r + p). Put d = r − p, e = r + p: both positive (r > p since r² = p² + M), and both **odd** (r is even, p is odd). Their product is M, and

  gcd(d, e) = gcd(r − p, r + p) | gcd(r − p, 2r) and | gcd(r − p, 2p);

since d, e are odd, gcd(d, e) is odd, hence gcd(d, e) | p and gcd(d, e) | r (halving is invertible mod the odd gcd: gcd(d,e) | (d+e) = 2r and (e−d) = 2p, and being odd it divides r and p). Pairwise coprimality gives gcd(d, e) = 1: **d is unitary**. Since d < e and p = (e − d)/2 ≥ 3, the pair (q, d) is admissible.

*(b) Passage back.* Conversely let q odd ≥ 3, d a unitary divisor of M = q⁴ + 2 with e = M/d > d, p = (e − d)/2 ≥ 3, r = (e + d)/2. Then de = M gives r² − p² = ((e+d)² − (e−d)²)/4 = de = q⁴ + 2, i.e. 2 + p² + q⁴ = r².

*Parity is free.* q odd ⟹ q⁴ ≡ 1 (mod 16) ⟹ M ≡ 3 (mod 8). So M is odd, d and e are odd, and de ≡ 3 (mod 8) forces {d mod 8, e mod 8} ∈ {(1,3), (3,1), (5,7), (7,5)}. In all four cases d + e ≡ 4 (mod 8) and e − d ≡ 2 (mod 4), so p = (e − d)/2 is **odd** and r = (d + e)/2 ≡ 2 (mod 4), i.e. v₂(r) = 1 — the (γ2) condition holds **automatically**. (No even unitary divisor of M exists since M is odd; the parametrization never leaves the (γ2) sub-case.)

*Coprimality ⟺ condition (c).* Let t be a prime with t | q. Then q⁴ ≡ 0 (mod t), so de = q⁴ + 2 ≡ 2 (mod t); in particular t ∤ d and t ∤ e. Now:

  t | p ⟺ t | e − d ⟺ e ≡ d (mod t) ⟹ d² ≡ de ≡ 2 (mod t),
  t | r ⟺ t | e + d ⟺ e ≡ −d (mod t) ⟹ −d² ≡ de ≡ 2 (mod t) ⟹ d² ≡ −2 (mod t).

Conversely, if d² ≡ 2 (mod t): then de ≡ 2 ≡ d² and d ≢ 0 (mod t), so e ≡ d (mod t) and t | e − d; since t is odd, t | (e − d)/2 = p. If d² ≡ −2 (mod t): then de ≡ 2 ≡ −d², so e ≡ −d (mod t), t | e + d, and t | (e + d)/2 = r. Hence

  t | gcd(p, q) or t | gcd(r, q)  ⟺  d² ≡ ±2 (mod t),

and since every prime divisor of q is covered, condition (c) is **exactly** pairwise coprimality of (p, q, r) — the PC condition of the template (unit entries are coprime to everything).

*ND is free.* With PC in hand, ND is the parity-free argument of Prop 45.0(iii) ◂: p² = q⁴ would give q | p against gcd(p, q) = 1 and q ≥ 3; p² = r² is impossible as p < r; q⁴ = r² would give r = q² < r² = 2 + p² + q⁴, absurd; and the unit entries 1, 1 duplicate by design (the template's own convention). So every candidate satisfying (c) is a PC+ND member — the only census-side rejections are the is_pp(r) template exclusion. ∎ *(Machine: R1 below enumerates all (q, d) with q ≤ 31623 and re-checks PC, ND and the identity 2 + p² + q⁴ = r² on every candidate: **0 failures** — Thm 68.1 is exact.)*

**Corollary 68.2 (The d = 1 strand is exactly Thm 57.2). ▸** *d = 1 is always unitary, e = q⁴ + 2, and (c) reads: 1 ≢ ±2 (mod t) for all primes t | q, i.e. t ∤ 3 — precisely 3 ∤ q. Hence*

  *d = 1 members ⟺ q odd ≥ 3, 3 ∤ q, giving (1, 1, ((q⁴+1)/2)², q⁴, −((q⁴+3)/2)²),*

*which is the identity family of Thm 57.2 ◂ (Part XII). The census count must therefore equal #{q odd ≤ Q : 3 ∤ q} with zero exclusions — verified exactly at Q = 31623: 10540 = 10540.* ∎

**Corollary 68.3 (The d = 3 strand; correction of an in-draft derivation). ▸** *d = 3 occurs in the parametrization exactly when: (i) 3 is a **unitary** divisor of M, i.e. v₃(q⁴ + 2) = 1; (ii) p = (q⁴ − 7)/6 ≥ 3; (iii) condition (c): 9 ≢ ±2 (mod t) for all primes t | q, i.e. 7 ∤ q and 11 ∤ q. Condition (i) reads: 3 ∤ q (necessary for 3 | M since q⁴ ≡ 0 mod 3 otherwise) and q⁴ ≢ 7 (mod 9), i.e. q ≢ ±2 (mod 9). Hence*

  *d = 3 members ⟺ q odd, 3 ∤ q, q ≢ ±2 (mod 9), 7 ∤ q, 11 ∤ q, giving (1, 1, ((q⁴−7)/6)², q⁴, −((q⁴+11)/6)²),*

*an infinite family by CRT (e.g. q = 5: (103, 5, 106); q = 13: (4759, 13, 4762) — both present in the Part XIII census violation-adjacent lists). The census count matches the prediction exactly at Q = 31623: 5474 = 5474.*

**Remark (correction notice).** An early draft of this Part derived "3 | p for every d = 3 member", which would make the strand empty. The census member (103, 5, 106) — 2 + 103² + 5⁴ = 106², d = 106 − 103 = 3 — refutes that derivation: the correct obstruction is **unitarity** (v₃(M) = 1, i.e. q ≢ ±2 mod 9), not divisibility. No published Part asserted the false claim; ledger entry not required.

**Remark (general strands).** For any fixed integer d₀ ≥ 1, the d = d₀ strand is a pure congruence family precisely when d₀² ± 2 have the same prime support for all relevant reductions — in general (c) couples d₀ to q through the primes of d₀² − 2 and d₀² + 2: t | q is admissible iff t ∤ (d₀² − 2)(d₀² + 2) and d₀ is a unitary divisor of q⁴ + 2. The d-histogram (§70) shows strands d = 1, 3, 9, 11, 33, 19, … dominating, consistent with small d₀ having few forbidden primes.

---

## §69. The sitting catalogue at scale: Conjecture 66.2 refuted ▸

The Part XIII catalogue (R5) ran on one 3016-tuple corpus (|a|∞ ≤ 200, one seed) and found 0 type-III hits in 564 coprime accidental triples — elevated to Conjecture 66.2 ✦. Part XIV scales the catalogue to **four corpora** and **n = 6** (partition/merge/type trichotomy via singleton + two disjoint pairs from the remaining n − 2 entries; pairs and merges as in Part XII §58):

- **REGRESSION** (3016 5-tuples, Part XII/XIII seed — must reproduce exactly);
- **corpus A** (30000 random PC+ND 5-tuples, |aᵢ| ≤ 400, seed 1414) **+ all 50 exceptional (γ2) tuples** of §70;
- **corpus C** (30000 random PC+ND 5-tuples, small entries |aᵢ| ≤ 60);
- **corpus B** (10000 PC+ND **6-tuples**, prime-supported: 5 distinct primes from [3, 200) with random signs (30% squared if ≤ 13), 6th entry −sum, |a₆| ≤ 1200).

Quality of a coprime triple T = (x, y, z): q(T) = log max|x,y,z| / log(rad(x)rad(y)rad(z)) — an abc hit iff q(T) > 1. Triple counts use full_triples (all entry/pair-form zero-sums with max ≥ H).

**Results.**

| corpus | triples | type I / II / III | coprime III | q(T)>1: I / II / **III** | max q(III) |
|---|---|---|---|---|---|
| REGRESSION | 214 640 | 124 338 / 88 860 / 1442 | 564 | 24 / 36 / **0** | 0.6623 |
| A (30050 tuples) | 2 148 224 | 1 246 650 / 894 450 / 7124 | 2922 | 126 / 144 / **0** | 0.8255 |
| C (small entries) | 2 143 256 | 1 232 524 / 861 630 / 49 102 | 19 686 | 2472 / 2172 / **84** | **1.292** |
| B (n = 6, primes) | 2 369 584 | 0 / 382 134 / 1 987 450 | 1 479 060 | 0 / 48 / **252** | **1.4266** |

The regression corpus reproduces Part XIII exactly (124338/88860/1442; coincidence-free type III 1354; same argmaxes).

**Refutation (ledger (s)). Conjecture 66.2 is FALSE.** Corpus C contains **84 coprime type-III abc hits**, maximum q(T) = **1.292**: the triple (−81, 1, 80) sits as an accidental (type-III) triple of the PC+ND tuple (37, 38, 43, −39, −79) (its coefficient vector is a non-partition, non-merge relation with |c|∞ ≤ 2). Corpus B extends the refutation to n = 6: **252 coprime type-III hits**, maximum q(T) = **1.4266** — the triple (−128, 3, 125) (q = 1.4266, the strongest known 5-value hit) sits as an accidental triple of (−41, 101, 7, −3, 61, −125). The Part XIII hit-free phenomenon (0/564) was an artifact of the entry regime, not a structural law.

**What survives (Conjecture 66.2′, refined silence ✦).** The data are sharply structured:

1. **Exceptional tuples are hit-free in type III.** Corpus A includes all 50 exceptional (γ2) tuples of §70 among its 30 050: **0** type-III hits on 2922 coprime accidental triples. Every type-III hit observed sits on a tuple with q₅ < 1.
2. **Type-III quality is a small-height / small-radical phenomenon.** max q(III) collapses with entry size: 1.292 (|a| ≤ 60) → 0.8255 (|a| ≤ 400); and it re-emerges at n = 6 precisely because the prime-supported construction forces small radicals at moderate height. The accidental stratum produces hits only when the ambient entries are smooth — the same radical-collapse mechanism as Thm 62.1, now on triples.

**Revised inverse program (§59 reading).** The claim "abc hits inside PC+ND tuples sit only in partition or merge type" is refuted. The correct statement supported by the data: *hits sit in partition or merge type on exceptional tuples, and the accidental stratum is silent exactly there* (66.2′). The manufacture dichotomy (Thm 53.1–53.3) is untouched — it quantifies over all usable triples, not by sitting type.

---

## §70. WP-17a closed: the (γ2) census at q ≤ 31623 ▸

Thm 68.1 reduces the census to factoring M = q⁴ + 2 ≤ 10¹⁸ and enumerating unitary divisors — no divisor-pair scan of r is needed. R1 enumerates all q odd ≤ 31623 (the WP-17a target: q⁴ + 2 ≤ 9.999·10¹⁷ < 10¹⁸), applies (c), and re-verifies PC/ND/the defining identity on every candidate (defense in depth; 0 failures).

| horizon | members | source |
|---|---|---|
| q ≤ 9999 | **21747** | matches Part XIII's independent divisor-pair enumeration exactly |
| q ≤ 31623 | **76439** | new (3.52× scale-up); **WP-17a closed** |

**Strand counts (both exact).** d = 1: **10540** = #{odd q ≤ 31623 : 3 ∤ q} (Cor 68.2, zero exclusions). d = 3: **5474** = #{odd q ≤ 31623 : 3 ∤ q, q ≢ ±2 (mod 9), 7 ∤ q, 11 ∤ q} (Cor 68.3). Distinct d values: 30678; members with d > 99: 50487 (66.05%).

**d-histogram (d ≤ 99, top 15).**

| d | 1 | 3 | 9 | 11 | 33 | 19 | 27 | 57 | 73 | 43 | 89 | 99 | 59 | 67 | 83 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| # | 10540 | 5474 | 2284 | 1371 | 1158 | 955 | 717 | 653 | 487 | 478 | 440 | 375 | 289 | 264 | 245 |

**Exceptional members: 50 with q₅ > 1** (33 known at q ≤ 9999 + **17 new**). All satisfy the deepness criterion in its k = 2 form (Cor 46.1 ◂ via Thm 53.4: rad(r)·rad(r² − 1)² ≥ rad(p)·rad(q)·r², with rad(r² − 1) = rad(r−1)rad(r+1)) — **0 violations**, consistent with WP-10/14 (all 18 known violations remain q < 1; none added).

**Quality landscape.** The largest quality in the census is the **known** Ljunggren tuple of Part XII, here recovered at d = 28323:

  2 + 239² + 169⁴ = 28562²,  q₅ = 1.1212,  r = 28562 = 2·14281 (squarefree),

with 169 = 13² — the (γ2) record **stands** (no new record). Among the **17 new** members (q > 9999) the maximum is

  2 + 7781423² + 12095⁴ = 146495834²,  q₅ = 1.0572,  d = 138714411,  r = 2·17⁴·877.

The overall n = 5 record q₅ = 1.1496 (k = 1, height 54043, Part XIII) and the overall record q₆ = 1.4305 (Part XIII) stand. Selected new members:

| member | q₅ | d | note |
|---|---|---|---|
| 2 + 7781423² + 12095⁴ = 146495834² | **1.0572** | 138714411 | largest new quality; r = 2·17⁴·877 |
| 2 + 64006165502521² + 10091⁴ = 64006165502602² | 1.0502 | 81 | H ≈ 4.1·10²⁷ |
| 2 + 4102242001² + 20041⁴ = 4121857042² | 1.0366 | 19615041 | H ≈ 4.1·10¹⁸ |
| 2 + 1859584241281² + 11617⁴ = 1859584246178² | 1.0302 | 4897 | r = 2·19³·135557971 |
| 2 + 273118519383503² + 25735⁴ = 273118519384306² | 1.0144 | 803 | largest new height ≈ 7.5·10²⁸ |

**DEEP audits (r ≤ 10⁷): 15 members, all DEEP** (ε = Λ − 1 ≥ (q₅ − 1)/2 by the g-corrected full inventory), e.g. 2 + 724801² + 1423⁴ = 2150738²: Λ = 1.2188, ε = 0.2188 ≥ 0.0136. These are exactly the 15 (γ2) members with r ≤ 10⁷ already audited in Part XIII (all 17 new members have r > 10⁷ and remain criterion-verified but deferred): cumulative DEEP audit **36 of 78 exceptional tuples, 0 failures**.

**Coincidence phenomenon (remark).** The census contains repeated heights from distinct (p, q): 22378² (q = 53, p = 22201; q = 149, p = 2809), 200842² (q = 337, 407), 1378642² (q = 683 with p = 1297321 and p = 466489), 151230338² (q = 8327, 11593), 613620002² (q = 12991, 24289) — i.e. r² − 2 = p² + q⁴ admits several representations. Each yields a distinct exceptional tuple with identical quality. The largest height reached overall is ≈ 2.5·10³⁰ (2 + 1574636144402359² + 9859⁴, q₅ = 1.0333, d = 3 strand, known from Part XIII); the largest new height is ≈ 7.5·10²⁸ (q = 25735, d = 803).

**WP-20 datum.** Along the d = 1 identity family (10540 members at q ≤ 31623), exactly **1** member is exceptional (q = 25 = 5²): the density of exceptionals on the identity strand is ≤ 1/10540, down from 1/3332 at q ≤ 9999 — consistent with finiteness of exceptionals on the strand.

---

## §71. Type-I inversion at splits ≤ 512 (WP-17c) ▸

The hit-driven inversion of Parts XI–XIII is scaled to splits |t|, |s| ≤ 512 (16× the Part XII grid in each variable) over the **33 known hits** with q > 1.25, c ≤ 10⁶ (top: (343, 59049) q = 1.5471; (121, 255879) q = 1.4889; (37, 32768) q = 1.4829), all 12 signed arrangements each:

- candidates: **37 724 160**; distinct tuples passing PC+ND and usability: **357 540**;
- **exceptional: 0** (max embedded q₅ = **0.9360**, unchanged from splits ≤ 256);
- per-hit sub-audits of the top 3 confirm 0 exceptional embeddings with q₅ > 1 among 37.7 M candidates.

**Inversion-bound data (ledger (p) hypothesis).** max embedded q₅ across the four executed grids:

| splits ≤ | 1 | 64 | 256 | 512 |
|---|---|---|---|---|
| max q₅ | 0.7394 | 0.8494 | 0.9360 | **0.9360** |

The maximum has **saturated** at 0.9360 (attained already at splits ≤ 256): the strongest embedding of a q ≥ 1.25 hit into a PC+ND 5-tuple stays below 1 with margin 0.064 over a 37.7 M-candidate grid. This is the fourth datum for the hypothesis "embedded quality of a hit is bounded strictly below 1"; WP-17c is closed at the executed scale, with the bound conjecture (✦) promoted to the sharp open question: is sup = 0.9360 attained by the (125, 3, −128) hit family globally?

---

## §72. Ledger, census totals, work program

**Corrections.**
- **(s)** **Conjecture 66.2 (type-III silence) is refuted**: 84 coprime type-III hits at small entries (max q(T) = 1.292, triple (−81, 1, 80) in (37, 38, 43, −39, −79)) and 252 at n = 6 (max 1.4266, triple (−128, 3, 125)). Replaced by **Conjecture 66.2′**: the accidental stratum is silent *on exceptional tuples* and its quality collapses with height (0 hits in corpus A incl. all 50 exceptional (γ2) tuples).
- Positive confirmations: Thm 68.1 exact (0 candidate failures on the full q ≤ 31623 scan); sub-census q ≤ 9999 = 21747 reproduces Part XIII's independent enumeration; strand counts match Cor 68.2/68.3 exactly (10540, 5474); regression catalogue reproduces Part XIII bit-for-bit; k = 1 census regression reproduces (28558/7, 13804/3, 26081/11; violations 5/6/6; exceptional tuples 10/11); the d = 3 correction is internal to this Part's draft (Remark in §68 — no published claim affected).

**Exceptional census after Part XIV.**
- n = 5: **62** template tuples with q₅ > 1 — 50 (γ2) k = 2 (33 + 17 new), 7 (α)+(β) k = 1, 2 k = 3, 3 (γ1) k = 1.
- n = 6: **16** (unchanged).
- Total **78**; **36 audited DEEP** (all 21 k = 1 + 15 (γ2) r ≤ 10⁷, re-verified here bit-for-bit), 42 deferred with criterion status verified — **zero DEEP failures anywhere**.
- Records (all standing): q₆ = 1.4305 overall; q₅ = 1.1496 (k = 1) for n = 5; q₅ = 1.1212 (γ2) record (2 + 239² + 169⁴ = 28562², q = 169 = 13², Part XII — recovered here at d = 28323); largest new height ≈ 7.5·10²⁸ (q = 25735); largest height overall ≈ 2.5·10³⁰ (q = 9859, d = 3 strand).
- Criterion violations: **18 known, all q < 1**; the 50 (γ2) members with q₅ > 1 all satisfy the criterion (0 new violations).

**Work program (updated).**
- **WP-17a: CLOSED** — (γ2) census at q ≤ 31623 (q⁴ + 2 ≤ 10¹⁸) delivered via Thm 68.1. Next: q ≤ 10⁵ needs factoring q⁴ + 2 ≤ 10²⁰ (Pollard rho covers it; runtime is the constraint).
- ✦ **WP-10/WP-14 (merged)**: unchanged — prove criterion violations force q < 1; 18 violations, all consistent; +50 confirmations.
- ✦ **WP-15**: n = 6 Master Reduction (unchanged).
- ✦ **WP-17 remainder**: k = 1 census beyond r ≤ 10⁷ (sieve strategy > 10⁸); WP-17c closed at splits ≤ 512 with saturation at 0.9360 — remaining: prove the embedded-quality bound (sup = 0.9360?).
- ✦ **WP-19 (rewritten)**: prove/refute **Conjecture 66.2′** — (i) no coprime type-III hit sits on an exceptional PC+ND tuple (data: 0/2922 incl. all 50 (γ2) exceptionals); (ii) type-III quality collapses with height (1.292 → 0.8255 as the entry bound grows 60 → 400); extend catalogue to n ≥ 7 and to exceptional n = 6 tuples.
- ✦ **WP-20**: odd-part exponent pattern (unchanged); exceptional count along d = 1 strand now bounded by 1/10540 at q ≤ 31623 (datum for finiteness).
- ✦ **WP-18**: shift-radical hypothesis (unchanged).
- ✦ **WP-12**: Lean 4 scaffold (add Thm 68.1, Cor 68.2/68.3, Prop 66.1 already in; catalogue lemmas if formalized).

**Machine verification.** All claims are checked by `verifiers/verify_part14.py` (R1 (γ2) census q ≤ 31623 via unitary divisors with per-candidate PC/ND/identity re-verification, strand predictions, d-histogram, 50 q₅ > 1 members with criterion checks and 15 DEEP audits; R2 four-corpus sitting catalogue incl. the 50 exceptional tuples and the n = 6 prime-supported corpus; R3 inversion at splits ≤ 512 with per-hit audits of the top 3; R4 k = 1 census r ≤ 10⁷ regression), log `logs/v14_run.log`, exact integer arithmetic throughout (SPF sieve to 10⁷, trial division + Pollard rho + deterministic Miller–Rabin beyond). Runtime ≈ 9 min.
