# Part XXVI (WP-31): the corrected-census horizon push, the transfer dichotomy,
# the divisor sitting hierarchy, and the DARK re-scope

**Status legend:** ▸ proved here ◂ cited ✦ open. Machine verification: `verifiers/verify_part26.py`
(pure Python, exact integer arithmetic, 132 pinned assertions; log `logs/v26_run.log`, ALL DONE
green). All seven WP-31 fronts run **simultaneously** in one verifier pass; the fronts are
computationally independent (R1/R2/R3 scan disjoint strata, R4/R4b audit the union, R5 records),
so their verifications are independent and each is stated separately below.

---

## §124. Theory I: the q = 99 repair, the transfer dichotomy, and the divisor sitting hierarchy

### 124.1 The q = 99 repair (ledger (dd)(i)) ▸

**Defect.** Part XXV's R1 instrument `scan7(qrange, prange, pat)` was invoked with the
*hardcoded* q-ranges `range(3, 99, 2)` (patterns A, B) and `range(2, 99, 2)` (pattern C).
The admissibility condition inside the loop is q⁴ + 16 ≤ OFFB; with OFFB = 10⁸ the largest
admissible odd q is 99 (99⁴ + 16 = 96 059 617 ≤ 10⁸). The hardcoded bound 99 therefore
silently skipped exactly the odd slot q = 99 in patterns A and B (all even q ≤ 98 were
covered; 100⁴ + 16 > 10⁸).

**Lemma 124.1 (blast radius).** The q = 99 slice contains no member with r ≤ 5·10⁷ and no
member at any height r ≤ 99⁴; in particular every Part XXV census pinned at r ≤ 5·10⁷, and
every census at heights below 99⁴, is unaffected by the repair.
*Proof.* Every member of the q = 99 slice has r = 3 + p² + 99⁴ + s² ≥ 3 + 9 + 96 059 601 + 9
= 96 059 622 > 9.6·10⁷ > 5·10⁷, and r > 99⁴ strictly. ∎

**Repair.** Part XXVI computes the q-bound from the horizon: qmax = ⌊(OFFB − 16)^{1/4}⌋ + 2.
At OFFB = 2·10⁸ this gives qmax = 120, largest admissible odd q = 117, largest admissible
even q = 118.

**Machine check (threefold).**
(i) The corrected `scan7` at OFFB = 10⁷ (where the repair changes nothing, qmax = 58 < 99)
reproduces the pinned Part XXIV sub-census n_off7 = 52 101 019 **exactly**.
(ii) In the full run, all sub-censuses reproduce exactly: 2 817 661 (r ≤ 10⁶), 52 101 019
(r ≤ 10⁷), 124 563 019 (r ≤ 2·10⁷), 395 379 683 (r ≤ 5·10⁷) — Parts XXII/XXIII/XXIV exact.
(iii) The corrected 10⁸ census differs from Part XXV's truncated one **only** as Lemma 124.1
predicts: mirror hits by type at r ≤ 10⁸ corrected are 1214/14/**157**/4 against the
truncated 1214/14/155/4 — the q = 99 slice adds exactly two q⁴-type hits, both pattern-B
(B/q4: 117 → 119); every other (pattern, type) cell is unchanged.

**Corrected horizons.** n_off(r ≤ 2·10⁸) = 2 256 994 103 PC+ND ordered members (Part XXV
counted 943 467 414 at r ≤ 10⁸ with the truncated range). Integer dichotomy exact with a
23 267 976-point float cross-check: 0 mismatches.

### 124.2 The transfer dichotomy, formalized ▸

**Setting.** A *family breach* is a mirror hit on a family member (1,1,1,1,p²,q⁴,−r),
4 + p² + q⁴ = r: a triple (−r, t, r − t), t ∈ {1, p², q⁴}, with ρ′ = rad(r)·rad(t)·rad(r−t) < r,
graded SUB (ρ′ < R), BOUND (ρ′ = R), SUPER (ρ′ > R), where R = rad(p)·rad(q)·rad(r).

**Proposition 124.2 (grade ⇒ membership dichotomy).** Every SUPER-radical family breach
sits on an exceptional member (R < r). Every SUB-radical family breach on a non-exceptional
member (R > r) is tower-certified: λ(T_hit) = log ρ′/log R < 1 automatically.
*Proof.* SUPER means ρ′ > R, and ρ′ < r (hit), hence R < r. For SUB, ρ′ < R gives the
inequality directly. ∎

**Corollary 124.3 (the observed dichotomy — now exact at the new horizon).** At every audited
family horizon (10⁸, 3·10⁸, 10⁹, 3·10⁹) every SUPER breach is carried by a gap tuple with
Λ⁷ = Λ⁺(T_hit) attained AT the hit, and every SUB breach is tower-certified and lives off
the exceptional set. The Part XXVI instrument pins the dichotomy **exactly** at r ≤ 3·10⁹:
SUPER on exceptional members 2/2, SUB off the exceptional set 1/1, violations 0 — the
cumulative 3/3 record (q(T) = 1.0094, 1.0117, 1.0124). ✦ (open: the converse implications at
every horizon.)

**Family silence.** The mirror-silence census extends unchanged: still exactly 3 breaches at
r ≤ 3·10⁹ (1 545 865 PC+ND members; count regressions 675 835 / 272 119 / 118 965 / 47 632 /
20 653 / 3 492 all exact). No fourth breach between 10⁹ and 3·10⁹.

### 124.3 The divisor sitting hierarchy (the g ≥ 3 front) ▸

**Def 124.4.** For an n-tuple a with H = max |aᵢ| and R = rad(a), the *d-divisor sitting
form* (d ∈ ℤ≥1) is the mirror triple (−H, d, H − d). If d | H then g = igcd(H, d, H − d) = d,
M′ = H/d, and
  ρ′(d) = d · rad(H/d) · rad((H − d)/d) = d · rad(H/d) · rad(H/d − 1),
so λ_d = log ρ′(d)/log R. (d = 1 and d = 2 are the sitting forms of Parts XXIII–XXV.) A
tuple is *d-dominant* if λ_d < 1 ≤ λ_1 for some d ≥ 2.

**Prop 124.5 (divisibility inheritance).** Let H = 2·3^k. The divisors of H with d ≤ 12 are
{1, 2, 3, 6}, and ρ′(1) = 6·rad(2·3^k − 1)·… (rad(H) = 6), ρ′(2) = 6·rad(3^k − 1),
ρ′(3) = 6·rad(2·3^{k−1} − 1) (k ≥ 1), ρ′(6) = 18·rad(3^{k−1} − 1) (k ≥ 1).
*Proof.* Direct computation of igcd and rad on H = 2·3^k. ∎

**Proposition 124.6 (the divisor dominance locus is INHABITED at d = 6 — the first g ≥ 3
sitting realizations) ▸.** Machine census over all 72 even-H tuples of Ẽ₉ (§126): the
d-divisor dominance locus (some d ∈ [2, 12], d | H, with λ_d < 1 ≤ λ_1) is inhabited by
**10 tuples**, argmin distribution **[(2, 4), (6, 6)]**, all 10 with M′ > ρ′ (genuine):
  - H = 63 336 006 = 2·3⁵·19⁴ (4 rotations): λ₆ = 0.8990, M′ = 3 ⁵·… = 10 556 001 > ρ′ = 9 025 380;
  - H = 94 517 766 = 2·3⁹·7⁴ (2 rotations): λ₆ = 0.9264, M′ = 15 752 961 > ρ′ = 15 506 820;
  - H = 2·3¹⁵ = 28 697 814 (4 tuples, the Part XXV g-2 cluster): λ₂ = 0.9596 / 0.9451,
    M′ = 14 348 907 > ρ′ = 7 826 676.
Each d = 6 instance yields the g-corrected abc witness triple (−H, 6, H − 6) with
q(T) = log M′/log ρ′ ≈ 1.0468 (H = 63 336 006). ✦ *Realizability caveat (open, WP-32):* the
sitting realization of Thm 108.2/116.2 requires t to be a group-sum of tuple entries
(disjoint-support labels); d = 2 is realized by the two unit entries (1 + 1), but with only
three unit entries and no 2/3/4/5 entries, d = 6 is **not** a group-sum of the tuple
(1,1,1,591361,2401,62742241,−H) under pairwise-coprime merging (the reachable merge-sums
from {1,1,1} are {1, 2, 3}), so the d = 6 witnesses are **standalone** g-corrected abc hits
parametrized by exceptional-set heights, not T-realizations of their parent tuples. The
search for tuples realizing d = 6 sitting forms (e.g. containing 1, 2, 3 or 2, 4 entries) is
WP-32.

**Per-height detail at H = 2·3¹⁵** (R = 4 592 874, tuple (1,1,1,28561,14641,28654609,−H)):
λ₁ = 1.2362, λ₂ = 1.0347, λ₃ = 1.2362, λ₆ = 1.1007 — all divisor forms blocked on the DARK
tuples (the g-2 dominance is strictly a property of the sub-1 cluster, not of the height).

### 124.4 The DARK re-scope ▸

Part XXV's DARK conjecture ("every DARK tuple has height H = 2·3^k, all heights even")
**fails as stated**. At Ẽ₉ the DARK set (non-DEEP, Λ⁷ ≥ 1) has **8** tuples: the 6 known
hit-free tuples at H = 2·3¹⁵ and **2 new tuples at the ODD height H = 176 969 853 =
3¹⁴·37** — (1,1,1,25,16,176969809,−H) and its rotation, q7 = 1.1505, Λ⁷ = 1.047763 — which
are **hit-carrying gap tuples** (§126). Machine pins: DARK-in-stratum 6, DARK-off-stratum 2.
Corrected structure (Prop 124.7): both DARK heights satisfy ω(H) = 2 with 3 | H
(pf = {2:1, 3:15} and {3:14, 37:1}), and the DARK set splits into a hit-free stratum
(2·3^k) and a gap-carrying stratum. ✦ (open: the ω(H) = 2, 3 | H re-scope; WP-32.)

---

## §125. The censuses: off-family r ≤ 2·10⁸, family r ≤ 3·10⁹, k = 2 at r² ≤ 10¹⁴

### 125.1 Off-family at r ≤ 2·10⁸ (with the q = 99 repair) ▸

2 256 994 103 PC+ND ordered members; **2 068 mirror hits on 2 053 members** (t=1: 1871,
t=p²: 16, t=q⁴: 176, t=s²: 5), grades SUB 2061 / BOUND 0 / **SUPER 7 on 6 members** (was 5
on 4 through Part XXV), pattern-aware power-swap symmetry exact (A: p2 = s2 = 2; C: p2 =
s2 = 1). Records: the overall exceptional record q7 = 1.4334 (47 474 973 = 3²·7⁴·13³) and
the mirror record q(T) = 1.4433 (512001) are both **unreached** at 2·10⁸; the Part XXV
sub-record mirror hit q(T) = 1.3439 at all 15 members of 99⁴ = 3⁸·11⁴ is regression-exact.
Exceptionals 420 in 306 swap orbits (270/196 at 5·10⁷ exact); coincidence census 116
multi-member heights carrying 327 members (96 rotations + 20 additive; 73/217 at 5·10⁷
exact).

**NEW: the hit-height multiplicity census (the 99⁴-type classification).** 158 heights
carry ≥ 2 mirror-hit members (2 003 hit-members). The top multiplicities DWARF the
99⁴ (15) and 3¹⁶ (13) phenomena:
  172788309 → **132**, 37812501 → 86, 107187501 → 81, 199644669 → 76, 89480469 → 73,
  126756333 → 47, 114084126 → 44, 62720001 → 42 — **all additive coincidences**.
✦ (open: the structure of giant additive-coincidence heights; WP-32.)

### 125.2 Family at r ≤ 3·10⁹ ▸

1 545 865 PC+ND members (sub-censuses exact through 10⁹); silence holds — exactly 3
breaches, the transfer dichotomy exact 3/3 (§124.2); 68 exceptionals (56 at 10⁹ exact);
**NEW family exceptional record q7 = 1.2280 at 4 + 45387² + 16⁴ = 2 060 045 309
(R = 38 447 094)** — the first family-record advance since Part XXII (1.1682).

### 125.3 The k = 2 stratum at r² ≤ 10¹⁴ ▸

2 032 PC+ND members (1041 at 10¹³, 523 at 10¹², 256 at 10¹¹, 133 at 10¹⁰ — all exact);
**19 exceptionals** (8 new); **NEW OVERALL k=2 RECORD q7 = 1.2515 at
4 + 7141358² + 361⁴ = 7142547²** — dethroning the (2,1,3) record q7 = 1.2263 that stood
since Part I.

---

## §126. The Ẽ₉ audit: telescoping, DEEP, DARK re-scope, divisor hierarchy, depth-4 exhaustion

Ẽ₉ = 507 = 68 family + 19 k=2 + 420 off-family; PC+ND on all; tower telescoping exact on
all 507 (<1e-9); DEEP 484; **Λ⁷ < 1 on exactly 18 tuples — unchanged** despite +104 tuples
(the sub-1 set is saturated at this scale: 15 non-DEEP + 3 merge-rescued, composition
unchanged); hit-carrying 19. Hit grades SUB 66 / BOUND 6 / **SUPER 54 on 8 tuples**; deep
window 42/42 with 0 violations (Cor 104.5); 0 non-A hits, 0 A-certified non-mirror hits.

**Gap tuples.** 8 gap tuples (hits with Λ⁷ ≥ 1), tower attained AT the best hit **8/8**:
G1–G6 (Parts XXII–XXIV) plus the **NEW gap tuple G8** = (1,1,1,25,16,176969809,−176969853)
in 2 rotations, q7 = 1.1505, Λ⁷ = 1.047763 = Λ⁺(T_hit), best hit (44, 176969809, −H),
ρ′ = 32 485 926 > R = 14 766 330, q(T) = 1.0980 — the best SUPER-radical mirror hit on
record, and the first SUPER hits on a non-DEEP tuple that is also DARK (12 SUPER hits on
the 2 rotations).

**Pattern-A g-structure census.** 72 even-H tuples; λ(t=2) < λ(t=1) on 66; the g-2
dominance locus **exactly stable at 4** (all at H = 2·3¹⁵); t=1 sub-radical on 0; both
blocked on 68 (Part XXV: 68/62/4/0/64).

**2·3^k stratum census.** Exactly one 2·3^k height in Ẽ₉: k = 15, carrying (10 tuples,
0 DEEP, 4 Λ⁷<1, 6 DARK) — the Part XXV footprint stable. The DARK-subset test fails as
stated (6 in, 2 out; §124.4).

**Divisor sitting hierarchy.** §124.3/Prop 124.6: locus of 10 tuples, argmin [(2,4),(6,6)],
all genuine; per-height detail at 2·3¹⁵ all blocked (λ₁ = 1.2362, λ₂ = 1.0347, λ₃ = 1.2362,
λ₆ = 1.1007).

**Depth-4 exhaustion (Thm 112.2 bound reached by the search).** On all 507 tuples, the
hidden-hit census (g=1, q>1, non-sitting) and the g-block hunt (λ<1 triples) extended
through **four** PC-merge levels — the full theory depth n − 3 = 4: depth 2/3/4 return
**0 new instances at every level** for both instruments. The hidden phenomenon remains
36 hits on the 3 merge-rescued tuples (all (−1195061, 3, 1195058), q(T) = 1.0173); the
g-block census remains 28 g=1 + 12 g≥2 (all genuine, 0 blocked) at depth ≤ 1; max observed
attainment depth 1 against the bound 4. R4b sub-1 branches: 18, depth distribution
[(0,15),(1,3)], g-split 14/4, SITTING 15 + COLLAPSE 3, repair check 0 (the g-corrected
realization is the only form — Thm 116.2 repair clause stable on all 4 g≥2 attainments).

**Records at Ẽ₉.** q7 ∈ [1.0000, 1.4334]; off-family 1.4334; family 1.2280; k=2 1.2515;
best per-tuple hit quality 1.3418 (unreached); mirror records 1.4433 (512001, both members)
and 1.0980 (G8, SUPER).

---

## §127. Ledger, work program

**Machine verification.** `verifiers/verify_part26.py`: 132 pinned assertions, exit 0, ALL
DONE (run time 11 734.1 s ≈ 3.26 h; predicted 11 699 s); sieve SB2 = 2·10⁸+2; self-tests rad_s vs rad_big (2·10⁸, 5·10⁸)
and rad_s vs rad (10⁶, 2·10⁶), seed 21.

**Ledger (dd).**
- **(dd)(i) — the q = 99 repair (disclosure).** Part XXV's R1 census at r ≤ 10⁸ used the
  hardcoded q-range `range(3,99,2)`, silently skipping the admissible odd slot q = 99
  (99⁴ + 16 ≤ 10⁸). All r ≤ 5·10⁷ results unaffected (Lemma 124.1, machine-verified
  threefold). Corrected counts: 10⁸ hits 1387 → 1389 (exactly two B/q4 additions from the
  q = 99 slice); the 2·10⁸ horizon counts are recorded in §125.1. Instrument repaired to
  computed q-bounds (qmax = ⌊(OFFB−16)^{1/4}⌋ + 2).
- **(dd)(ii) — the divisor sitting hierarchy is inhabited at g = 6; the DARK conjectures
  fail as stated.** Six new d = 6-dominant tuples (2 heights, 10/10 genuine M′ > ρ′) give
  the first g ≥ 3 divisor-sitting abc witnesses (standalone; realizability open); the
  all-even DARK pattern breaks at the odd height 3¹⁴·37 and the 2·3^k DARK-subset conjecture
  fails (6 in / 2 out) — re-scoped to ω(H) = 2 with 3 | H (open).
- **(dd)(iii) — records and breaches.** Third family breach count stands at 3 (no fourth
  through 3·10⁹; dichotomy exact 3/3); NEW family exceptional record q7 = 1.2280 at
  2 060 045 309; NEW overall k=2 record q7 = 1.2515 at 7142547² (the Part I record dethroned);
  NEW gap tuple G8 at 3¹⁴·37 with the best SUPER mirror hit q(T) = 1.0980; the giant
  hit-height multiplicity phenomenon (top 132 at 172788309, all additive coincidences);
  depth-4 exhaustion of both hidden instruments (0 through n − 3 = 4).
- No ledger entry for: the off-family/family/k2 count regressions (all exact), the Λ⁷<1 set
  (unchanged at 18), the sub-1/attainment/hidden/g-block censuses (all regression-exact),
  the deep window (42/42), power-swap symmetry (exact) — all confirm the standing repaired
  statements.

**Work program.** WP-31 closed. **WP-32 opened**: (a) the ω(H) = 2, 3|H DARK re-scope and
the hit-free vs gap-carrying DARK stratification; (b) divisor-sitting realizability — find
tuples whose group-sum closures realize d = 6 (and beyond) sitting forms, converting the
standalone g = 6 witnesses into T-realizations; (c) the structure of giant
additive-coincidence hit heights (132 at 172 788 309 = 3⁷·79007); (d) the transfer
dichotomy converse at the 10¹⁰ family horizon; (e) horizons 5·10⁸ / 10¹⁰ / 10¹⁵; (f) the
DARK-tower: do the 2 hit-carrying DARK tuples attain Λ⁷ = Λ⁺(T_hit) under merge refinement
(the G8 attainment already confirms it); (g) untouched queue: WP-26 (Lean 4),
WP-18/WP-17/WP-10/WP-14/WP-12.
