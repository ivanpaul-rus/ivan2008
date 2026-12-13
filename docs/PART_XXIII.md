# PART XXIII — WP-28: The Horizon Push (off-family r ≤ 2·10⁷, family r ≤ 10⁸, k = 2 at r² ≤ 10¹¹), the Depth-Stratified Collapse Census, and the g-Block Hunt (§§112–115)

**Status legend:** ▸ proved here ◂ cited ✦ open. Conventions as in Parts I–XXII. WP-28 executes the horizon push on four simultaneous fronts. **(1) Scale-ups:** the off-family mirror census doubles to r ≤ 2·10⁷ — **124 563 019 PC+ND members, 669 mirror hits on 660 members, pattern A grows to 22 hits with the q⁴-slot newly inhabited** (Prop 113.1) — the family census grows 10/3× to r ≤ 10⁸ where **the mirror-silence breaks with exactly one hit** — super-radical, on a gap tuple, exactly as the transfer theory demands (Prop 113.2) — and the k = 2 stratum grows 10× to r² ≤ 10¹¹ with **three new exceptionals and a new #2 record q₇ = 1.2238** (Prop 113.3). **(2) The refreshed exceptional set Ẽ₇ = 204 = 29 family + 6 k = 2 + 169 off-family** receives the full audit: **Λ⁷ < 1 on 12 = 9 non-DEEP + 3 merge-rescued; 90 ordered hits = 48 SUB + 6 BOUND + 36 SUPER; 5 gap tuples (new: G5, the family tuple of the unique 10⁸ hit); the deep window verified 36/36; attainment at the best mirror hit 5/5; 0 non-A hits** (Prop 114.1). **(3) The depth-stratified collapse census (new instrument):** every sub-1 tower branch is tracked to its attaining triple WITH merge depth — the distribution is **[(depth 0, 9), (depth 1, 3)], far inside the theory bound depth ≤ n − 3 = 4**; all 12 branches carry g = 1 and H > ρ′; the hidden-hit census finds **36 g = 1, q > 1 triples at depth ≤ 1 on exactly the 3 merge-rescued DEEP tuples and no others** (Prop 114.2). **(4) The g-block hunt (Thm 108.0(iii) locus):** across the depth ≤ 1 closure of all 204 tuples there are **22 sub-radical (λ < 1) triples, every one with g = 1 — the g-block locus stays uninhabited** (Prop 114.3). **(5) Ledger (aa):** Part XXII's sitting form "t = 1" is census-accidental — the new non-DEEP sub-1 tuple (1, 1, 1, 4, 65⁴, 43², −3⁹·907) attains its tower minimum at the sitting mirror triple (−H, 1856, H − 1856) with t = 1856 = 1 + 1 + 1 + 2² + 43² = 2⁶·29 ≠ 1, q(T) = 1.0343 (Prop 112.3); and the family mirror-silence of Thm 109.2 ◂ is re-scoped to its exact endpoint r ≤ 3·10⁷, the breach at 92 236 821 being certified super-radical (Prop 113.2, ledger (aa)).

---

## §112. Theory: the attainment-depth hierarchy, the t-generalized sitting form, the coincidence-vs-rotation census ▸

**Setting.** As in Part XXII §108 ◂: census tuples **a** = (1, 1, 1, 1, p², q⁴, −r) (family) or (1, 1, 1, p², q⁴, s², −r) (off-family), PC+ND, height-dominant with H = r; R = rad(**a**); exceptional iff q₇ = log H/log R > 1. The full tower Λ⁷ = min λ over the PC-merge closure (Thm 95.4 ◂, telescoping Prop 96.1 ◂); vanishing triples T with g = gcd(T), ρ′ = g·rad(T′), grades SUB/BOUND/SUPER by ρ′ vs R. *Sitting*: max|T| = H (depth 0); *collapse depth d*: T first appears among the full triples d merge levels down (tel_track, Part XXII R4b ◂).

**Definition 112.1 (attainment depth). ▸** *For a tuple a with Λ⁷(a) < 1, the attainment depth dep(a) is the least d such that some triple T with λ(T) = Λ⁷(a) lies in the full-triple set of the level-d merge closure of a (d = 0: sitting; d ≥ 1: collapse). The theory bound is dep(a) ≤ n − 3.*

**Theorem 112.2 (the depth bound). ▸** *Every attainable vanishing triple on an n-entry tuple has depth ≤ n − 3.*

*Proof. A PC merge replaces two entries of a k-entry tuple by their sum: k → k − 1, and the full triples of a k-entry tuple are 3-partitions of its entries into three groups with vanishing signed sum. Starting from n entries, after d merges the closure tuple has n − d entries; a vanishing triple first appears as a 3-partition of some closure tuple, which has ≥ 3 entries — hence n − d ≥ 3, i.e. d ≤ n − 3. The recursion terminates exactly at the 3-entry level (merges_of on a 4-entry tuple delivers 3-tuples directly): the tower tree has n − 3 levels and no triple can hide deeper. ∎*

*Machine (R4b, n = 7).* The observed distribution is **dep = 0 on 9 tuples, dep = 1 on 3 tuples** (the merge-rescued rotations) — max depth 1 against the bound 4. The bound is tight in principle (a triple delivered only at full collapse, as 3 = 1 + 1 + 1 was at depth 1 on the Part XXII tuple), but no n = 7 instance needs depth ≥ 2.

**Proposition 112.3 (the t-generalized sitting form; the t = 1 form is census-accidental). ▸** *On the refreshed Ẽ₇ (§114), every non-DEEP sub-1 tuple attains its tower minimum at a SITTING mirror-form triple (−H, t, H − t) with t a positive group-sum of its entries; 8 of the 9 have t = 1 (the Part XXII form ◂), and the tuple*

  *a = (1, 1, 1, 4, 65⁴, 43², −3⁹·907) = (1, 1, 1, 4, 17 850 625, 1849, −17 852 481)*

*(off-family pattern B: p = 2, q = 65, s = 43; H = 17 852 481 = 3⁹·907; q₇ = 1.0097; Λ_d = Λ⁷ = 0.976181, non-DEEP) attains at the sitting mirror triple*

  *T = (−17 852 481, 1856, 17 850 625), t = 1856 = 1 + 1 + 1 + 2² + 43² = 2⁶·29,*

*a five-entry group sum ≠ 1, with g(T) = 1, ρ′(T) = rad(2⁶·29)·rad(5⁴·13⁴)·rad(3⁹·907) = (2·29)(5·13)(3·907) = 10 258 170 < R = 2·5·13·43·3·907 = 15 210 390 (SUB) and H > ρ′ — a genuine g = 1 sub-radical abc hit with q(T) = log 17 852 481/log 10 258 170 = 1.0343.*

*Proof (machine, R4b). tel_track returns (val, tr, depth) with |val − tower7| < 10⁻⁹ asserted on all 12 sub-1 tuples; the sitting test tr ∈ full_triples(a) and the mirror-form test {|T|} = {t, H − t, H} (the two smaller absolute values summing to H) are asserted for every non-DEEP tuple (9/9), and g = 1, H > ρ′ on all 12/12. The arithmetic of the displayed instance (65⁴ = 17 850 625, 17 852 481 = 3⁹·907, 1856 = 2⁶·29, the radicals and q(T)) is machine-verified. ∎*

*Consequence (ledger (aa)(i)).* The t = 1 clause of Thm 108.2(i) ◂ ("the mirror triple (−H, 1, H − 1)") was a census accident of the 8 tuples then visible, not a law: the correct sitting form is mirror-form with arbitrary positive group-sum t. The realization theorem (Λ⁷ < 1 ⟹ genuine g = 1 hit) is untouched — T here is such a hit — but any future scan that only tests t = 1 will miss sitting attainments of this shape.

**Proposition 112.4 (coincidence-vs-rotation census at r ≤ 2·10⁷). ▸** *Of the 169 off-family exceptionals at r ≤ 2·10⁷, 51 heights are carried by ≥ 2 ordered members (133 members). Classifying each height by its entry-value signature {p², q⁴, s²} as a multiset:*

*(i) 40 heights are ROTATIONS — one underlying exceptional re-slotted across the power roles (Prop 108.1 ◂), all representatives sharing q₇, R, r, PC, ND (e.g. r = 21 141: four members built from {8⁴, 7⁴/49², 11⁴/121²} = {4096, 2401, 14 641} in four role assignments; r = 322 373: three members from {4⁴, 5⁴, 567²});*

*(ii) 11 heights are ADDITIVE COINCIDENCES — two or more genuinely different decompositions of the same r with different entry values (the 512 001 = 3⁵·7²·43 pair {638², 5⁴, 323²} / {454², 19⁴, 419²} of Prop 109.1 ◂ remains the canonical instance; both of its members carry the mirror record hit q(T) = 1.4433).*

*(At r ≤ 10⁷: 38 heights, 101 members — Part XXII ◂.) Proof (machine, R1): signature equality is a set-of-sorted-tuples test on the exceptional list; 51/133/40/11 asserted. ∎*

---

## §113. The censuses at 2×, 10⁸, 10¹¹ ▸

**Proposition 113.1 (the off-family mirror census at r ≤ 2·10⁷). ▸** *On the off-family (1, 1, 1, p², q⁴, s², −r), s odd, at r ≤ 2·10⁷ — all 124 563 019 PC+ND ordered members (2 817 661 at r ≤ 10⁶ and 52 101 019 at r ≤ 10⁷ reproduced exactly, Part XXII ◂):*

| quantity | value |
|---|---|
| integer dichotomy (q₇ > 1 ⟺ rad-criterion) | **exact, 0 mismatches**; float cross-check on all exceptionals/hits + 1 284 153 sampled members: 0 mismatches |
| mirror hits (g = 1, q(T) > 1, ρ′ < r) | **669 on 660 members** — t = 1: 574, t = p²: 11, t = q⁴: 83, t = s²: 1 (at 10⁷: 412/10/69/1 exact ◂) |
| pattern A hits | **22 = A/1: 16, A/p²: 1, A/q⁴: 4, A/s²: 1** — the q⁴-slot of pattern A is NEWLY INHABITED (0 at 10⁷) |
| pattern-aware power-swap symmetry | **exact** (A: p² = 1 vs s² = 1; C: p² = 0 vs s² = 0) |
| grades | **SUB 664, BOUND 0, SUPER 5 on the same 4 members** as Part XXII |
| exceptionals (q₇ > 1) | **169 in 127 swap orbits** (130 in 98 at 10⁷, exact ◂); record **q₇ = 1.3004 unchanged** |
| new top mirror hits | **q(T) = 1.3607** (q⁴-type, t = 625 = 5⁴, ρ′ = 330, SUB) at both 3 + 26² + 5⁴ + 37² = 3 + 14² + 5⁴ + 43² = 2673 = 3⁵·11; **1.3235** (t = 1, ρ′ = 4026) at 3 + 142² + 7⁴ + 191² = 59 049 = 3¹⁰; **1.2837** (t = 625, ρ′ = 247 470) at 8 389 233; **1.2818** (q⁴-type, t = 707 281 = 29⁴, ρ′ = 444 570) at 3 + 3611² + 29⁴ + 1901² = 17 360 406 |
| coincidence census | 51 multi-member heights (133 members): 40 rotations + 11 additive coincidences (Prop 112.4) |

*The mirror record q(T) = 1.4433 (512 001) is unreached; the overall record q₇ = 1.3004 (3 601 989, Prop 108.1 ◂) is unreached.*

**Proposition 113.2 (family at r ≤ 10⁸ — the silence breaks, once, super-radically). ▸** *On the family (1, 1, 1, 1, p², q⁴, −r) at r ≤ 10⁸ — all 118 965 PC+ND members (47 632 at 3·10⁷, 20 653 at 10⁷, 3492 at 10⁶, all exact ◂):*

*(i) mirror hits: EXACTLY ONE — q(T) = 1.0094, q⁴-type (t = 98⁴), ρ′ = 77 790 090, SUPER-radical, at* 4 + 1² + 98⁴ = 92 236 821 = 3·83²·4463 *(R = 2·7·3·83·4463 = 15 558 018); at r ≤ 3·10⁷ the silence is intact (0 hits, Part XXII ◂);*

*(ii) the hit sits on a GAP tuple: the family exceptional (1, 1, 1, 1, 1, 92 236 816, −92 236 821) has Λ⁷ = 1.0972 > 1 and its tower minimum is attained AT this hit (Λ⁷ = Λ⁺(T_hit), Cor 106.2 ◂ pattern) — the transfer criterion (Thm 104.4 ◂: transfer ⟺ sub-radicality) is vindicated, not violated: a super-radical hit is precisely a hit the tower cannot certify, and here it is the tower's own minimum;*

*(iii) family exceptionals: 29 at 10⁸ (20 at 3·10⁷, exact ◂); family record q₇ = 1.1682 unchanged.*

*Proof (machine, R2). Count regressions, the g = 1 filter on all mirror triples, and the grade split (SUB 0, BOUND 0, SUPER 1) are asserted; the silence regression len(fam_hits at 3·10⁷) = 0 is asserted. ∎*

**Proposition 113.3 (k = 2 at r² ≤ 10¹¹). ▸** *On the k = 2 stratum (1, 1, 1, 1, p², q⁴, −r²), 4 + p² + q⁴ = r², pairwise coprime, at r² ≤ 10¹¹ — 256 PC+ND members (133 at 10¹⁰, exact ◂): 6 exceptionals, three new:*

| (p, q, r) | identity | q₇ |
|---|---|---|
| (2, 1, 3) | 4 + 2² + 1 = 3² | **1.2263** (record ◂) |
| (24482, 323, 107163) | 4 + 24482² + 323⁴ = 107163², 107163 = 3⁷·7² | **1.2238 — new k = 2 #2 record** |
| (14282, 13, 14283) | ◂ | 1.1691 |
| (181438, 343, 216243) | new | 1.0177 |
| (1922, 43, 2667) | ◂ | 1.0000 |
| (138338, 239, 149667) | new | 1.0074 |

*Proof (machine, R3). Membership, PC+ND, and the three Part XXII regressions are asserted; the #2 identity and q₇ = 1.2238 machine-verified. ∎*

---

## §114. The refreshed exceptional set Ẽ₇ = 204: audit, depth census, hidden hits, g-block hunt ▸

**Proposition 114.1 (the Ẽ₇ grade audit at the new horizons). ▸** *Let Ẽ₇ = {family exceptionals at r ≤ 10⁸ (29)} ∪ {k = 2 exceptionals at r² ≤ 10¹¹ (6)} ∪ {off-family exceptionals at r ≤ 2·10⁷ (169)}, |Ẽ₇| = 204. Every tuple is PC+ND (asserted), the tower telescopes 204/204 to < 10⁻⁹ (Prop 96.1 ◂), and the complete audit is:*

| quantity | value |
|---|---|
| DEEP (Λ_d > (q₇+1)/2) | **195** |
| Λ⁷ < 1 | **12** = 9 non-DEEP + 3 DEEP merge-rescued (Thm 108.2 ◂ form) |
| non-DEEP ⊆ {Λ⁷ < 1} | **9/9** (the proved direction, intact at every horizon) |
| hit-carrying tuples | **14** |
| ordered sitting hits | **90 = SUB 48 + BOUND 6 + SUPER 36** |
| BOUND locus | the k = 2 record tuple (ρ = R = 6, Prop 106.3 ◂ pattern) |
| SUPER locus | exactly the **5 gap tuples** (36 hits); SUPER on non-DEEP: **0** |
| deep window (Cor 104.5 ◂) | **36/36, 0 violations** |
| attainment at best mirror hit | **5/5 gap tuples** (Λ⁷ = Λ⁺(T_hit) exact) |
| non-A hits / A-certified non-mirror | **0 / 0** (Thm 104.1 ◂ vindicated at 2× the audit size) |
| best per-tuple hit quality | **q(T) = 1.2353** at (1, 1, 1, 4, 625, 5929, −6561), unchanged |

*The 5 gap tuples (hits with Λ⁷ ≥ 1): the four G1–G4 of Part XXII ◂, joined by*

| tuple | q₇ | Λ⁷ | best hit | ρ′ | q(T) | grade, mirror t |
|---|---|---|---|---|---|---|
| (1, 1, 1, 1, 1, 98⁴, −92 236 821) **G5** | 1.1075 | 1.0972 | (5, 92 236 816, −92 236 821) | 77 790 090 | 1.0094 | SUPER, t = 92 236 816 = 98⁴ |

*(G5 is the family tuple of Prop 113.2's unique hit; its mirror reading has t equal to the full q⁴ entry, the collapse value 5 = 1 + 4 being the group sum of the unit entries plus the p² slot.)*

**Proposition 114.2 (the depth-stratified collapse census). ▸** *Track every sub-1 tower branch of Ẽ₇ to its attaining triple with depth (Def 112.1, tel_track):*

*(i) attainment-depth distribution: **dep = 0 on 9 tuples (all non-DEEP), dep = 1 on 3 tuples (the merge-rescued rotations)** — max depth 1, well inside the bound n − 3 = 4 (Thm 112.2);*

*(ii) g-corrected test: g = 1 on all 12, H > ρ′ on all 12 — every sub-1 branch is realized by a genuine sub-radical g = 1 abc hit (the repaired tower form of Thm 108.2 ◂, now 12/12);*

*(iii) hidden-hit census: over the full triples of all one-level PC merges of all 204 tuples, the g = 1, q(T) > 1, max ≥ H triples NOT already sitting number **36, carried by exactly 3 of the 204 tuples — the three merge-rescued DEEP rotations, all delivering the same collapse hit (3, 1195058, −1195061), q(T) = 1.0173** (Lemma 108.2 ◂): the collapse mechanism has no additional instances at the new horizons.*

*Proof (machine, R4b). |tel_track − tower7| < 10⁻⁹, sitting/mirror-form classification (non-DEEP: sitting + mirror form; DEEP: not sitting), g, ρ′, H > ρ′, the depth histogram {0: 9, 1: 3}, and the hidden census (36, 3) — all asserted. ∎*

**Proposition 114.3 (the g-block hunt). ▸** *Over the depth ≤ 1 closure (full triples + full triples of one-level PC merges) of all 204 tuples of Ẽ₇, the sub-radical triples λ(T) = log ρ′/log R < 1 number 22, and every one has g = 1: **the g-block locus of Thm 108.0(iii) ◂ — sub-1 branches with g ≥ 2, where the transfer λ < 1 can fail to certify a hit — is UNINHABITED at n = 7 scale**, now across a doubled horizon and a doubled closure.*

*Proof (machine, R4b). Each closure triple is tested for λ < 1 and classified by g = igcd of its entries; counts (g = 1: 22, g ≥ 2: 0) asserted; no genuine-hit/blocked split needed since the g ≥ 2 class is empty. ∎*

---

## §115. Records, regressions, ledger (aa), work program ▸

**Records (R5).** Ẽ₇ quality range q₇ ∈ [1.0000, **1.3004**]; overall record **1.3004** (off-family, unreached at 2·10⁷), family **1.1682** (unreached at 10⁸), k = 2 **1.2263** with new #2 **1.2238**. **Mirror records:** off-family **q(T) = 1.4433** (512 001, unreached); family **q(T) = 1.0094** — the first family mirror hit ever recorded (super-radical, on G5); best super-radical mirror hit overall still **1.0804** (G1) < sub-radical record **1.2353**. Best per-tuple hit quality on Ẽ₇: **1.2353**.

**Regressions (R5), all exact.** Part XXI/XXII mirror record 1.2353 at 6561; Part XXII mirror record 1.4433 at both 512 001 members; off-family counts 2 817 661 / 52 101 019 and hit counts 412/10/69/1 with the full 8-entry pattern table; grades 492 hits on 483 members (SUB 487, BOUND 0, SUPER 5) and record 1.3004 at r ≤ 10⁷; orbit regression (8, 19773, (7, 125)) multiplicity 2; family counts 3492 / 20 653 / 47 632, silence at 3·10⁷, records 1.0979 / 1.1682; k = 2 counts 133 and identities (2, 1, 3), (14282, 13, 14283), (1922, 43, 2667); n = 5 orphan towers Λ⁵(67³) = 1.2429, Λ⁵(859³) = 1.3364; n = 6: q₆ = 1.3339 / Λ⁶ = 1.4183 at the 5⁹ tuple and k = 1 record q₆ = 1.4305.

**Ledger entry (aa). ▸** *Two scope repairs at the new horizons, both machine-witnessed:*

*(i) (sitting form) The t = 1 clause of Thm 108.2(i) ◂ is census-accidental: the non-DEEP sub-1 tuple (1, 1, 1, 4, 65⁴, 43², −3⁹·907) attains its tower minimum at the sitting mirror triple (−H, 1856, H − 1856), t = 1856 = 2⁶·29 ≠ 1, q(T) = 1.0343 (Prop 112.3). Repaired statement: every non-DEEP sub-1 tuple attains at a sitting MIRROR-FORM triple (−H, t, H − t) with t a positive group-sum of entries (9/9 on the refreshed Ẽ₇); the realization theorem (Λ⁷ < 1 ⟹ genuine g = 1 hit) is unaffected.*

*(ii) (family silence) The family mirror-silence of Thm 109.2 ◂ has the exact endpoint r ≤ 3·10⁷: at r ≤ 10⁸ there is exactly one family mirror hit, q(T) = 1.0094, and it is SUPER-radical on a gap tuple whose tower minimum it attains (Prop 113.2) — the transfer criterion predicts precisely this shape, so the breach confirms rather than wounds the theory; the family silence phenomenon is re-scoped from "silence" to "silence below the first super-radical gap-tuple breach at 92 236 821".*

*No entry for the depth census or g-block hunt: both CONFIRM the existing repaired statements (Thm 112.2 bound, Thm 108.0(iii) locus) without rescoping them.*

**Machine verification.** `verifiers/verify_part23.py` (~5.7 min): SB2 = 2·10⁷ sieve + radtab DP; self-tests (rad_s vs rad_big on (10⁸, 10⁹), rad_s vs small-sieve rad); R1 off-family r ≤ 2·10⁷ (integer dichotomy exact, 1 284 153-point float cross-check, coincidence census); R2 family r ≤ 10⁸ (rad_big fallback above the sieve); R3 k = 2 r² ≤ 10¹¹; R4 refreshed Ẽ₇ = 204 audit (telescoping, DEEP, grades, A-type certification, deep window, gap attainment); R4b depth-stratified census (tel_track with depth, sitting/collapse asserts, hidden-hit census, g-block hunt); R5 records and full regression battery. All sections assert-pinned; exit 0.

**Work program.** WP-28 **closed**. Opened — **WP-29 (the next horizon + depth-2 census):** off-family to r ≤ 5·10⁷ (can 1.3004 or 1.4433 be beaten; does pattern A reach the B-scale?), family to r ≤ 3·10⁸ (do further gap-tuple breaches follow the super-radical pattern?), k = 2 to r² ≤ 10¹², the **depth-2 hidden census** (does any sub-1 branch, or any hidden hit, first appear two merge levels down — the bound of Thm 112.2 says ≤ 4, the census says ≤ 1 so far), and the g-block hunt extended to the depth-2 closure. Standing queue: WP-26 (Lean 4 formalization of the level-free dichotomy), WP-18, WP-17, WP-10, WP-14, WP-12.
