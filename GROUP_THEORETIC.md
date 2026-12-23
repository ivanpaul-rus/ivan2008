# Group-theoretic matrix multiplication: TPP and current status

Status: December 2026. Companion code: `tpp.py` (a working, brute-force
verified implementation of the CKSU Section 2 construction) and `usp.py`
(strong USPs and the omega < 2.48 construction), with tests in
`test_tpp.py` and `test_usp.py`.

## The triple product property

Following Cohn, Kleinberg, Szegedy, and Umans (FOCS 2005,
arXiv:math.GR/0511460), for a subset S of a group G let Q(S) = { s1 s2^-1 :
s1, s2 in S } be its right quotient set.

**Definition (TPP, Def. 1.3).** G *realizes* <n1, n2, n3> if there are
subsets S1, S2, S3 of G with |Si| = ni such that for all qi in Q(Si),

    q1 q2 q3 = 1   implies   q1 = q2 = q3 = 1.

This condition on S1, S2, S3 is the *triple product property*.

**Theorem 1.6 (Cohn–Umans).** If G realizes <n, m, p>, then multiplying
n×m by m×p matrices over any algebra R requires at most as many ring
operations as multiplying two elements of the group algebra R[G]. The
read-off: with alpha = sum A_{s,t} s^-1 t and beta = sum B_{t,u} t^-1 u,
the coefficient of s^-1 u in alpha*beta is exactly (A B)_{s,u}; the TPP
guarantees no other terms collide there.

**Exponent bounds (Thm. 1.8, Cor. 1.9).** If G realizes <n,m,p> and has
character degrees {d_i}, then (nmp)^(omega/3) <= sum_i d_i^omega. With
largest degree d this gives (nmp)^(omega/3) <= d^(omega-2) |G|. Since
multiplying in R[G] is done via the Fourier transform (matrix
multiplications of sizes d_i), this yields recursive algorithms whose
exponent depends on the group's representation theory.

## What CKSU proved (2005)

- **omega < 2.9088** (Section 2): G = (Cyc_n^3)^2 x Cyc_2, with Cyc_2
  switching the two factors. The subsets S_i = { (a,b) z^j : a in H_i\{0},
  b in H_{i+1}, j in {0,1} } satisfy the TPP, giving |S_i| = 2n(n-1) and
  |G| = 2 n^6. All character degrees are at most 2 (H^2 is abelian of
  index 2), so sum d_i^3 <= 2|G| = 4 n^6, while |S1||S2||S3| =
  8 n^3 (n-1)^3 > 4 n^6 for n >= 5. The best bound is at n = 17.
- **omega < 2.48** via *strong USPs* (uniquely solvable puzzles) in
  wreath products; **omega < 2.41** via USPs; a 24-symbol chart recovers
  the Coppersmith–Winograd omega < 2.376 analogue.
- These exponents match Strassen (1987) and Coppersmith–Winograd bounds,
  but the translation is not systematic.
- The **simultaneous TPP** (Def. 5.1) organizes several independent matrix
  multiplications into one group algebra multiplication; the wreath
  product construction (Thm. 7.1) shows it adds no generality over the
  ordinary TPP.

## Conjectures and barriers

- Two conjectures in CKSU (a combinatorial one and an algebraic one),
  either of which would imply **omega = 2**. USP capacity equals the
  Sperner capacity of a directed hypergraph.
- **Barriers:** Blasiak, Cohn, Church, Grochow, Naslund, Sawin, and Umans
  used cap-set / slice-rank methods to rule out omega = 2 for abelian
  groups in this framework; Alon, Shpilka, and Umans showed some
  group-theoretic conjectures are incompatible with the sunflower
  conjecture.
- Even if omega = 2 were proved this way, the wreath product approach is
  considered unlikely to apply to large practical matrix problems.

## A verified small instance (tpp.py)

The Section 2 construction is small enough to instantiate directly:

- n = 2: |G| = 128 elements, realizes <4, 4, 4>
- n = 3: |G| = 1458 elements, realizes <12, 12, 12>

`tpp.py` builds the multiplication and inverse tables, **brute-force
verifies the TPP** for both groups (and detects violations for invalid
triples), and **multiplies matrices through the group algebra** exactly as
in Theorem 1.6 — results match NumPy to floating-point precision (and
exactly for integer matrices). `cksu_exponent_bound` reproduces the
paper's **omega < 2.9088 at n = 17**, with the minimum over n = 5..59 at
n = 17.

At these small sizes the group algebra multiplication is more expensive
than naive matrix multiplication (128^2 vs 4^3 scalar operations for
n = 2); the speedup is only asymptotic, exactly as with Strassen.

## Strong USPs and the omega < 2.48 construction (usp.py)

Section 3 of CKSU introduces **USPs** (uniquely solvable puzzles) and
**strong USPs**: U ⊆ {1,2,3}^k such that for all permutations
pi1, pi2, pi3 of U, either they are all equal or there exist u and a
coordinate i where **exactly two** of (pi1(u))_i = 1, (pi2(u))_i = 2,
(pi3(u))_i = 3 hold. The paper's explicit example is a strong USP of
size 8 and width 6 (reproduced in `usp.py` as `GRID_EXAMPLE`).

**Proposition 3.1** gives strong USPs of size 2^k and width 2k;
**Proposition 3.8** (the triangle construction) gives size
2^(k-1)(2^k+1) and width 3k, implying strong USP capacity >= 2^(2/3).
The USP capacity is exactly 3/2^(2/3) (Coppersmith–Winograd); Conjecture
3.4 asserts the same for strong USPs and would imply omega = 2.

**Corollary 3.6** converts a strong USP of size |U| and width k into

    omega <= 3 log m / log(m-1) - 3 log(|U|!) / (|U| k log(m-1)),

and asymptotically omega <= 3 (log m - log C) / log(m-1) for capacity C.
`usp.py` reproduces all three landmark numbers:

- Proposition 3.1 with m = 9 gives **omega < 2.67** (limit as k grows)
- capacity C = 2^(2/3) gives **omega < 2.48**, minimized at m = 6
  (bound 2.4786)
- Conjecture 3.4 with C = 3/2^(2/3) and m = 3 gives exactly **omega = 2**

**Verification** (`usp.py`, `test_usp.py`):

- Strong USP / USP checkers by brute force over permutation triples for
  small U (Proposition 3.1 with k = 1, 2; Proposition 3.8 with k = 1)
- **Lemma 3.7 route** for larger examples: for USPs with two symbols per
  coordinate, the USP property is equivalent to the TPP for three
  subgroups H1, H2, H3 of Sym(U). `usp.py` computes these subgroups and
  checks their TPP with a set-based algorithm, verifying the grid
  example and Proposition 3.1 for k = 1, 2, 3 and Proposition 3.8 for
  k = 1, 2 without enumerating |U|!^3 permutation triples
- **Theorem 6.2**: a local strong USP yields simultaneous-TPP subsets in
  Cyc_l^k. `usp.py` builds these subsets (via the Proposition 6.3
  conversion of Proposition 3.1 with k = 1) and **brute-force verifies
  the simultaneous TPP** by Minkowski sums, plus the Theorem 5.5
  exponent inequality. A strong USP that is not a local strong USP is
  used as a negative control.
- **Direct Section 3.2 group construction (Proposition 3.5)**: `usp.py`
  also instantiates G = H ⋊ Sym(U) with H = functions U×[k] → Cyc_m for
  the smallest strong USP (Proposition 3.1 with k = 1): |G| = 2·m^4 (162
  elements for m = 3, 512 for m = 4). It **brute-force verifies the TPP
  for S1, S2, S3 directly in G** and **multiplies matrices through R[G]**,
  matching NumPy exactly (including integer matrices). The direct
  Corollary 1.9 bound with largest character degree ≤ [G:H] = |U|!
  **agrees with Corollary 3.6 to 9 decimal places** for m = 3, 4, 5.

As with the other constructions, the 2.48 bound is asymptotic: the
groups involved are enormous, and this is not a practical algorithm.

## Sources

- [Cohn, Kleinberg, Szegedy, Umans — Group-theoretic Algorithms for Matrix Multiplication (arXiv:math.GR/0511460)](https://arxiv.org/abs/math.GR/0511460) — TPP definition, constructions, USPs, simultaneous TPP, wreath products.
- [Cohn & Umans — A Group-theoretic Approach to Fast Matrix Multiplication (FOCS 2003, arXiv:math.GR/0307321)](https://arxiv.org/abs/math.GR/0307321) — the original framework.
- [Blasiak et al. — On cap sets and the group-theoretic approach to matrix multiplication](http://math.stanford.edu/~church/BCCGU-On-cap-sets-and-the-group-theoretic-approach-to-matrix-multiplication.pdf) — barrier results.
- [Computational complexity of matrix multiplication (Wikipedia)](https://en.wikipedia.org/wiki/Computational_complexity_of_matrix_multiplication) — group-theoretic section and current status.
