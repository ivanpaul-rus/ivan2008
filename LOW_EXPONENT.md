# Lower-exponent matrix multiplication: a survey

Status: December 2026. This note maps algorithms that beat Strassen's
O(n^2.807), why none of them is usable in practice today, and what the
operation-count gap to the theoretical lower bound actually looks like.
Companion code: `exponent_model.py` (operation counts and crossover
estimates).

## The exponent and the current state

The matrix multiplication exponent ω is the smallest number such that two
n×n matrices can be multiplied with n^ω + o(1) field operations.

- **Lower bound:** ω ≥ 2. Any algorithm must read the 2·n² inputs and write
  the n² outputs, so Ω(n²) operations are unavoidable. A stronger bound,
  Ω(n² log n), is known for bounded-coefficient arithmetic circuits over
  the real or complex numbers (Ran Raz).
- **Best peer-reviewed upper bound (November 2026):** ω < 2.371177, by
  Dupont, Eisenberger, Kozlovskii, Mehrabian, Ruiz, See, Zhou, Alman,
  Williams, and Balog (2026).
- **Unverified claim:** in a 2026 manuscript release, OpenAI claimed a
  Lean-formalized proof that ω = 9/4 = 2.25 over all fields. As of November
  2026 this had not been reviewed by leading mathematicians; it is not an
  established result.

Whether ω = 2 (essentially quadratic multiplication) remains a major open
problem.

## Timeline of upper bounds

| Year | Exponent ω | Authors |
| --- | --- | --- |
| 1969 | 2.8074 | Strassen |
| 1978 | 2.796 | Pan |
| 1979 | 2.780 | Bini, Capovani, Romani, Lotti |
| 1981 | 2.522 | Schönhage |
| 1981 | 2.517 | Romani |
| 1981 | 2.496 | Coppersmith, Winograd |
| 1986 | 2.479 | Strassen |
| 1990 | 2.3755 | Coppersmith, Winograd |
| 2010 | 2.3737 | Stothers |
| 2012 | 2.3729 | Williams |
| 2014 | 2.3728639 | Le Gall |
| 2020 | 2.3728596 | Alman, Williams |
| 2022 | 2.371866 | Duan, Wu, Zhou |
| 2024 | 2.371552 | Williams, Xu, Xu, Zhou |
| 2024 | 2.371339 | Alman, Duan, Williams, Xu, Xu, Zhou |
| 2026 | 2.371177 | Dupont et al. |

## How the sub-Strassen methods work

All recent algorithms use the **laser method**, a generalization of the
Coppersmith–Winograd algorithm (1990). Like Strassen, the idea is to
multiply two k×k matrices with fewer than k³ multiplications and recurse.
The laser method works with tensor rank / border rank of structured tensors
(the Coppersmith–Winograd tensor) and "hashing" to extract many disjoint
independent multiplications.

Known limitations of the approach:

- Ambainis, Filmus, and Le Gall proved the laser method cannot show
  ω < 2.3725 by analyzing higher tensor powers of the Coppersmith–Winograd
  identity, and cannot show ω < 2.3078 for a wide class of variants.
- Duan, Wu, and Zhou (2022) broke the first barrier (ω < 2.37188) by
  identifying and compensating a source of optimization loss called
  "combination loss", using an asymmetric version of hashing.

A parallel research program recasts these algorithms group-theoretically
(Cohn, Kleinberg, Szegedy, Umans; triple product property). Several
conjectures that would imply ω = 2 have been disproven using slice-rank
methods, and Alon, Shpilka, and Umans showed some are incompatible with the
sunflower conjecture.

## Why none of this is usable in practice

Algorithms below Strassen are **galactic algorithms**: the constant hidden
by the big-O is so large that they only win for matrices far larger than
any present-day computer can hold. Only Strassen (2.8074) and Pan (2.796)
have constant factors that make them feasible. This is why practical
libraries still use conventional blocked BLAS kernels, and why the
Strassen implementation in `strassen.py` (PR #3) bottoms out in BLAS rather
than recursing to scalars.

The operation-count model in `exponent_model.py` makes the gap concrete.
Even ignoring constants entirely, at n = 2^40 (~10¹², a matrix of ~8 PB in
float64) a hypothetical n^2.371177 algorithm needs about 10^28.6 operations
versus 10^33.6 for schoolbook — an improvement, but still an astronomically
large computation. At n = 1024 the exponents are irrelevant: all methods
are dominated by constant factors and memory bandwidth.

## Relation to the 1024×1024 task

For the original goal (multiplying two 1024×1024 matrices while approaching
the Ω(n²) lower bound):

- The lower bound is about operation count, not wall-clock time.
- Strassen reduces multiplications from n³ ≈ 1.07·10⁹ to 7^10 ≈ 2.82·10⁸
  (with a 1×1 base case), the largest *practical* exponent reduction.
- Lower-exponent methods cannot be implemented or beneficial at this size;
  their constants and memory footprints are orders of magnitude too large.
- In wall-clock terms at 1024, optimized BLAS remains fastest; see
  `strassen.py`'s benchmark and the hybrid auto-tuner.

## Sources

- [Computational complexity of matrix multiplication (Wikipedia)](https://en.wikipedia.org/wiki/Computational_complexity_of_matrix_multiplication)
  — timeline, current bounds, laser-method barriers, lower bounds.
- [Matrix multiplication algorithm (Wikipedia)](https://en.wikipedia.org/wiki/Matrix_multiplication_algorithm)
  — galactic-algorithm discussion and the unverified ω = 2.25 claim.
- [Strassen algorithm (Wikipedia)](https://en.wikipedia.org/wiki/Strassen_algorithm)
  — practical versus asymptotic trade-offs.
- [Computational Complexity of Matrix Multiplication (Cornell CS6810 notes)](https://courses.cs.cornell.edu/cs6810/2023fa/Matrix.pdf)
  — historical table and laser-method overview.
- [OpenAI's matrix multiplication breakthrough (Scientific American)](https://www.scientificamerican.com/article/openais-new-math-breakthrough-might-yield-better-ai-someday/)
  — coverage of the 2026 claims.
