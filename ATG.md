# Arithmetic tensor geometry: status and implemented computations

Status: December 2026. This note records what arithmetic tensor geometry
(ATG) is, its verification status, and the spectral computations
implemented in `spectral.py` and `geometric_cost.py`.

## What ATG is

ATG is a framework published in OpenAI preprints of November-December 2026
(together with the companion "Euclidean tensor geometry"). It bounds the
"geometric cost" of tensors using Strassen's asymptotic spectrum: tensor
factors are placed at points of a low-dimensional Euclidean space, and a
shared d-valued index across a planar point set S costs

    W(S) * log2(d),

where W(S) is half the perimeter of the convex hull of S (in two
dimensions the normalized mean width equals half the perimeter).

The preprints claim solutions to many open problems, most relevant here:
**the matrix multiplication exponent equals 9/4 = 2.25 over every field**,
which would rule out omega = 2. Like the other claims in that release
(abc, Beal, Schanuel, extended Riemann hypothesis, and others), these are
**unverified**: the manuscripts are raw preprints on GitHub, not
peer-reviewed, and independent Lean checks do not establish that the
formal statements match the claims.

## Relationship to established mathematics

ATG builds on Strassen's asymptotic spectrum of tensors (1980s), an
established theory: spectral points are monotone homomorphisms on the
semiring of tensors, additive under direct sum and multiplicative under
Kronecker product, and bounded by asymptotic rank. Strassen's support
functionals (1991) give explicit spectral points for oblique tensors;
the quantum functionals of Christandl-Vrana-Zuiddam (2021) are universal
spectral points over C, and Sakabe-Dogan-Walter (2026) proved they
coincide with Strassen's support functionals on oblique tensors.

## Implemented and verified (`spectral.py`, `geometric_cost.py`)

- **Convex-hull geometric cost** (`geometric_cost.py`): monotone-chain
  convex hull, half perimeter (the 2D normalized mean width), and the
  ATG shared-index cost W(S) * log2(d). Verified against the ATG examples:
  one bit shared by two points costs their distance; one bit shared by a
  unit equilateral triangle costs 3/2.
- **Support functionals** (`spectral.py`): for a support that is an
  antichain in the given basis (the oblique case),

      zeta^theta(T) = 2 ** (max over distributions p on the support of
                            sum_j theta_j H(p_j)),

  with H the base-2 Shannon entropy and p_j the marginals on each factor.
  The objective is concave, so the maximum is a convex optimization
  (solved with SLSQP from several starts). Verified against literature
  values:
  - the tight W tensor at uniform weights gives exactly 3 * 2^(-2/3)
  - the W tensor at boundary weights gives 2, its asymptotic rank
  - no weight exceeds the asymptotic rank of W
  - multiplicativity under Kronecker product: zeta(W (x) W) = zeta(W)^2

## Scope limitations

- A tensor is oblique when its support is an antichain in SOME basis;
  the support-functional formula above requires an antichain in the
  given basis. General oblique tensors (including diagonal/unit tensors
  in the standard basis) need a search over bases, which is not
  implemented. Direct sums likewise leave the antichain in the given
  basis, so additivity is not computed here.
- ATG's own claims (including omega = 2.25) are unverified; nothing in
  this repository relies on them. The implemented computations are the
  established spectral-point and convex-geometry cores, checked against
  published values.

## Sources

- [Arithmetic tensor geometry (Wikipedia)](https://en.wikipedia.org/wiki/Arithmetic_tensor_geometry) — framework description, claims, and reception.
- [Asymptotic spectrum of tensors (Wikipedia)](https://en.wikipedia.org/wiki/Asymptotic_spectrum_of_tensors) — oblique tensors, support and quantum functionals, W-tensor values.
- [Christandl, Vrana, Zuiddam — Universal points in the asymptotic spectrum of tensors (arXiv:1709.07851)](https://arxiv.org/abs/1709.07851) — oblique = antichain in some basis; quantum functionals.
- [Wigderson & Zuiddam — Asymptotic spectra: theory, applications and extensions](https://www.math.ias.edu/~avi/PUBLICATIONS/WigdersonZu_Final_Draft_Oct2023.pdf) — asymptotic spectrum theory.
