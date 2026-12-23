# ivan2008

## Optimized matrix multiplication

`strassen.py` combines several optimization axes, and `matmul()` benchmarks
all of them once per (size, dtype), caches the fastest, and dispatches to it:

- **Asymptotic**: Strassen's algorithm, O(n^log2(7)) ~= O(n^2.807) instead of
  naive O(n^3), toward the theoretical lower bound of Omega(n^2).
- **Optimized base case**: recursion bottoms out in a cache-blocked GEMM with
  the base-case size auto-tuned per matrix size (candidates 32-512).
- **Constant factors**: one preallocated workspace reused at every recursion
  level, in-place quadrant operations, C-contiguous inputs.
- **Native kernels** (`fastmatmul.c`, built with `make`): a cache-blocked
  OpenMP GEMM with a register-blocked AVX-512 microkernel (runtime-dispatched,
  generic fallback for other CPUs) and a full C Strassen, called through
  `native.py`.
- **Precision**: `dtype=np.float32` roughly doubles BLAS throughput versus
  float64 at the cost of precision.

Requires NumPy. Native kernels require a C compiler with OpenMP and float64.

```bash
pip install numpy
make                                    # optional: builds libfastmatmul.so
python3 -m unittest discover -v         # 32 tests (native tests skip without `make`)
python3 strassen.py                     # benchmark of every option at 1024x1024
python3 exponent_model.py               # operation counts and crossover estimates
```

```python
from strassen import matmul, strassen_multiply

C = matmul(A, B)                            # auto: measures & caches the fastest option per size
C = matmul(A, B, strategy="blas")           # NumPy BLAS
C = matmul(A, B, strategy="strassen")       # NumPy Strassen, auto-tuned base case
C = matmul(A, B, strategy="native")         # native C blocked GEMM (float64)
C = matmul(A, B, strategy="native_strassen")# native C Strassen (float64)
C = matmul(A, B, dtype=np.float32)          # float32 compute (~2x BLAS throughput)
C = strassen_multiply(A, B, base_case=64)   # explicit NumPy Strassen
```

Measured at 1024x1024: BLAS float32 ~0.003s, BLAS float64 ~0.006s, NumPy
Strassen (best base case) ~0.012s, native GEMM ~0.02s, native Strassen
~0.017s. The native kernels use a register-blocked AVX-512 microkernel with
runtime dispatch; they come close to OpenBLAS at some sizes but do not
consistently beat it, so the auto-tuner keeps measuring per environment
rather than assuming a winner. Strassen's benefit is asymptotic — 282M
scalar multiplications vs naive 1.07B at n=1024 with a 1x1 base case — not
constant-factor at practical sizes.

## Research

- [Lower-exponent matrix multiplication: a survey](LOW_EXPONENT.md) — the
  landscape below Strassen's O(n^2.807) (Coppersmith–Winograd / laser
  method, current bound ω < 2.371177), why these galactic algorithms are
  impractical, and an operation-count model (`exponent_model.py`).
