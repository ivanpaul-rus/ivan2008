# ivan2008

## Optimized matrix multiplication

`strassen.py` multiplies square matrices along three axes at once:

- **Asymptotic**: Strassen's algorithm, O(n^log2(7)) ~= O(n^2.807) instead of
  naive O(n^3), toward the theoretical lower bound of Omega(n^2).
- **Optimized base case**: recursion bottoms out in BLAS, with the base-case
  size auto-tuned per matrix size (candidates 32/64/128/256/512).
- **Constant factors**: one preallocated workspace reused at every recursion
  level, in-place `out=` quadrant operations, and C-contiguous inputs.

Requires NumPy.

```python
from strassen import matmul, strassen_multiply

C = matmul(A, B)                            # auto: benchmarks & caches the fastest option per size
C = matmul(A, B, strategy="blas")           # always BLAS
C = matmul(A, B, strategy="strassen")       # always Strassen, auto-tuned base case
C = strassen_multiply(A, B, base_case=64)   # explicit Strassen
```

```bash
pip install numpy
python3 -m unittest test_strassen -v   # 17 correctness tests, incl. 1024x1024
python3 strassen.py                    # benchmark + operation counts at 1024x1024
```

Measured at 1024x1024: BLAS ~0.006s, Strassen (base 64) ~0.09s. Strassen's
benefit is asymptotic — 282M scalar multiplications vs naive 1.07B at n=1024
with a 1x1 base case — not constant-factor; with BLAS base cases the hybrid
auto-dispatch normally picks BLAS at practical sizes and Strassen at very
large ones.
