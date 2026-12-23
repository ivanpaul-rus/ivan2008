# ivan2008

## Strassen matrix multiplication

`strassen.py` multiplies square matrices with Strassen's algorithm,
reducing the asymptotic cost from naive O(n^3) to O(n^log2(7)) ~= O(n^2.807),
toward the theoretical lower bound of Omega(n^2). Non-power-of-two sizes are
zero-padded internally. Requires NumPy.

```bash
pip install numpy
python3 -m unittest test_strassen -v   # correctness vs BLAS, incl. 1024x1024
python3 strassen.py                    # 1024x1024 benchmark + operation counts
```

Note: for a single 1024x1024 multiplication an optimized BLAS kernel is
usually faster in wall-clock time; Strassen's benefit is asymptotic and
shows in multiplication counts and scaling, not in one small benchmark.
