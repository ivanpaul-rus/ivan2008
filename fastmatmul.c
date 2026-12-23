/* Native matrix multiplication kernels (float64, row-major).
 *
 * Provides two options combined in one library:
 *   - gemm_mul:      cache-blocked conventional O(n^3) multiplication with
 *                    OpenMP-parallel rows and vectorizable inner loops.
 *   - strassen_mul:  Strassen O(n^log2(7)) recursion with one preallocated
 *                    workspace carved into per-level temporaries, in-place
 *                    quadrant additions, and the blocked GEMM as base case.
 *
 * Build with: make   (produces libfastmatmul.so)
 */

#include <stdlib.h>
#include <string.h>

#ifndef IB
#define IB 32
#endif
#ifndef JB
#define JB 128
#endif
#ifndef KB
#define KB 128
#endif
#define PARALLEL_ADD_THRESHOLD 65536

/* C = A * B, all matrices n x n with the given leading dimensions.
 * C is fully overwritten. Three-level blocking keeps the C block in cache
 * across k-steps and reuses each B panel across all rows of an row block,
 * so main memory sees only O(n^3 / IB) traffic. Row blocks are independent
 * and parallelize cleanly; the innermost j loop is contiguous and
 * vectorizes with FMA thanks to the restrict qualifiers. */
static void gemm_blocked(int n, const double *__restrict__ A, int lda,
                         const double *__restrict__ B, int ldb,
                         double *__restrict__ C, int ldc)
{
    #pragma omp parallel for schedule(dynamic, 1) if (n >= 256)
    for (int ii = 0; ii < n; ii += IB) {
        const int iend = ii + IB < n ? ii + IB : n;
        for (int jj = 0; jj < n; jj += JB) {
            const int jend = jj + JB < n ? jj + JB : n;
            for (int i = ii; i < iend; i++) {
                double *Ci = C + (size_t)i * ldc;
                for (int j = jj; j < jend; j++)
                    Ci[j] = 0.0;
            }
            for (int kk = 0; kk < n; kk += KB) {
                const int kend = kk + KB < n ? kk + KB : n;
                for (int i = ii; i < iend; i++) {
                    const double *Ai = A + (size_t)i * lda;
                    double *Ci = C + (size_t)i * ldc;
                    for (int k = kk; k < kend; k++) {
                        const double a = Ai[k];
                        const double *Bk = B + (size_t)k * ldb;
                        for (int j = jj; j < jend; j++)
                            Ci[j] += a * Bk[j];
                    }
                }
            }
        }
    }
}

/* C = A + sign * B */
static void mat_combine(int n, const double *__restrict__ A, int lda,
                        const double *__restrict__ B, int ldb,
                        double *__restrict__ C, int ldc, int sign)
{
    #pragma omp parallel for schedule(static) if ((size_t)n * n >= PARALLEL_ADD_THRESHOLD)
    for (int i = 0; i < n; i++) {
        const double *Ai = A + (size_t)i * lda;
        const double *Bi = B + (size_t)i * ldb;
        double *Ci = C + (size_t)i * ldc;
        for (int j = 0; j < n; j++)
            Ci[j] = Ai[j] + sign * Bi[j];
    }
}

/* C += sign * A */
static void mat_accumulate(int n, const double *__restrict__ A, int lda,
                           double *__restrict__ C, int ldc, int sign)
{
    #pragma omp parallel for schedule(static) if ((size_t)n * n >= PARALLEL_ADD_THRESHOLD)
    for (int i = 0; i < n; i++) {
        const double *Ai = A + (size_t)i * lda;
        double *Ci = C + (size_t)i * ldc;
        for (int j = 0; j < n; j++)
            Ci[j] += sign * Ai[j];
    }
}

/* C = A */
static void mat_copy(int n, const double *__restrict__ A, int lda,
                     double *__restrict__ C, int ldc)
{
    if (lda == n && ldc == n) {
        memcpy(C, A, (size_t)n * n * sizeof(double));
        return;
    }
    for (int i = 0; i < n; i++)
        memcpy(C + (size_t)i * ldc, A + (size_t)i * lda, (size_t)n * sizeof(double));
}

/* Workspace: 7 product blocks + 2 temporaries per recursion level. */
size_t strassen_workspace_size(int n, int base_case)
{
    size_t total = 0;
    while (n > base_case) {
        const int k = n / 2;
        total += 9 * (size_t)k * k;
        n = k;
    }
    return total;
}

/* off is passed by value: sibling calls reuse the same workspace region,
 * exactly like the sequential Python implementation. */
static void strassen_rec(int n, const double *A, int lda, const double *B, int ldb,
                         double *C, int ldc, int base_case, double *ws, size_t off)
{
    if (n <= base_case) {
        gemm_blocked(n, A, lda, B, ldb, C, ldc);
        return;
    }

    const int k = n / 2;
    double *m1 = ws + off;
    double *m2 = m1 + (size_t)k * k;
    double *m3 = m2 + (size_t)k * k;
    double *m4 = m3 + (size_t)k * k;
    double *m5 = m4 + (size_t)k * k;
    double *m6 = m5 + (size_t)k * k;
    double *m7 = m6 + (size_t)k * k;
    double *t1 = m7 + (size_t)k * k;
    double *t2 = t1 + (size_t)k * k;
    const size_t child_off = off + 9 * (size_t)k * k;

    const double *a11 = A;
    const double *a12 = A + k;
    const double *a21 = A + (size_t)k * lda;
    const double *a22 = a21 + k;
    const double *b11 = B;
    const double *b12 = B + k;
    const double *b21 = B + (size_t)k * ldb;
    const double *b22 = b21 + k;
    double *c11 = C;
    double *c12 = C + k;
    double *c21 = C + (size_t)k * ldc;
    double *c22 = c21 + k;

    mat_combine(k, a11, lda, a22, lda, t1, k, +1);
    mat_combine(k, b11, ldb, b22, ldb, t2, k, +1);
    strassen_rec(k, t1, k, t2, k, m1, k, base_case, ws, child_off);

    mat_combine(k, a21, lda, a22, lda, t1, k, +1);
    strassen_rec(k, t1, k, b11, ldb, m2, k, base_case, ws, child_off);

    mat_combine(k, b12, ldb, b22, ldb, t1, k, -1);
    strassen_rec(k, a11, lda, t1, k, m3, k, base_case, ws, child_off);

    mat_combine(k, b21, ldb, b11, ldb, t1, k, -1);
    strassen_rec(k, a22, lda, t1, k, m4, k, base_case, ws, child_off);

    mat_combine(k, a11, lda, a12, lda, t1, k, +1);
    strassen_rec(k, t1, k, b22, ldb, m5, k, base_case, ws, child_off);

    mat_combine(k, a21, lda, a11, lda, t1, k, -1);
    mat_combine(k, b11, ldb, b12, ldb, t2, k, +1);
    strassen_rec(k, t1, k, t2, k, m6, k, base_case, ws, child_off);

    mat_combine(k, a12, lda, a22, lda, t1, k, -1);
    mat_combine(k, b21, ldb, b22, ldb, t2, k, +1);
    strassen_rec(k, t1, k, t2, k, m7, k, base_case, ws, child_off);

    mat_copy(k, m1, k, c11, ldc);
    mat_accumulate(k, m4, k, c11, ldc, +1);
    mat_accumulate(k, m5, k, c11, ldc, -1);
    mat_accumulate(k, m7, k, c11, ldc, +1);

    mat_combine(k, m3, k, m5, k, c12, ldc, +1);
    mat_combine(k, m2, k, m4, k, c21, ldc, +1);

    mat_copy(k, m1, k, c22, ldc);
    mat_accumulate(k, m2, k, c22, ldc, -1);
    mat_accumulate(k, m3, k, c22, ldc, +1);
    mat_accumulate(k, m6, k, c22, ldc, +1);
}

/* C = A * B for power-of-two n x n matrices using Strassen's algorithm.
 * Returns 0 on success, 1 for invalid n, 2 on allocation failure. */
int strassen_mul(int n, const double *A, const double *B, double *C, int base_case)
{
    if (n <= 0 || (n & (n - 1)) || base_case < 1)
        return 1;
    const size_t need = strassen_workspace_size(n, base_case);
    double *ws = malloc((need ? need : 1) * sizeof(double));
    if (!ws)
        return 2;
    strassen_rec(n, A, n, B, n, C, n, base_case, ws, 0);
    free(ws);
    return 0;
}

/* C = A * B for any n x n matrices using the blocked conventional kernel. */
void gemm_mul(int n, const double *A, const double *B, double *C)
{
    gemm_blocked(n, A, n, B, n, C, n);
}
