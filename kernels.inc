/* Type-generic matrix multiplication kernels.
 *
 * Included twice from fastmatmul.c with these macros defined:
 *   TYPE   - element type (double or float)
 *   VEC    - vector type (__m512d or __m512)
 *   LOADU  - unaligned vector load (_mm512_loadu_pd / _mm512_loadu_ps)
 *   STOREU - unaligned vector store (_mm512_storeu_pd / _mm512_storeu_ps)
 *   SET1   - broadcast scalar to vector (_mm512_set1_pd / _mm512_set1_ps)
 *   FMADD  - fused multiply-add (_mm512_fmadd_pd / _mm512_fmadd_ps)
 *   E      - elements per ZMM register (8 for double, 16 for float)
 *   NAME   - function name suffix (_f64 or _f32)
 *   PASTE  - token pasting macro from fastmatmul.c
 *   IB / JB / KB - cache block sizes (from fastmatmul.c, shared by both
 *     precisions; overridable with -D flags)
 *
 * The register-blocked microkernel uses 4 rows x 4*ZMM columns: 4 rows x
 * 32 columns for float64 (NR=32) and 4 rows x 64 columns for float32
 * (NR=64), keeping 16 accumulators in registers in both cases.
 */

/* C = A + sign * B */
static void PASTE(mat_combine, NAME)(int n, const TYPE *__restrict__ A, int lda,
                                     const TYPE *__restrict__ B, int ldb,
                                     TYPE *__restrict__ C, int ldc, int sign)
{
    #pragma omp parallel for schedule(static) if ((size_t)n * n >= PARALLEL_ADD_THRESHOLD)
    for (int i = 0; i < n; i++) {
        const TYPE *Ai = A + (size_t)i * lda;
        const TYPE *Bi = B + (size_t)i * ldb;
        TYPE *Ci = C + (size_t)i * ldc;
        for (int j = 0; j < n; j++)
            Ci[j] = Ai[j] + sign * Bi[j];
    }
}

/* Fused output reconstruction for the original Strassen formulas: one
 * pass reads m1..m7 and writes all four C quadrants, preserving the
 * exact addition order of the unfused copy/accumulate sequence. */
static void PASTE(strassen_output, NAME)(int k, const TYPE *m1, const TYPE *m2,
                                         const TYPE *m3, const TYPE *m4, const TYPE *m5,
                                         const TYPE *m6, const TYPE *m7, TYPE *C, int ldc)
{
    #pragma omp parallel for schedule(static) if ((size_t)k * k >= PARALLEL_ADD_THRESHOLD)
    for (int i = 0; i < k; i++) {
        const TYPE *m1i = m1 + (size_t)i * k;
        const TYPE *m2i = m2 + (size_t)i * k;
        const TYPE *m3i = m3 + (size_t)i * k;
        const TYPE *m4i = m4 + (size_t)i * k;
        const TYPE *m5i = m5 + (size_t)i * k;
        const TYPE *m6i = m6 + (size_t)i * k;
        const TYPE *m7i = m7 + (size_t)i * k;
        TYPE *c11 = C + (size_t)i * ldc;
        TYPE *c12 = c11 + k;
        TYPE *c21 = C + (size_t)(k + i) * ldc;
        TYPE *c22 = c21 + k;
        for (int j = 0; j < k; j++) {
            const TYPE v1 = m1i[j];
            const TYPE v2 = m2i[j];
            const TYPE v3 = m3i[j];
            const TYPE v4 = m4i[j];
            const TYPE v5 = m5i[j];
            const TYPE v6 = m6i[j];
            const TYPE v7 = m7i[j];
            c11[j] = v1 + v4 - v5 + v7;
            c12[j] = v3 + v5;
            c21[j] = v2 + v4;
            c22[j] = v1 - v2 + v3 + v6;
        }
    }
}

/* Fused output reconstruction for Winograd's formulas (Equation 4 with
 * t1 = m1+m4, t2 = t1+m5, t3 = t1+m3 inlined), again preserving the
 * exact addition order. */
static void PASTE(winograd_output, NAME)(int k, const TYPE *m1, const TYPE *m2,
                                         const TYPE *m3, const TYPE *m4, const TYPE *m5,
                                         const TYPE *m6, const TYPE *m7, TYPE *C, int ldc)
{
    #pragma omp parallel for schedule(static) if ((size_t)k * k >= PARALLEL_ADD_THRESHOLD)
    for (int i = 0; i < k; i++) {
        const TYPE *m1i = m1 + (size_t)i * k;
        const TYPE *m2i = m2 + (size_t)i * k;
        const TYPE *m3i = m3 + (size_t)i * k;
        const TYPE *m4i = m4 + (size_t)i * k;
        const TYPE *m5i = m5 + (size_t)i * k;
        const TYPE *m6i = m6 + (size_t)i * k;
        const TYPE *m7i = m7 + (size_t)i * k;
        TYPE *c11 = C + (size_t)i * ldc;
        TYPE *c12 = c11 + k;
        TYPE *c21 = C + (size_t)(k + i) * ldc;
        TYPE *c22 = c21 + k;
        for (int j = 0; j < k; j++) {
            const TYPE v1 = m1i[j];
            const TYPE v2 = m2i[j];
            const TYPE v3 = m3i[j];
            const TYPE v4 = m4i[j];
            const TYPE v5 = m5i[j];
            const TYPE v6 = m6i[j];
            const TYPE v7 = m7i[j];
            c11[j] = v1 + v2;
            c12[j] = v1 + v4 + v3 + v6;
            c21[j] = v1 + v4 + v5 + v7;
            c22[j] = v1 + v4 + v5 + v3;
        }
    }
}

#ifdef HAVE_X86_INTRINSICS
/* Register-blocked 4 x (4*E) microkernel: C += A * B over kcount k-steps.
 * All C elements stay in ZMM accumulators across the k loop. Named
 * accumulators keep GCC from spilling them to the stack. Compiled with a
 * target attribute; dispatch is at runtime in gemm_blocked. Called only on
 * row/column ranges whose sizes are multiples of 4 and 4*E respectively,
 * which gemm_micro guarantees by construction. */
__attribute__((target("avx512f,fma")))
static void PASTE(microkernel, NAME)(int kcount, const TYPE *A, int lda,
                                     const TYPE *B, int ldb, TYPE *C, int ldc)
{
    TYPE *c0 = C;
    TYPE *c1 = C + ldc;
    TYPE *c2 = C + 2 * (size_t)ldc;
    TYPE *c3 = C + 3 * (size_t)ldc;
    VEC c00 = LOADU(c0 + 0);
    VEC c01 = LOADU(c0 + E);
    VEC c02 = LOADU(c0 + 2 * E);
    VEC c03 = LOADU(c0 + 3 * E);
    VEC c10 = LOADU(c1 + 0);
    VEC c11 = LOADU(c1 + E);
    VEC c12 = LOADU(c1 + 2 * E);
    VEC c13 = LOADU(c1 + 3 * E);
    VEC c20 = LOADU(c2 + 0);
    VEC c21 = LOADU(c2 + E);
    VEC c22 = LOADU(c2 + 2 * E);
    VEC c23 = LOADU(c2 + 3 * E);
    VEC c30 = LOADU(c3 + 0);
    VEC c31 = LOADU(c3 + E);
    VEC c32 = LOADU(c3 + 2 * E);
    VEC c33 = LOADU(c3 + 3 * E);
    const TYPE *bp = B;
    const TYPE *a0p = A;
    const TYPE *a1p = A + lda;
    const TYPE *a2p = A + 2 * (size_t)lda;
    const TYPE *a3p = A + 3 * (size_t)lda;
    for (int k = 0; k < kcount; k++) {
        const VEC b0 = LOADU(bp + 0);
        const VEC b1 = LOADU(bp + E);
        const VEC b2 = LOADU(bp + 2 * E);
        const VEC b3 = LOADU(bp + 3 * E);
        const VEC a0 = SET1(a0p[0]);
        c00 = FMADD(a0, b0, c00);
        c01 = FMADD(a0, b1, c01);
        c02 = FMADD(a0, b2, c02);
        c03 = FMADD(a0, b3, c03);
        const VEC a1 = SET1(a1p[0]);
        c10 = FMADD(a1, b0, c10);
        c11 = FMADD(a1, b1, c11);
        c12 = FMADD(a1, b2, c12);
        c13 = FMADD(a1, b3, c13);
        const VEC a2 = SET1(a2p[0]);
        c20 = FMADD(a2, b0, c20);
        c21 = FMADD(a2, b1, c21);
        c22 = FMADD(a2, b2, c22);
        c23 = FMADD(a2, b3, c23);
        const VEC a3 = SET1(a3p[0]);
        c30 = FMADD(a3, b0, c30);
        c31 = FMADD(a3, b1, c31);
        c32 = FMADD(a3, b2, c32);
        c33 = FMADD(a3, b3, c33);
        bp += ldb;
        a0p++;
        a1p++;
        a2p++;
        a3p++;
    }
    STOREU(c0 + 0, c00);
    STOREU(c0 + E, c01);
    STOREU(c0 + 2 * E, c02);
    STOREU(c0 + 3 * E, c03);
    STOREU(c1 + 0, c10);
    STOREU(c1 + E, c11);
    STOREU(c1 + 2 * E, c12);
    STOREU(c1 + 3 * E, c13);
    STOREU(c2 + 0, c20);
    STOREU(c2 + E, c21);
    STOREU(c2 + 2 * E, c22);
    STOREU(c2 + 3 * E, c23);
    STOREU(c3 + 0, c30);
    STOREU(c3 + E, c31);
    STOREU(c3 + 2 * E, c32);
    STOREU(c3 + 3 * E, c33);
}

/* Tall variant: 6 rows x 4*ZMM columns. 24 accumulators + 4 B vectors +
 * 1 broadcast fit in the 32 ZMM registers of AVX-512, and the FMA-to-load
 * ratio improves from 2.0 (4-row kernel) to 2.4. Called only on row
 * ranges of exactly 6 rows and column ranges of exactly 4*E columns. */
__attribute__((target("avx512f,fma")))
static void PASTE(microkernel6, NAME)(int kcount, const TYPE *A, int lda,
                                      const TYPE *B, int ldb, TYPE *C, int ldc)
{
    TYPE *c0 = C;
    TYPE *c1 = C + ldc;
    TYPE *c2 = C + 2 * (size_t)ldc;
    TYPE *c3 = C + 3 * (size_t)ldc;
    TYPE *c4 = C + 4 * (size_t)ldc;
    TYPE *c5 = C + 5 * (size_t)ldc;
    VEC c00 = LOADU(c0 + 0);
    VEC c01 = LOADU(c0 + E);
    VEC c02 = LOADU(c0 + 2 * E);
    VEC c03 = LOADU(c0 + 3 * E);
    VEC c10 = LOADU(c1 + 0);
    VEC c11 = LOADU(c1 + E);
    VEC c12 = LOADU(c1 + 2 * E);
    VEC c13 = LOADU(c1 + 3 * E);
    VEC c20 = LOADU(c2 + 0);
    VEC c21 = LOADU(c2 + E);
    VEC c22 = LOADU(c2 + 2 * E);
    VEC c23 = LOADU(c2 + 3 * E);
    VEC c30 = LOADU(c3 + 0);
    VEC c31 = LOADU(c3 + E);
    VEC c32 = LOADU(c3 + 2 * E);
    VEC c33 = LOADU(c3 + 3 * E);
    VEC c40 = LOADU(c4 + 0);
    VEC c41 = LOADU(c4 + E);
    VEC c42 = LOADU(c4 + 2 * E);
    VEC c43 = LOADU(c4 + 3 * E);
    VEC c50 = LOADU(c5 + 0);
    VEC c51 = LOADU(c5 + E);
    VEC c52 = LOADU(c5 + 2 * E);
    VEC c53 = LOADU(c5 + 3 * E);
    const TYPE *bp = B;
    const TYPE *a0p = A;
    const TYPE *a1p = A + lda;
    const TYPE *a2p = A + 2 * (size_t)lda;
    const TYPE *a3p = A + 3 * (size_t)lda;
    const TYPE *a4p = A + 4 * (size_t)lda;
    const TYPE *a5p = A + 5 * (size_t)lda;
    for (int k = 0; k < kcount; k++) {
        const VEC b0 = LOADU(bp + 0);
        const VEC b1 = LOADU(bp + E);
        const VEC b2 = LOADU(bp + 2 * E);
        const VEC b3 = LOADU(bp + 3 * E);
        const VEC a0 = SET1(a0p[0]);
        c00 = FMADD(a0, b0, c00);
        c01 = FMADD(a0, b1, c01);
        c02 = FMADD(a0, b2, c02);
        c03 = FMADD(a0, b3, c03);
        const VEC a1 = SET1(a1p[0]);
        c10 = FMADD(a1, b0, c10);
        c11 = FMADD(a1, b1, c11);
        c12 = FMADD(a1, b2, c12);
        c13 = FMADD(a1, b3, c13);
        const VEC a2 = SET1(a2p[0]);
        c20 = FMADD(a2, b0, c20);
        c21 = FMADD(a2, b1, c21);
        c22 = FMADD(a2, b2, c22);
        c23 = FMADD(a2, b3, c23);
        const VEC a3 = SET1(a3p[0]);
        c30 = FMADD(a3, b0, c30);
        c31 = FMADD(a3, b1, c31);
        c32 = FMADD(a3, b2, c32);
        c33 = FMADD(a3, b3, c33);
        const VEC a4 = SET1(a4p[0]);
        c40 = FMADD(a4, b0, c40);
        c41 = FMADD(a4, b1, c41);
        c42 = FMADD(a4, b2, c42);
        c43 = FMADD(a4, b3, c43);
        const VEC a5 = SET1(a5p[0]);
        c50 = FMADD(a5, b0, c50);
        c51 = FMADD(a5, b1, c51);
        c52 = FMADD(a5, b2, c52);
        c53 = FMADD(a5, b3, c53);
        bp += ldb;
        a0p++;
        a1p++;
        a2p++;
        a3p++;
        a4p++;
        a5p++;
    }
    STOREU(c0 + 0, c00);
    STOREU(c0 + E, c01);
    STOREU(c0 + 2 * E, c02);
    STOREU(c0 + 3 * E, c03);
    STOREU(c1 + 0, c10);
    STOREU(c1 + E, c11);
    STOREU(c1 + 2 * E, c12);
    STOREU(c1 + 3 * E, c13);
    STOREU(c2 + 0, c20);
    STOREU(c2 + E, c21);
    STOREU(c2 + 2 * E, c22);
    STOREU(c2 + 3 * E, c23);
    STOREU(c3 + 0, c30);
    STOREU(c3 + E, c31);
    STOREU(c3 + 2 * E, c32);
    STOREU(c3 + 3 * E, c33);
    STOREU(c4 + 0, c40);
    STOREU(c4 + E, c41);
    STOREU(c4 + 2 * E, c42);
    STOREU(c4 + 3 * E, c43);
    STOREU(c5 + 0, c50);
    STOREU(c5 + E, c51);
    STOREU(c5 + 2 * E, c52);
    STOREU(c5 + 3 * E, c53);
}

/* Blocked driver for the microkernels: row blocks parallelize with
 * OpenMP, C blocks are zeroed once per (row block, column block) and
 * accumulated across k-steps through the microkernels' load/store of C.
 * Works for any n: each (row block, column block) is split into a main
 * region with column count a multiple of 4*E (handled by the
 * microkernels) plus a right edge and a bottom edge (scalar cleanup).
 * The row plan uses 6-row microkernel steps first, then 4-row steps,
 * then scalar rows. Powers-of-two block heights leave a remainder of 2
 * or 4 mod 6; a remainder of 2 is converted to 8 (= 2 x 4 rows) by
 * giving up one 6-row step so base cases need no scalar rows. Since JB
 * is a multiple of 4*E, the main region stays aligned to the column
 * width. */
__attribute__((target("avx512f,fma")))
static void PASTE(gemm_micro, NAME)(int n, const TYPE *A, int lda,
                                    const TYPE *B, int ldb, TYPE *C, int ldc)
{
    #pragma omp parallel for schedule(dynamic, 1) if (n >= 256)
    for (int ii = 0; ii < n; ii += IB) {
        const int iend = ii + IB < n ? ii + IB : n;
        const int rows = iend - ii;
        int full6 = rows / 6;
        if (rows % 6 == 2 && full6 >= 1)
            full6 -= 1;
        const int i6_end = ii + full6 * 6;
        const int i4_end = i6_end + (rows - full6 * 6) / 4 * 4;
        for (int jj = 0; jj < n; jj += JB) {
            const int jend = jj + JB < n ? jj + JB : n;
            const int j_main = jj + (jend - jj) / (4 * E) * (4 * E);
            for (int i = ii; i < iend; i++) {
                TYPE *Ci = C + (size_t)i * ldc;
                for (int j = jj; j < jend; j++)
                    Ci[j] = 0.0;
            }
            for (int kk = 0; kk < n; kk += KB) {
                const int kcount = (kk + KB < n ? kk + KB : n) - kk;
                for (int i = ii; i < i6_end; i += 6) {
                    for (int j = jj; j < j_main; j += 4 * E) {
                        PASTE(microkernel6, NAME)(kcount,
                            A + (size_t)i * lda + kk, lda,
                            B + (size_t)kk * ldb + j, ldb,
                            C + (size_t)i * ldc + j, ldc);
                    }
                }
                for (int i = i6_end; i < i4_end; i += 4) {
                    for (int j = jj; j < j_main; j += 4 * E) {
                        PASTE(microkernel, NAME)(kcount,
                            A + (size_t)i * lda + kk, lda,
                            B + (size_t)kk * ldb + j, ldb,
                            C + (size_t)i * ldc + j, ldc);
                    }
                }
                /* Right edge: vector rows, leftover columns (< 4*E). */
                for (int i = ii; i < i4_end; i++) {
                    const TYPE *Ai = A + (size_t)i * lda + kk;
                    TYPE *Ci = C + (size_t)i * ldc;
                    for (int k = 0; k < kcount; k++) {
                        const TYPE a = Ai[k];
                        const TYPE *Bk = B + (size_t)(kk + k) * ldb;
                        for (int j = j_main; j < jend; j++)
                            Ci[j] += a * Bk[j];
                    }
                }
                /* Bottom edge: leftover rows, all columns. */
                for (int i = i4_end; i < iend; i++) {
                    const TYPE *Ai = A + (size_t)i * lda + kk;
                    TYPE *Ci = C + (size_t)i * ldc;
                    for (int k = 0; k < kcount; k++) {
                        const TYPE a = Ai[k];
                        const TYPE *Bk = B + (size_t)(kk + k) * ldb;
                        for (int j = jj; j < jend; j++)
                            Ci[j] += a * Bk[j];
                    }
                }
            }
        }
    }
}
#endif

/* C = A * B, all matrices n x n with the given leading dimensions.
 * C is fully overwritten. Three-level blocking keeps the C block in cache
 * across k-steps and reuses each B panel across all rows of a row block.
 * Row blocks are independent and parallelize cleanly; the innermost j loop
 * is contiguous and vectorizes thanks to the restrict qualifiers. On
 * AVX-512 hosts with n >= 4*E, the register-blocked path is used instead,
 * with scalar edge cleanup for sizes not divisible by the microkernel
 * width. */
static void PASTE(gemm_blocked, NAME)(int n, const TYPE *__restrict__ A, int lda,
                                      const TYPE *__restrict__ B, int ldb,
                                      TYPE *__restrict__ C, int ldc)
{
#ifdef HAVE_X86_INTRINSICS
    if (n >= 4 * E && JB % (4 * E) == 0 &&
        __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("fma")) {
        PASTE(gemm_micro, NAME)(n, A, lda, B, ldb, C, ldc);
        return;
    }
#endif
    #pragma omp parallel for schedule(dynamic, 1) if (n >= 256)
    for (int ii = 0; ii < n; ii += IB) {
        const int iend = ii + IB < n ? ii + IB : n;
        for (int jj = 0; jj < n; jj += JB) {
            const int jend = jj + JB < n ? jj + JB : n;
            for (int i = ii; i < iend; i++) {
                TYPE *Ci = C + (size_t)i * ldc;
                for (int j = jj; j < jend; j++)
                    Ci[j] = 0.0;
            }
            for (int kk = 0; kk < n; kk += KB) {
                const int kend = kk + KB < n ? kk + KB : n;
                for (int i = ii; i < iend; i++) {
                    const TYPE *Ai = A + (size_t)i * lda;
                    TYPE *Ci = C + (size_t)i * ldc;
                    for (int k = kk; k < kend; k++) {
                        const TYPE a = Ai[k];
                        const TYPE *Bk = B + (size_t)k * ldb;
                        for (int j = jj; j < jend; j++)
                            Ci[j] += a * Bk[j];
                    }
                }
            }
        }
    }
}

/* off is passed by value: sibling calls reuse the same workspace region. */
static void PASTE(strassen_rec, NAME)(int n, const TYPE *A, int lda,
                                      const TYPE *B, int ldb, TYPE *C, int ldc,
                                      int base_case, TYPE *ws, size_t off)
{
    if (n <= base_case) {
        PASTE(gemm_blocked, NAME)(n, A, lda, B, ldb, C, ldc);
        return;
    }

    const int k = n / 2;
    TYPE *m1 = ws + off;
    TYPE *m2 = m1 + (size_t)k * k;
    TYPE *m3 = m2 + (size_t)k * k;
    TYPE *m4 = m3 + (size_t)k * k;
    TYPE *m5 = m4 + (size_t)k * k;
    TYPE *m6 = m5 + (size_t)k * k;
    TYPE *m7 = m6 + (size_t)k * k;
    TYPE *t1 = m7 + (size_t)k * k;
    TYPE *t2 = t1 + (size_t)k * k;
    const size_t child_off = off + 9 * (size_t)k * k;

    const TYPE *a11 = A;
    const TYPE *a12 = A + k;
    const TYPE *a21 = A + (size_t)k * lda;
    const TYPE *a22 = a21 + k;
    const TYPE *b11 = B;
    const TYPE *b12 = B + k;
    const TYPE *b21 = B + (size_t)k * ldb;
    const TYPE *b22 = b21 + k;

    PASTE(mat_combine, NAME)(k, a11, lda, a22, lda, t1, k, +1);
    PASTE(mat_combine, NAME)(k, b11, ldb, b22, ldb, t2, k, +1);
    PASTE(strassen_rec, NAME)(k, t1, k, t2, k, m1, k, base_case, ws, child_off);

    PASTE(mat_combine, NAME)(k, a21, lda, a22, lda, t1, k, +1);
    PASTE(strassen_rec, NAME)(k, t1, k, b11, ldb, m2, k, base_case, ws, child_off);

    PASTE(mat_combine, NAME)(k, b12, ldb, b22, ldb, t1, k, -1);
    PASTE(strassen_rec, NAME)(k, a11, lda, t1, k, m3, k, base_case, ws, child_off);

    PASTE(mat_combine, NAME)(k, b21, ldb, b11, ldb, t1, k, -1);
    PASTE(strassen_rec, NAME)(k, a22, lda, t1, k, m4, k, base_case, ws, child_off);

    PASTE(mat_combine, NAME)(k, a11, lda, a12, lda, t1, k, +1);
    PASTE(strassen_rec, NAME)(k, t1, k, b22, ldb, m5, k, base_case, ws, child_off);

    PASTE(mat_combine, NAME)(k, a21, lda, a11, lda, t1, k, -1);
    PASTE(mat_combine, NAME)(k, b11, ldb, b12, ldb, t2, k, +1);
    PASTE(strassen_rec, NAME)(k, t1, k, t2, k, m6, k, base_case, ws, child_off);

    PASTE(mat_combine, NAME)(k, a12, lda, a22, lda, t1, k, -1);
    PASTE(mat_combine, NAME)(k, b21, ldb, b22, ldb, t2, k, +1);
    PASTE(strassen_rec, NAME)(k, t1, k, t2, k, m7, k, base_case, ws, child_off);

    PASTE(strassen_output, NAME)(k, m1, m2, m3, m4, m5, m6, m7, C, ldc);
}

/* C = A * B for power-of-two n x n matrices using Strassen's algorithm.
 * Returns 0 on success, 1 for invalid n, 2 on allocation failure. */
int PASTE(strassen_mul, NAME)(int n, const TYPE *A, const TYPE *B, TYPE *C,
                              int base_case)
{
    if (n <= 0 || (n & (n - 1)) || base_case < 1)
        return 1;
    const size_t need = strassen_workspace_size(n, base_case);
    TYPE *ws = malloc((need ? need : 1) * sizeof(TYPE));
    if (!ws)
        return 2;
    PASTE(strassen_rec, NAME)(n, A, n, B, n, C, n, base_case, ws, 0);
    free(ws);
    return 0;
}

/* Winograd's variant of Strassen's algorithm: 7 multiplications and 15
 * additions per recursion level (vs 18 for strassen_rec). Follows
 * Equations 2-4 of De Silva, Gustafson & Wong (HiPC 2018):
 *   s1 = a21+a22, s2 = s1-a11, s3 = a11-a21, s4 = a12-s2
 *   s5 = b12-b11, s6 = b22-s5, s7 = b22-b12, s8 = b21-s6
 *   m1 = a11*b11, m2 = a12*b21, m3 = s1*s5, m4 = s2*s6
 *   m5 = s3*s7, m6 = s4*b22, m7 = a22*s8
 *   t1 = m1+m4, t2 = t1+m5, t3 = t1+m3
 *   c11 = m1+m2, c12 = t3+m6, c21 = t2+m7, c22 = t2+m3
 * The workspace holds 8 input-sum blocks + 7 product blocks per level;
 * outputs are fused into a single pass by winograd_output. Every
 * mat_combine call has distinct A, B and C so the restrict-qualified
 * parameters are never aliased. */
static void PASTE(strassen_winograd_rec, NAME)(int n, const TYPE *A, int lda,
                                               const TYPE *B, int ldb, TYPE *C, int ldc,
                                               int base_case, TYPE *ws, size_t off)
{
    if (n <= base_case) {
        PASTE(gemm_blocked, NAME)(n, A, lda, B, ldb, C, ldc);
        return;
    }

    const int k = n / 2;
    TYPE *s1 = ws + off;
    TYPE *s2 = s1 + (size_t)k * k;
    TYPE *s3 = s2 + (size_t)k * k;
    TYPE *s4 = s3 + (size_t)k * k;
    TYPE *s5 = s4 + (size_t)k * k;
    TYPE *s6 = s5 + (size_t)k * k;
    TYPE *s7 = s6 + (size_t)k * k;
    TYPE *s8 = s7 + (size_t)k * k;
    TYPE *m1 = s8 + (size_t)k * k;
    TYPE *m2 = m1 + (size_t)k * k;
    TYPE *m3 = m2 + (size_t)k * k;
    TYPE *m4 = m3 + (size_t)k * k;
    TYPE *m5 = m4 + (size_t)k * k;
    TYPE *m6 = m5 + (size_t)k * k;
    TYPE *m7 = m6 + (size_t)k * k;
    const size_t child_off = off + 15 * (size_t)k * k;

    const TYPE *a11 = A;
    const TYPE *a12 = A + k;
    const TYPE *a21 = A + (size_t)k * lda;
    const TYPE *a22 = a21 + k;
    const TYPE *b11 = B;
    const TYPE *b12 = B + k;
    const TYPE *b21 = B + (size_t)k * ldb;
    const TYPE *b22 = b21 + k;

    /* Equation 2: input sums */
    PASTE(mat_combine, NAME)(k, a21, lda, a22, lda, s1, k, +1);
    PASTE(mat_combine, NAME)(k, s1, k, a11, lda, s2, k, -1);
    PASTE(mat_combine, NAME)(k, a11, lda, a21, lda, s3, k, -1);
    PASTE(mat_combine, NAME)(k, a12, lda, s2, k, s4, k, -1);
    PASTE(mat_combine, NAME)(k, b12, ldb, b11, ldb, s5, k, -1);
    PASTE(mat_combine, NAME)(k, b22, ldb, s5, k, s6, k, -1);
    PASTE(mat_combine, NAME)(k, b22, ldb, b12, ldb, s7, k, -1);
    PASTE(mat_combine, NAME)(k, b21, ldb, s6, k, s8, k, -1);

    /* Equation 3: products */
    PASTE(strassen_winograd_rec, NAME)(k, a11, lda, b11, ldb, m1, k, base_case, ws, child_off);
    PASTE(strassen_winograd_rec, NAME)(k, a12, lda, b21, ldb, m2, k, base_case, ws, child_off);
    PASTE(strassen_winograd_rec, NAME)(k, s1, k, s5, k, m3, k, base_case, ws, child_off);
    PASTE(strassen_winograd_rec, NAME)(k, s2, k, s6, k, m4, k, base_case, ws, child_off);
    PASTE(strassen_winograd_rec, NAME)(k, s3, k, s7, k, m5, k, base_case, ws, child_off);
    PASTE(strassen_winograd_rec, NAME)(k, s4, k, b22, ldb, m6, k, base_case, ws, child_off);
    PASTE(strassen_winograd_rec, NAME)(k, a22, lda, s8, k, m7, k, base_case, ws, child_off);

    /* Equation 4: outputs, fused into one pass */
    PASTE(winograd_output, NAME)(k, m1, m2, m3, m4, m5, m6, m7, C, ldc);
}

/* Winograd-variant Strassen: C = A * B for power-of-two n x n matrices. */
int PASTE(strassen_mul_winograd, NAME)(int n, const TYPE *A, const TYPE *B, TYPE *C,
                                       int base_case)
{
    if (n <= 0 || (n & (n - 1)) || base_case < 1)
        return 1;
    const size_t need = strassen_winograd_workspace_size(n, base_case);
    TYPE *ws = malloc((need ? need : 1) * sizeof(TYPE));
    if (!ws)
        return 2;
    PASTE(strassen_winograd_rec, NAME)(n, A, n, B, n, C, n, base_case, ws, 0);
    free(ws);
    return 0;
}

/* C = A * B for any n x n matrices using the blocked conventional kernel. */
void PASTE(gemm_mul, NAME)(int n, const TYPE *A, const TYPE *B, TYPE *C)
{
    PASTE(gemm_blocked, NAME)(n, A, n, B, n, C, n);
}
