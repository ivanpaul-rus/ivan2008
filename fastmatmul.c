/* Native matrix multiplication kernels (row-major, float64 and float32).
 *
 * Provides two options combined in one library, in both precisions:
 *   - gemm_mul_f64 / gemm_mul_f32:       cache-blocked conventional O(n^3)
 *                                        multiplication with OpenMP-parallel
 *                                        rows and a register-blocked AVX-512
 *                                        microkernel (runtime-dispatched).
 *   - strassen_mul_f64 / strassen_mul_f32: Strassen O(n^log2(7)) recursion
 *                                        with one preallocated workspace
 *                                        carved into per-level temporaries,
 *                                        in-place quadrant additions, and the
 *                                        blocked GEMM as base case.
 *
 * The per-precision implementation lives in kernels.inc and is included
 * twice below with different type/intrinsics macros, so float32 and
 * float64 share one code path. The AVX-512 microkernel uses a target
 * attribute and runtime CPU dispatch, so one library serves AVX2 and
 * AVX-512 hosts; non-x86 builds keep only the generic C path.
 *
 * Build with: make   (produces libfastmatmul.so)
 */

#include <stdlib.h>
#include <string.h>

#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
#define HAVE_X86_INTRINSICS 1
#include <immintrin.h>
#endif

#define PASTE2(a, b) a##b
#define PASTE(a, b) PASTE2(a, b)

/* Cache block sizes are precision-specific: the float32 kernel prefers a
 * wider column block and shorter k-step (64/256/128) than float64
 * (64/128/256), measured at n=1024/2048. Both can be overridden with
 * -DIB=.. -DJB=.. -DKB=.. (float64) or -DIB_F32=.. -DJB_F32=.. -DKB_F32=..
 * (float32). */
#ifndef IB
#define IB 64
#endif
#ifndef JB
#define JB 128
#endif
#ifndef KB
#define KB 256
#endif
#ifndef IB_F32
#define IB_F32 64
#endif
#ifndef JB_F32
#define JB_F32 256
#endif
#ifndef KB_F32
#define KB_F32 128
#endif
#define PARALLEL_ADD_THRESHOLD 65536

/* Workspace: 7 product blocks + 2 temporaries per recursion level.
 * Type-independent: returns a count of elements. */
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

/* Winograd variant: 8 input-sum blocks + 7 product blocks + 3
 * temporaries per recursion level (18 blocks, no aliasing). */
size_t strassen_winograd_workspace_size(int n, int base_case)
{
    size_t total = 0;
    while (n > base_case) {
        const int k = n / 2;
        total += 18 * (size_t)k * k;
        n = k;
    }
    return total;
}

/* float64 instantiation: ZMM holds 8 doubles, microkernel is 4x32. */
#define TYPE double
#define VEC __m512d
#define LOADU _mm512_loadu_pd
#define STOREU _mm512_storeu_pd
#define SET1 _mm512_set1_pd
#define FMADD _mm512_fmadd_pd
#define E 8
#define NAME _f64
#define BLOCK_IB IB
#define BLOCK_JB JB
#define BLOCK_KB KB
#include "kernels.inc"
#undef TYPE
#undef VEC
#undef LOADU
#undef STOREU
#undef SET1
#undef FMADD
#undef E
#undef NAME
#undef BLOCK_IB
#undef BLOCK_JB
#undef BLOCK_KB

/* float32 instantiation: ZMM holds 16 floats, microkernel is 4x64. */
#define TYPE float
#define VEC __m512
#define LOADU _mm512_loadu_ps
#define STOREU _mm512_storeu_ps
#define SET1 _mm512_set1_ps
#define FMADD _mm512_fmadd_ps
#define E 16
#define NAME _f32
#define BLOCK_IB IB_F32
#define BLOCK_JB JB_F32
#define BLOCK_KB KB_F32
#include "kernels.inc"
#undef TYPE
#undef VEC
#undef LOADU
#undef STOREU
#undef SET1
#undef FMADD
#undef E
#undef NAME
#undef BLOCK_IB
#undef BLOCK_JB
#undef BLOCK_KB
