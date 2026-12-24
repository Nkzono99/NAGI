/* The advection of nagi_advect with LIMIT_MP, written with AVX-512 instructions.
 *
 * The scheme is that of bounded_flux and face_curvature, which stay as the version for other CPUs and
 * as the reference of the test. Four things make this one faster than what a compiler makes of them:
 *   - It works on differences of neighbours. The slope and the curvature needed at one face are those
 *     of the last face moved on, and bounds relative to the upwind cell save a few additions.
 *   - Everything about a line of cells (coefficients, neighbours, last flux) stays in registers.
 *   - vrangepd picks the smaller or the larger of two numbers by size and keeps its sign.
 *   - The work on a cell is one long chain of operations, too long for the queue in which a CPU looks for
 *     operations that can start. So it is cut in three: while one face gets its flux, the bounds of the
 *     next and the curvature of the one after that are under way.
 * Every lane goes through the same operations wherever it stands, so results do not depend on how the
 * velocities are cut into groups. The kernels are called only if nagi_vector_width() is 8. */

#ifdef __SSE2__
#include <emmintrin.h>
#endif

/* Let this thread take numbers too small for the normal format (below 2e-308) as 0. The far tails of a
 * distribution hold many, and an operation on one takes a CPU a hundred times longer. */
void nagi_flush_tiny(void) {
#ifdef __SSE2__
  _mm_setcsr(_mm_getcsr() | 0x8040); /* results and operands */
#endif
}

#if defined(__AVX512F__) && defined(__AVX512DQ__) && defined(__AVX512VL__)
#include <immintrin.h>
#include <stdlib.h>
#include <string.h>

typedef __m512d vec;
typedef __mmask8 lanes;
#define INLINE static inline __attribute__((always_inline))

/* vrangepd: the operand of smaller or larger magnitude, with its sign. Written out because CPUs since Golden
 * Cove (Sapphire Rapids) make it wait for the old value of the register it overwrites, which can tie a loop
 * into one chain; clearing that register first removes the wait. Compilers do so only if told to tune for
 * those CPUs. */
#define SMALLER "$6"
#define LARGER "$7"
#define RANGE(which, a, b)                                                                     \
  __extension__({                                                                              \
    vec r_;                                                                                    \
    __asm__("vpxord %x0, %x0, %x0\n\tvrangepd " which ", %2, %1, %0" : "=&v"(r_) : "v"(a), "v"(b)); \
    r_;                                                                                        \
  })

enum { WIDTH = 8 };

int nagi_vector_width(void) { return WIDTH; }

/* fraction, bound on the upwind slope, weights of the differences u1-u2, f-u1, d1-f, d2-d1 */
typedef struct {
  vec a, amp, w0, w1, w2, w3;
} coefs;

/* Weights of the differences from those of the cells: they add up to 1. */
INLINE coefs weigh(vec a, vec amp, vec k1, vec k2, vec k4, vec k5) {
  coefs c;
  c.a = a;
  c.amp = amp;
  c.w0 = _mm512_sub_pd(_mm512_setzero_pd(), k1);
  c.w1 = _mm512_sub_pd(c.w0, k2);
  c.w2 = _mm512_add_pd(k4, k5);
  c.w3 = k5;
  return c;
}

/* Bounded curvature between two cells with second differences c1 and c2: the smallest in size of c1, c2,
 * 4 c1 - c2 and 4 c2 - c1 if all have one sign, otherwise 0. With s and l the smaller and the larger of
 * c1 and c2, only s and 4 s - l can be the smallest. */
INLINE vec curvature(vec c1, vec c2) {
  vec s = RANGE(SMALLER, c1, c2), l = RANGE(LARGER, c1, c2);
  vec q = _mm512_fmsub_pd(_mm512_set1_pd(4.0), s, l);
  /* The sign bit of not((c1 xor c2) or (c1 xor q)). */
  __m512i alike = _mm512_ternarylogic_epi64(_mm512_castpd_si512(c1), _mm512_castpd_si512(c2), _mm512_castpd_si512(q), 0x81);
  return _mm512_maskz_mov_pd(_mm512_movepi64_mask(alike), RANGE(SMALLER, s, q));
}

/* What the flux through one face needs besides the cell f: the mean over the swept interval and its
 * bounds, all relative to f. */
typedef struct {
  vec mean, lo, hi;
} interval;

/* g0..g3 are the differences u1-u2, f-u1, d1-f, d2-d1; up and down the curvatures on the two faces of f. */
INLINE interval bounds(coefs c, vec g0, vec g1, vec g2, vec g3, vec up, vec down) {
  const vec half = _mm512_set1_pd(0.5), third4 = _mm512_set1_pd(4.0 / 3.0);
  vec ful = _mm512_mul_pd(c.amp, g1);
  vec fmd = _mm512_mul_pd(half, _mm512_sub_pd(g2, down));
  vec flc = _mm512_fmadd_pd(half, g1, _mm512_mul_pd(third4, up));
  interval i;
  i.mean = _mm512_fmadd_pd(c.w1, g1, _mm512_mul_pd(c.w0, g0));
  i.mean = _mm512_fmadd_pd(c.w3, g3, _mm512_fmadd_pd(c.w2, g2, i.mean));
  i.lo = _mm512_max_pd(_mm512_min_pd(g2, fmd), _mm512_min_pd(ful, flc));
  i.hi = _mm512_min_pd(_mm512_max_pd(g2, fmd), _mm512_max_pd(ful, flc));
  return i;
}

/* Flux out of the cell f: a times the mean, held in its bounds and in [0, f]. */
INLINE vec flux(vec a, vec f, interval i) {
  const vec zero = _mm512_setzero_pd();
  vec r = _mm512_max_pd(i.mean, _mm512_min_pd(i.lo, zero));
  r = _mm512_min_pd(r, _mm512_max_pd(i.hi, zero));
  return _mm512_min_pd(_mm512_max_pd(_mm512_mul_pd(a, _mm512_add_pd(f, r)), zero), f);
}

/* ---- values side by side ---------------------------------------------------------------------- */

INLINE lanes first(int n) { return n >= WIDTH ? 0xff : n <= 0 ? 0 : (lanes)((1u << n) - 1); }

INLINE coefs load_coefs(lanes k, const double *c, long ldc) {
  return weigh(_mm512_maskz_loadu_pd(k, c), _mm512_maskz_loadu_pd(k, c + ldc), _mm512_maskz_loadu_pd(k, c + 2 * ldc),
               _mm512_maskz_loadu_pd(k, c + 3 * ldc), _mm512_maskz_loadu_pd(k, c + 5 * ldc), _mm512_maskz_loadu_pd(k, c + 6 * ldc));
}

/* Bring the content that stands at the positions -2..n+2 after the shift by whole cells into w, side by
 * side: src[k] is its column before the shift, by[l] what lane l travels. The columns can then be
 * overwritten while their content is in use. */
INLINE void collect(lanes k, int n, const double *const *src, const int *by, long i, double *w) {
  lanes with[WIDTH], left = k;
  int s[WIDTH], sets = 0;
  __m256i all = _mm256_maskz_loadu_epi32(k, by);
  while (left) {
    s[sets] = by[__builtin_ctz(left)];
    with[sets] = left & _mm256_cmpeq_epi32_mask(all, _mm256_set1_epi32(s[sets]));
    left &= ~with[sets++];
  }
  for (int j = -2; j <= n + 2; j++) {
    vec v = _mm512_maskz_loadu_pd(with[0], src[j - s[0]] + i);
    for (int b = 1; b < sets; b++) v = _mm512_mask_loadu_pd(v, with[b], src[j - s[b]] + i);
    _mm512_store_pd(w + WIDTH * (j + 2), v);
  }
}

/* The lanes k of one group with their content in w. jin, pin and pout may be null together: nothing enters. */
INLINE void run_group(lanes k, int n, const double *w, coefs c, const int *jin, double *const *dst, long i, double *pin,
                      double *pout) {
#define AT(j) _mm512_load_pd(w + WIDTH * ((j) + 2))
  vec last = _mm512_setzero_pd(), before = AT(-2), f = AT(-1), f0 = AT(0), f1 = AT(1), f2 = AT(2), f3;
  /* Differences between the cells j-2..j+2, second difference in cell j+1, curvatures on the faces of j. */
  vec g0 = _mm512_sub_pd(f, before), g1 = _mm512_sub_pd(f0, f), g2 = _mm512_sub_pd(f1, f0), g3 = _mm512_sub_pd(f2, f1), g4;
  vec c0 = _mm512_sub_pd(g2, g1), c1 = _mm512_sub_pd(g3, g2), c2;
  vec up = curvature(_mm512_sub_pd(g1, g0), c0), down = curvature(c0, c1);
  interval in = {last, last, last};
  __m256i fed = _mm256_set1_epi32(-1);
  int j, most = -1;
  if (jin) {
    fed = _mm256_mask_loadu_epi32(fed, k, jin + i);
    for (int l = 0; l < WIDTH; l++) most = (k >> l & 1) && jin[i + l] > most ? jin[i + l] : most;
  }
/* The face j is done. Content that comes from an inflow column is uniform upstream. */
#define FINISH(j)                                                                                                           \
  do {                                                                                                                      \
    vec p = flux(c.a, f, in);                                                                                               \
    if ((j) <= most) p = _mm512_mask_mul_pd(p, _mm256_cmpge_epi32_mask(fed, _mm256_set1_epi32(j)), c.a, f);                 \
    if ((j) > 0) _mm512_mask_storeu_pd(dst[j] + i, k, _mm512_add_pd(_mm512_sub_pd(f, p), last));                            \
    else if (pin) _mm512_mask_storeu_pd(pin + i, k, p);                                                                     \
    last = p;                                                                                                               \
  } while (0)
  for (j = 0; j < n; j++) {
    if (j > 0) FINISH(j - 1);
    f = f0, f0 = f1, f1 = f2;
    in = bounds(c, g0, g1, g2, g3, up, down);
    f3 = AT(j + 3);
    g4 = _mm512_sub_pd(f3, f2), c2 = _mm512_sub_pd(g4, g3);
    up = down, down = curvature(c1, c2);
    g0 = g1, g1 = g2, g2 = g3, g3 = g4, c1 = c2, f2 = f3;
  }
  FINISH(n - 1);
  f = f0;
  in = bounds(c, g0, g1, g2, g3, up, down);
  FINISH(n);
  if (pout) _mm512_mask_storeu_pd(pout + i, k, last);
#undef FINISH
#undef AT
}

/* Room for n values, one per thread and kept between calls: a long line would not fit on the stack. */
static double *room(long n) {
  static _Thread_local double *a;
  static _Thread_local long size;
  if (n > size) {
    free(a);
    size = (n + WIDTH - 1) / WIDTH * WIDTH;
    a = aligned_alloc(64, sizeof(double) * size);
    if (!a) abort();
  }
  return a;
}

/* Advance m values that move the same way. src[k] is the column whose content stands at position k
 * before the shift by s whole cells, dst[k] the column of position k (1..n). */
INLINE void run_columns(int m, int n, const double *const *src, const int *s, const double *c, long ldc, const int *jin,
                        double *const *dst, double *pin, double *pout) {
  double *w = room(WIDTH * (n + 5L));
  for (long i = 0; i < m; i += WIDTH) {
    lanes k = first(m - (int)i);
    collect(k, n, src, s + i, i, w);
    run_group(k, n, w, load_coefs(k, c + i, ldc), jin, dst, i, pin, pout);
  }
}

/* The counterpart of advect_columns: src(-2-far:n+2) and dst(1:n) are columns of q (from 0) and out (from 1),
 * and value i travels s(i) <= far whole cells. */
void nagi_vector_run(int m, int n, int far, const double *q, long ldq, const int *src, const int *s, const double *c, long ldc,
                     const int *jin, double *out, long ldo, const int *dst, double *pin, double *pout) {
  const double *from[n + 5 + far];
  double *to[n + 1];
  for (int k = 0; k < n + 5 + far; k++) from[k] = q + ldq * src[k];
  for (int k = 1; k <= n; k++) to[k] = out + ldo * (dst[k - 1] - 1);
  run_columns(m, n, from + 2 + far, s, c, ldc, jin, to, pin, pout);
}

/* The counterpart of advect_block, after shift_coefs. none(m) is workspace. */
void nagi_vector_block(int m, int n, double *f, long ldf, const int *sgn, const int *s, const double *c, long ldc, double *none) {
  for (int i = 0; i < m; i++) none[i] = 0;
  for (int r0 = 0, r1; r0 < m; r0 = r1) {
    int far = s[r0];
    for (r1 = r0 + 1; r1 < m && sgn[r1] == sgn[r0]; r1++) far = s[r1] > far ? s[r1] : far;
    if (far > n + 2) far = n + 2; /* all has left */
    const double *from[n + 5 + far], **at = from + 2 + far;
    double *to[n + 1];
    int by[r1 - r0];
    for (int i = r0; i < r1; i++) by[i - r0] = s[i] < far ? s[i] : far;
    for (int k = 1; k <= n; k++) to[k] = f + r0 + ldf * (sgn[r0] > 0 ? k - 1 : n - k);
    for (int k = -2 - far; k <= n + 2; k++) at[k] = k < 1 || k > n ? none : to[k];
    run_columns(r1 - r0, n, at, by, c + r0, ldc, 0, to, 0, 0);
  }
}

/* ---- along a contiguous line ------------------------------------------------------------------- */

/* The values one or two cells upstream and one cell downstream of those in f. The order of the lanes is
 * that of memory, so it depends on the direction of motion. */
#define SHIFTED(hi, lo, by) _mm512_castsi512_pd(_mm512_alignr_epi64(_mm512_castpd_si512(hi), _mm512_castpd_si512(lo), by))
INLINE vec upstream1(int back, vec up, vec f) { return back ? SHIFTED(up, f, 1) : SHIFTED(f, up, 7); }
INLINE vec upstream2(int back, vec up, vec f) { return back ? SHIFTED(up, f, 2) : SHIFTED(f, up, 6); }
INLINE vec downstream1(int back, vec f, vec down) { return back ? SHIFTED(f, down, 7) : SHIFTED(down, f, 1); }

/* The part of f(0:n-1) that starts at i, zero outside. */
INLINE vec part(const double *f, int n, int i) {
  if (i >= 0 && i + WIDTH <= n) return _mm512_loadu_pd(f + i);
  if (i >= n || i <= -WIDTH) return _mm512_setzero_pd();
  return _mm512_maskz_loadu_pd((lanes)(first(n - i) & ~first(-i)), f + i);
}

INLINE void line(int back, int n, double *f_out, int s, coefs c) {
  const vec zero = _mm512_setzero_pd();
  const int blocks = (n + WIDTH - 1) / WIDTH, step = back ? -WIDTH : WIDTH;
  const double *from = f_out;
  double copy[s > 2 * WIDTH ? n : 1];
  int at = back ? (blocks - 1) * WIDTH : 0, move = back ? s : -s;
  /* Parts are read at least two ahead of the one written, so only longer shifts need a copy. */
  if (s > 2 * WIDTH) from = memcpy(copy, f_out, sizeof(double) * n);
  /* Nothing enters: the part before the line is empty, but the curvature on the face to it counts. */
  vec f = zero, f0 = part(from, n, at + move), f1 = part(from, n, at + step + move), f2 = part(from, n, at + 2 * step + move), f3;
  /* Differences to the next cell downstream in the parts b-1..b+2; of b and b+1 also those of the cells
   * before and behind; curvatures behind the cells of b-1..b+1. */
  vec gp = downstream1(back, zero, f0), g0 = _mm512_sub_pd(downstream1(back, f0, f1), f0);
  vec g1 = _mm512_sub_pd(downstream1(back, f1, f2), f1), g2;
  vec before0 = upstream1(back, gp, g0), behind0 = downstream1(back, g0, g1), before1, behind1, k1, last = zero;
  vec kp = curvature(_mm512_sub_pd(gp, upstream1(back, zero, gp)), _mm512_sub_pd(downstream1(back, gp, g0), gp));
  vec k0 = curvature(_mm512_sub_pd(g0, before0), _mm512_sub_pd(behind0, g0));
  interval in = {zero, zero, zero};
#define FINISH(at)                                                                 \
  do {                                                                             \
    vec p = flux(c.a, f, in);                                                      \
    vec new = _mm512_add_pd(_mm512_sub_pd(f, p), upstream1(back, last, p));        \
    if ((at) + WIDTH <= n) _mm512_storeu_pd(f_out + (at), new);                    \
    else _mm512_mask_storeu_pd(f_out + (at), first(n - (at)), new);                \
    last = p;                                                                      \
  } while (0)
  for (int b = 0; b < blocks; b++, at += step) {
    if (b > 0) FINISH(at - step);
    f = f0, f0 = f1, f1 = f2;
    in = bounds(c, upstream2(back, gp, g0), before0, g0, behind0, upstream1(back, kp, k0), k0);
    f3 = part(from, n, at + 3 * step + move);
    g2 = _mm512_sub_pd(downstream1(back, f2, f3), f2);
    before1 = upstream1(back, g0, g1), behind1 = downstream1(back, g1, g2);
    k1 = curvature(_mm512_sub_pd(g1, before1), _mm512_sub_pd(behind1, g1));
    gp = g0, g0 = g1, g1 = g2, before0 = before1, behind0 = behind1, kp = k0, k0 = k1, f2 = f3;
  }
  FINISH(at - step);
#undef FINISH
}

/* The counterpart of advect_lines, after shift_coefs. */
void nagi_vector_lines(int n, int m, double *f, const int *sgn, const int *s, const double *c, long ldc) {
  for (int l = 0; l < m; l++) {
    const double *w = c + l;
    coefs k = weigh(_mm512_set1_pd(w[0]), _mm512_set1_pd(w[ldc]), _mm512_set1_pd(w[2 * ldc]), _mm512_set1_pd(w[3 * ldc]),
                    _mm512_set1_pd(w[5 * ldc]), _mm512_set1_pd(w[6 * ldc]));
    int far = s[l] < n + 2 ? s[l] : n + 2;
    if (sgn[l] > 0) line(0, n, f + (long)n * l, far, k);
    else line(1, n, f + (long)n * l, far, k);
  }
}

#else

/* No AVX-512: the Fortran kernels run, and the others are here for the linker. */
int nagi_vector_width(void) { return 0; }
void nagi_vector_run(void) {}
void nagi_vector_block(void) {}
void nagi_vector_lines(void) {}

#endif
