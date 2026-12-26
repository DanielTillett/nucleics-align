/*
 alignment_adiag.inc
 Zero-lazy-F anti-diagonal 8-bit Suzuki-Kasahara SIMD kernel for
 equivalence-class single-affine corridors (included by alignment_kernel.c).
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 url: https://github.com/DanielTillett/nucleics-align
 license: BSD 3-Clause, see LICENSE
 */

// Anti-diagonal 8-bit Suzuki-Kasahara sweep over a validated peeled-edge
// banded strip block (width W x height H, tiled in 64-row slabs matching
// ALN_PUB_ROWS so multi-threaded pipelining via left_done/done works identically
// to alignment_diff.inc).
//
// Because cells on anti-diagonal d = x + y are mutually independent, each step
// runs a straight-line vector recurrence with ZERO lazy-F loop:
//   m_d = (ca == cb) ? smax : mm
//   a_d = a_in(x, y) + v(x, y - 1)
//   b_d = b_in(x, y) + u(x - 1, y)
//   z   = max(m_d, a_d, b_d)
//   u_new = z - v(x, y - 1),          v_new = z - u(x - 1, y)
//   a_next = max(a_d - z - E, -P),    b_next = max(b_d - z - E, -P)
//
// Range safety (signed int8 [-128, 127]):
//   With U = S + 2*P, u,v in [-P, U], a_in,b_in in [-P, -E], we have
//   a_d,b_d in [-2*P, U - E], z in [-2*P, U], and
//   a_d - z - E, b_d - z - E in [-(S + 4*P + E), -E].
//   Requiring S + 4*P + E <= 127, U <= 127, and mm - U >= -128 keeps every
//   intermediate (including unclamped boundary offsets m_d - z, a_d - z,
//   b_d - z) strictly inside signed int8 with zero wraparound.

#define ADIAG_VL (4 * ALN_VL)
#define ADIAG_SLAB 64

typedef kv_8 adiag_v8;

ALN_INLINE adiag_v8 adiag_splat(int8_t x) { return ksplat_8(x); }

ALN_INLINE adiag_v8 adiag_max(adiag_v8 a, adiag_v8 b)
{
  adiag_v8 r;
  for(int i = 0; i < ADIAG_VL; i++) r[i] = a[i] > b[i] ? a[i] : b[i];
  return r;
}

ALN_INLINE adiag_v8 adiag_shift_pair(adiag_v8 hi, adiag_v8 lo)
{
#if ADIAG_VL == 64
  return __builtin_shufflevector(hi, lo, 127, 0, 1, 2, 3, 4, 5, 6,
                                 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18,
                                 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29,
                                 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40,
                                 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51,
                                 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62);
#elif ADIAG_VL == 32
  return __builtin_shufflevector(hi, lo, 63, 0, 1, 2, 3, 4, 5, 6,
                                 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18,
                                 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29,
                                 30);
#elif ADIAG_VL == 16
  return __builtin_shufflevector(hi, lo, 31, 0, 1, 2, 3, 4, 5, 6,
                                 7, 8, 9, 10, 11, 12, 13, 14);
#elif ADIAG_VL == 8
  return __builtin_shufflevector(hi, lo, 15, 0, 1, 2, 3, 4, 5, 6);
#else
  return __builtin_shufflevector(hi, lo, 7, 0, 1, 2);
#endif
}

ALN_INLINE adiag_v8 adiag_shift_in(adiag_v8 v, int8_t x)
{
#if defined(__aarch64__)
  adiag_v8 z = (adiag_v8){0};
  z[ADIAG_VL - 1] = x;
  return adiag_shift_pair(v, z);
#else
  return adiag_shift_pair(v, adiag_splat(x));
#endif
}

ALN_INLINE adiag_v8 adiag_loadu(const int8_t *p)
{
  adiag_v8 v;
  memcpy(&v, p, sizeof(v));
  return v;
}

ALN_INLINE void adiag_storeu(int8_t *p, adiag_v8 v)
{
  memcpy(p, &v, sizeof(v));
}

static inline uint8_t adiag_trace_code(score_t cur, score_t fa, score_t fb,
                                       score_t fm)
{
  if(fa == cur) return GAP_A;
  if(fb == cur) return GAP_B;
  if(fm == cur) return MATCH;
  return ALN_TRACE_NONE;
}

// Check whether table + scoring form an equivalence-class uniform scoring
// eligible for the 8-bit anti-diagonal Suzuki-Kasahara kernel.
static bool adiag8_eligible(const sub_table_t *t, const scoring_t *scoring,
                            int8_t eq_cls[64], int8_t *smax_out, int8_t *mm_out)
{
  const size_t n = t->n;
  if(n == 0 || n > 64) return false;
  if(scoring->gap_open > 0 || scoring->gap_extend >= 0) return false;

  int smax = INT_MIN, mm = INT_MIN;
  bool have_m = false, have_mm = false;
  for(size_t y = 0; y < n; y++) {
    for(size_t x = 0; x < n; x++) {
      const int sc = t->scores[y * n + x];
      if(t->is_match[y * n + x]) {
        if(!have_m) { smax = sc; have_m = true; }
        else if(sc != smax) return false;
      } else {
        if(!have_mm) { mm = sc; have_mm = true; }
        else if(sc != mm) return false;
      }
    }
  }
  if(!have_m) return false;
  if(!have_mm) mm = smax;

  // Verify is_match forms equivalence classes (symmetric, transitive, reflexive
  // on matched symbols; unmatched symbols get unique classes)
  int cls[64];
  for(size_t i = 0; i < n; i++) cls[i] = -1;
  int next_id = 0;
  for(size_t x = 0; x < n; x++) {
    if(cls[x] >= 0) continue;
    int id = next_id++;
    if(id >= 120) return false;
    cls[x] = id;
    for(size_t y = x + 1; y < n; y++) {
      if(t->is_match[y * n + x]) {
        if(cls[y] >= 0 && cls[y] != id) return false;
        cls[y] = id;
      }
    }
  }
  for(size_t y = 0; y < n; y++) {
    for(size_t x = 0; x < n; x++) {
      const bool same = (cls[x] == cls[y]);
      if(same != t->is_match[y * n + x]) return false;
    }
  }

  const long long P = -((long long)scoring->gap_open + scoring->gap_extend);
  const long long E = -(long long)scoring->gap_extend;
  if(P < 0 || E <= 0 || E > P) return false;
  if(smax < 0 || mm > smax) return false;
  const long long S = smax;
  const long long U = S + 2 * P;
  if(S > 127 || mm < -128) return false;
  if(U > 127 || S + 4 * P + E > 127) return false;
  if((long long)mm - U < -128) return false;

  for(size_t i = 0; i < n; i++) eq_cls[i] = (int8_t)cls[i];
  *smax_out = (int8_t)smax;
  *mm_out = (int8_t)mm;
  return true;
}

#if !defined(ALN_DISPATCH) && (defined(__GNUC__) || defined(__clang__))
__attribute__((noinline))
#endif
ALN_TARGET_CLONES
static void adiag_slab_score_only(const int8_t *ca_rev, const int8_t *cb,
                                  size_t W, size_t H,
                                  int8_t smax, int8_t mm, int8_t P, int8_t E,
                                  const int8_t *top_v, const int8_t *top_a,
                                  const int8_t *left_u, const int8_t *left_b,
                                  score_t bot_H_init, score_t right_H_init,
                                  int8_t *next_v, int8_t *next_a,
                                  score_t *bot_M, score_t *bot_A, score_t *bot_B,
                                  score_t *rcM, score_t *rcA, score_t *rcB)
{
  const adiag_v8 v_smax = adiag_splat(smax);
  const adiag_v8 v_mm = adiag_splat(mm);
  const adiag_v8 v_E = adiag_splat(E);
  const adiag_v8 v_negP = adiag_splat((int8_t)(-P));
  const size_t Hpad = (H + ADIAG_VL - 1) / ADIAG_VL * ADIAG_VL;

  int8_t u_buf[2][ADIAG_SLAB + ADIAG_VL + 2];
  int8_t v_buf[2][ADIAG_SLAB + ADIAG_VL + 2];
  int8_t a_buf[2][ADIAG_SLAB + ADIAG_VL + 2];
  int8_t b_buf[2][ADIAG_SLAB + ADIAG_VL + 2];
  memset(u_buf, 0, sizeof(u_buf));
  memset(v_buf, 0, sizeof(v_buf));
  memset(a_buf, (unsigned char)(int8_t)(-P), sizeof(a_buf));
  memset(b_buf, (unsigned char)(int8_t)(-P), sizeof(b_buf));

  score_t bot_H = bot_H_init;
  score_t right_H = right_H_init;
  const size_t nd = W + H - 1;
  const bool fast_reg = (bot_M == NULL && W > H &&
                         (H == ADIAG_VL || H == 2 * ADIAG_VL
#if defined(__aarch64__)
                          || H == 4 * ADIAG_VL
#endif
                         ));
  const size_t d_split = fast_reg ? H : nd;

  for(size_t d = 0; d < d_split; d++) {
    const int prv = (int)(d & 1);
    const int cur = prv ^ 1;
    const size_t a_off = ADIAG_SLAB + W - 1 - d;

    if(d < W) {
      v_buf[prv][0] = top_v[d];
      a_buf[prv][0] = top_a[d];
    } else {
      v_buf[prv][0] = 0;
      a_buf[prv][0] = (int8_t)(-P);
    }
    if(d < H) {
      u_buf[prv][d + 1] = left_u[d];
      b_buf[prv][d + 1] = left_b[d];
    }

    for(size_t r = 0; r < Hpad; r += ADIAG_VL) {
      const adiag_v8 vca = adiag_loadu(ca_rev + a_off + r);
      const adiag_v8 vcb = adiag_loadu(cb + r);
      const adiag_v8 eq = (vca == vcb);
      const adiag_v8 md = (eq & v_smax) | (~eq & v_mm);
      const adiag_v8 vv = adiag_loadu(v_buf[prv] + r);
      const adiag_v8 va = adiag_loadu(a_buf[prv] + r);
      const adiag_v8 vu = adiag_loadu(u_buf[prv] + r + 1);
      const adiag_v8 vb = adiag_loadu(b_buf[prv] + r + 1);
      const adiag_v8 ad = va + vv;
      const adiag_v8 bd = vb + vu;
      const adiag_v8 z = adiag_max(md, adiag_max(ad, bd));
      adiag_storeu(u_buf[cur] + r + 1, z - vv);
      adiag_storeu(v_buf[cur] + r + 1, z - vu);
      adiag_storeu(a_buf[cur] + r + 1, adiag_max(ad - z - v_E, v_negP));
      adiag_storeu(b_buf[cur] + r + 1, adiag_max(bd - z - v_E, v_negP));
    }

    if(d >= H - 1 && d - (H - 1) < W) {
      const size_t bx = d - (H - 1);
      const size_t r = H - 1;
      const int md = (ca_rev[a_off + r] == cb[r]) ? smax : mm;
      const int vv = v_buf[prv][r];
      const int vu = u_buf[prv][r + 1];
      const int ad = a_buf[prv][r] + vv;
      const int bd = b_buf[prv][r + 1] + vu;
      const int z = MAX3(md, ad, bd);
      bot_H += (score_t)(z - vu);
      next_v[bx] = (int8_t)(z - vu);
      next_a[bx] = a_buf[cur][r + 1];
      if(bot_M != NULL) {
        bot_M[bx] = bot_H + (score_t)(md - z);
        bot_A[bx] = bot_H + (score_t)(ad - z);
        bot_B[bx] = bot_H + (score_t)(bd - z);
      }
    }

    if(d >= W - 1 && d - (W - 1) < H) {
      const size_t rr = d - (W - 1);
      const int md = (ca_rev[a_off + rr] == cb[rr]) ? smax : mm;
      const int vv = v_buf[prv][rr];
      const int vu = u_buf[prv][rr + 1];
      const int ad = a_buf[prv][rr] + vv;
      const int bd = b_buf[prv][rr + 1] + vu;
      const int z = MAX3(md, ad, bd);
      right_H += (score_t)(z - vv);
      if(rcM != NULL) {
        rcM[rr] = right_H + (score_t)(md - z);
        rcA[rr] = right_H + (score_t)(ad - z);
        rcB[rr] = right_H + (score_t)(bd - z);
      }
    }
  }

  // Register-resident steady-state sweep for d in [H .. W - 2]: zero
  // stack-buffer loads/stores and zero store-to-load forwarding stalls.
  if(fast_reg) {
#define ADIAG_REG_STEP(k, vv_in, va_in) do { \
    const adiag_v8 vca_ = adiag_loadu(ca_rev + a_off + (k) * ADIAG_VL); \
    const adiag_v8 eq_ = (vca_ == vcb##k); \
    const adiag_v8 md_ = (eq_ & v_smax) | (~eq_ & v_mm); \
    const adiag_v8 ad_ = (va_in) + (vv_in); \
    const adiag_v8 bd_ = vb##k + vu##k; \
    const adiag_v8 z_ = adiag_max(md_, adiag_max(ad_, bd_)); \
    const adiag_v8 vu_old_ = vu##k; \
    vu##k = z_ - (vv_in); \
    vv##k = z_ - vu_old_; \
    va##k = adiag_max(ad_ - z_ - v_E, v_negP); \
    vb##k = adiag_max(bd_ - z_ - v_E, v_negP); \
  } while(0)

    const int p0 = (int)(H & 1);
    const int pe = (int)((W - 1) & 1);
    if(H == ADIAG_VL) {
      const adiag_v8 vcb0 = adiag_loadu(cb);
      adiag_v8 vu0 = adiag_loadu(u_buf[p0] + 1);
      adiag_v8 vv0 = adiag_loadu(v_buf[p0] + 1);
      adiag_v8 va0 = adiag_loadu(a_buf[p0] + 1);
      adiag_v8 vb0 = adiag_loadu(b_buf[p0] + 1);
      for(size_t d = H; d < W - 1; d++) {
        const size_t a_off = ADIAG_SLAB + W - 1 - d;
        const adiag_v8 vv0_in = adiag_shift_in(vv0, top_v[d]);
        const adiag_v8 va0_in = adiag_shift_in(va0, top_a[d]);
        ADIAG_REG_STEP(0, vv0_in, va0_in);
        next_v[d - (H - 1)] = vv0[ADIAG_VL - 1];
        next_a[d - (H - 1)] = va0[ADIAG_VL - 1];
      }
      adiag_storeu(u_buf[pe] + 1, vu0);
      adiag_storeu(v_buf[pe] + 1, vv0);
      adiag_storeu(a_buf[pe] + 1, va0);
      adiag_storeu(b_buf[pe] + 1, vb0);
    } else if(H == 2 * ADIAG_VL) {
      const adiag_v8 vcb0 = adiag_loadu(cb);
      const adiag_v8 vcb1 = adiag_loadu(cb + ADIAG_VL);
      adiag_v8 vu0 = adiag_loadu(u_buf[p0] + 1);
      adiag_v8 vu1 = adiag_loadu(u_buf[p0] + 1 + ADIAG_VL);
      adiag_v8 vv0 = adiag_loadu(v_buf[p0] + 1);
      adiag_v8 vv1 = adiag_loadu(v_buf[p0] + 1 + ADIAG_VL);
      adiag_v8 va0 = adiag_loadu(a_buf[p0] + 1);
      adiag_v8 va1 = adiag_loadu(a_buf[p0] + 1 + ADIAG_VL);
      adiag_v8 vb0 = adiag_loadu(b_buf[p0] + 1);
      adiag_v8 vb1 = adiag_loadu(b_buf[p0] + 1 + ADIAG_VL);
      for(size_t d = H; d < W - 1; d++) {
        const size_t a_off = ADIAG_SLAB + W - 1 - d;
        const adiag_v8 vv1_in = adiag_shift_pair(vv1, vv0);
        const adiag_v8 va1_in = adiag_shift_pair(va1, va0);
        const adiag_v8 vv0_in = adiag_shift_in(vv0, top_v[d]);
        const adiag_v8 va0_in = adiag_shift_in(va0, top_a[d]);
        ADIAG_REG_STEP(0, vv0_in, va0_in);
        ADIAG_REG_STEP(1, vv1_in, va1_in);
        next_v[d - (H - 1)] = vv1[ADIAG_VL - 1];
        next_a[d - (H - 1)] = va1[ADIAG_VL - 1];
      }
      adiag_storeu(u_buf[pe] + 1, vu0);
      adiag_storeu(u_buf[pe] + 1 + ADIAG_VL, vu1);
      adiag_storeu(v_buf[pe] + 1, vv0);
      adiag_storeu(v_buf[pe] + 1 + ADIAG_VL, vv1);
      adiag_storeu(a_buf[pe] + 1, va0);
      adiag_storeu(a_buf[pe] + 1 + ADIAG_VL, va1);
      adiag_storeu(b_buf[pe] + 1, vb0);
      adiag_storeu(b_buf[pe] + 1 + ADIAG_VL, vb1);
    }
#if defined(__aarch64__)
    else {
      const adiag_v8 vcb0 = adiag_loadu(cb);
      const adiag_v8 vcb1 = adiag_loadu(cb + ADIAG_VL);
      const adiag_v8 vcb2 = adiag_loadu(cb + 2 * ADIAG_VL);
      const adiag_v8 vcb3 = adiag_loadu(cb + 3 * ADIAG_VL);
      adiag_v8 vu0 = adiag_loadu(u_buf[p0] + 1);
      adiag_v8 vu1 = adiag_loadu(u_buf[p0] + 1 + ADIAG_VL);
      adiag_v8 vu2 = adiag_loadu(u_buf[p0] + 1 + 2 * ADIAG_VL);
      adiag_v8 vu3 = adiag_loadu(u_buf[p0] + 1 + 3 * ADIAG_VL);
      adiag_v8 vv0 = adiag_loadu(v_buf[p0] + 1);
      adiag_v8 vv1 = adiag_loadu(v_buf[p0] + 1 + ADIAG_VL);
      adiag_v8 vv2 = adiag_loadu(v_buf[p0] + 1 + 2 * ADIAG_VL);
      adiag_v8 vv3 = adiag_loadu(v_buf[p0] + 1 + 3 * ADIAG_VL);
      adiag_v8 va0 = adiag_loadu(a_buf[p0] + 1);
      adiag_v8 va1 = adiag_loadu(a_buf[p0] + 1 + ADIAG_VL);
      adiag_v8 va2 = adiag_loadu(a_buf[p0] + 1 + 2 * ADIAG_VL);
      adiag_v8 va3 = adiag_loadu(a_buf[p0] + 1 + 3 * ADIAG_VL);
      adiag_v8 vb0 = adiag_loadu(b_buf[p0] + 1);
      adiag_v8 vb1 = adiag_loadu(b_buf[p0] + 1 + ADIAG_VL);
      adiag_v8 vb2 = adiag_loadu(b_buf[p0] + 1 + 2 * ADIAG_VL);
      adiag_v8 vb3 = adiag_loadu(b_buf[p0] + 1 + 3 * ADIAG_VL);
      for(size_t d = H; d < W - 1; d++) {
        const size_t a_off = ADIAG_SLAB + W - 1 - d;
        const adiag_v8 vv3_in = adiag_shift_pair(vv3, vv2);
        const adiag_v8 va3_in = adiag_shift_pair(va3, va2);
        const adiag_v8 vv2_in = adiag_shift_pair(vv2, vv1);
        const adiag_v8 va2_in = adiag_shift_pair(va2, va1);
        const adiag_v8 vv1_in = adiag_shift_pair(vv1, vv0);
        const adiag_v8 va1_in = adiag_shift_pair(va1, va0);
        const adiag_v8 vv0_in = adiag_shift_in(vv0, top_v[d]);
        const adiag_v8 va0_in = adiag_shift_in(va0, top_a[d]);
        ADIAG_REG_STEP(0, vv0_in, va0_in);
        ADIAG_REG_STEP(1, vv1_in, va1_in);
        ADIAG_REG_STEP(2, vv2_in, va2_in);
        ADIAG_REG_STEP(3, vv3_in, va3_in);
        next_v[d - (H - 1)] = vv3[ADIAG_VL - 1];
        next_a[d - (H - 1)] = va3[ADIAG_VL - 1];
      }
      adiag_storeu(u_buf[pe] + 1, vu0);
      adiag_storeu(u_buf[pe] + 1 + ADIAG_VL, vu1);
      adiag_storeu(u_buf[pe] + 1 + 2 * ADIAG_VL, vu2);
      adiag_storeu(u_buf[pe] + 1 + 3 * ADIAG_VL, vu3);
      adiag_storeu(v_buf[pe] + 1, vv0);
      adiag_storeu(v_buf[pe] + 1 + ADIAG_VL, vv1);
      adiag_storeu(v_buf[pe] + 1 + 2 * ADIAG_VL, vv2);
      adiag_storeu(v_buf[pe] + 1 + 3 * ADIAG_VL, vv3);
      adiag_storeu(a_buf[pe] + 1, va0);
      adiag_storeu(a_buf[pe] + 1 + ADIAG_VL, va1);
      adiag_storeu(a_buf[pe] + 1 + 2 * ADIAG_VL, va2);
      adiag_storeu(a_buf[pe] + 1 + 3 * ADIAG_VL, va3);
      adiag_storeu(b_buf[pe] + 1, vb0);
      adiag_storeu(b_buf[pe] + 1 + ADIAG_VL, vb1);
      adiag_storeu(b_buf[pe] + 1 + 2 * ADIAG_VL, vb2);
      adiag_storeu(b_buf[pe] + 1 + 3 * ADIAG_VL, vb3);
    }
#endif
#undef ADIAG_REG_STEP

    // Epilogue: d in [W - 1 .. nd - 1]
    for(size_t d = W - 1; d < nd; d++) {
      const int prv = (int)(d & 1);
      const int cur = prv ^ 1;
      const size_t a_off = ADIAG_SLAB + W - 1 - d;

      if(d < W) {
        v_buf[prv][0] = top_v[d];
        a_buf[prv][0] = top_a[d];
      } else {
        v_buf[prv][0] = 0;
        a_buf[prv][0] = (int8_t)(-P);
      }

      for(size_t r = 0; r < Hpad; r += ADIAG_VL) {
        const adiag_v8 vca = adiag_loadu(ca_rev + a_off + r);
        const adiag_v8 vcb = adiag_loadu(cb + r);
        const adiag_v8 eq = (vca == vcb);
        const adiag_v8 md = (eq & v_smax) | (~eq & v_mm);
        const adiag_v8 vv = adiag_loadu(v_buf[prv] + r);
        const adiag_v8 va = adiag_loadu(a_buf[prv] + r);
        const adiag_v8 vu = adiag_loadu(u_buf[prv] + r + 1);
        const adiag_v8 vb = adiag_loadu(b_buf[prv] + r + 1);
        const adiag_v8 ad = va + vv;
        const adiag_v8 bd = vb + vu;
        const adiag_v8 z = adiag_max(md, adiag_max(ad, bd));
        adiag_storeu(u_buf[cur] + r + 1, z - vv);
        adiag_storeu(v_buf[cur] + r + 1, z - vu);
        adiag_storeu(a_buf[cur] + r + 1, adiag_max(ad - z - v_E, v_negP));
        adiag_storeu(b_buf[cur] + r + 1, adiag_max(bd - z - v_E, v_negP));
      }

      if(d >= H - 1 && d - (H - 1) < W) {
        const size_t bx = d - (H - 1);
        const size_t r = H - 1;
        const int md = (ca_rev[a_off + r] == cb[r]) ? smax : mm;
        const int vv = v_buf[prv][r];
        const int vu = u_buf[prv][r + 1];
        const int ad = a_buf[prv][r] + vv;
        const int bd = b_buf[prv][r + 1] + vu;
        const int z = MAX3(md, ad, bd);
        next_v[bx] = (int8_t)(z - vu);
        next_a[bx] = a_buf[cur][r + 1];
      }

      const size_t rr = d - (W - 1);
      const int md = (ca_rev[a_off + rr] == cb[rr]) ? smax : mm;
      const int vv = v_buf[prv][rr];
      const int vu = u_buf[prv][rr + 1];
      const int ad = a_buf[prv][rr] + vv;
      const int bd = b_buf[prv][rr + 1] + vu;
      const int z = MAX3(md, ad, bd);
      right_H += (score_t)(z - vv);
      if(rcM != NULL) {
        rcM[rr] = right_H + (score_t)(md - z);
        rcA[rr] = right_H + (score_t)(ad - z);
        rcB[rr] = right_H + (score_t)(bd - z);
      }
    }
  }
}

#if !defined(ALN_DISPATCH) && (defined(__GNUC__) || defined(__clang__))
__attribute__((noinline))
#endif
ALN_TARGET_CLONES
static void adiag_slab_trace(const int8_t *ca_rev, const int8_t *cb,
                             size_t W, size_t H,
                             int8_t smax, int8_t mm, int8_t P, int8_t E,
                             const int8_t *top_v, const int8_t *top_a,
                             const int8_t *top_bp, const int8_t *top_ap,
                             const int8_t *left_u, const int8_t *left_b,
                             const int8_t *left_bp, const int8_t *left_bpr,
                             int8_t corner_bp,
                             score_t bot_H_init, score_t right_H_init,
                             int8_t *next_v, int8_t *next_a,
                             int8_t *next_bp, int8_t *next_ap,
                             score_t *bot_M, score_t *bot_A, score_t *bot_B,
                             score_t *rcM, score_t *rcA, score_t *rcB,
                             uint8_t *trace, const ptrdiff_t *trace_rows,
                             size_t sy0, size_t c0)
{
  const adiag_v8 v_smax = adiag_splat(smax);
  const adiag_v8 v_mm = adiag_splat(mm);
  const adiag_v8 v_E = adiag_splat(E);
  const adiag_v8 v_negP = adiag_splat((int8_t)(-P));
  const adiag_v8 v_cA = adiag_splat(GAP_A);
  const adiag_v8 v_cB = adiag_splat(GAP_B);
  const adiag_v8 v_cM = adiag_splat(MATCH);
  const size_t Hpad = (H + ADIAG_VL - 1) / ADIAG_VL * ADIAG_VL;

  int8_t u_buf[2][ADIAG_SLAB + ADIAG_VL + 2];
  int8_t v_buf[2][ADIAG_SLAB + ADIAG_VL + 2];
  int8_t a_buf[2][ADIAG_SLAB + ADIAG_VL + 2];
  int8_t b_buf[2][ADIAG_SLAB + ADIAG_VL + 2];
  int8_t bp_buf[3][ADIAG_SLAB + ADIAG_VL + 2];
  int8_t ap_buf[2][ADIAG_SLAB + ADIAG_VL + 2];
  int8_t bpr_buf[2][ADIAG_SLAB + ADIAG_VL + 2];
  int8_t tb_out[ADIAG_SLAB + ADIAG_VL];

  memset(u_buf, 0, sizeof(u_buf));
  memset(v_buf, 0, sizeof(v_buf));
  memset(a_buf, (unsigned char)(int8_t)(-P), sizeof(a_buf));
  memset(b_buf, (unsigned char)(int8_t)(-P), sizeof(b_buf));
  memset(bp_buf, MATCH, sizeof(bp_buf));
  memset(ap_buf, GAP_A, sizeof(ap_buf));
  memset(bpr_buf, GAP_B, sizeof(bpr_buf));

  score_t bot_H = bot_H_init;
  score_t right_H = right_H_init;
  const size_t nd = W + H - 1;

  for(size_t d = 0; d < nd; d++) {
    const int prv = (int)(d & 1);
    const int cur = prv ^ 1;
    const int b0 = (int)(d % 3);
    const int b2 = (int)((d + 1) % 3);
    const size_t a_off = ADIAG_SLAB + W - 1 - d;

    if(d < W) {
      v_buf[prv][0] = top_v[d];
      a_buf[prv][0] = top_a[d];
      ap_buf[prv][0] = top_ap[d];
    } else {
      v_buf[prv][0] = 0;
      a_buf[prv][0] = (int8_t)(-P);
      ap_buf[prv][0] = GAP_A;
    }
    bp_buf[b2][0] = (d == 0) ? corner_bp
                             : ((d - 1 < W) ? top_bp[d - 1] : MATCH);
    if(d < H) {
      u_buf[prv][d + 1] = left_u[d];
      b_buf[prv][d + 1] = left_b[d];
      bpr_buf[prv][d + 1] = left_bpr[d];
    }
    if(d >= 1 && d < H) {
      bp_buf[b2][d] = left_bp[d - 1];
    }

    for(size_t r = 0; r < Hpad; r += ADIAG_VL) {
      const adiag_v8 mp = adiag_loadu(bp_buf[b2] + r);
      const adiag_v8 ap = adiag_loadu(ap_buf[prv] + r);
      const adiag_v8 bpr = adiag_loadu(bpr_buf[prv] + r + 1);
      adiag_storeu(tb_out + r, mp | (ap << 2) | (bpr << 4));

      const adiag_v8 vca = adiag_loadu(ca_rev + a_off + r);
      const adiag_v8 vcb = adiag_loadu(cb + r);
      const adiag_v8 eq = (vca == vcb);
      const adiag_v8 md = (eq & v_smax) | (~eq & v_mm);
      const adiag_v8 vv = adiag_loadu(v_buf[prv] + r);
      const adiag_v8 va = adiag_loadu(a_buf[prv] + r);
      const adiag_v8 vu = adiag_loadu(u_buf[prv] + r + 1);
      const adiag_v8 vb = adiag_loadu(b_buf[prv] + r + 1);
      const adiag_v8 ad = va + vv;
      const adiag_v8 bd = vb + vu;
      const adiag_v8 z = adiag_max(md, adiag_max(ad, bd));
      adiag_storeu(u_buf[cur] + r + 1, z - vv);
      adiag_storeu(v_buf[cur] + r + 1, z - vu);

      const adiag_v8 asub = ad - z - v_E;
      const adiag_v8 bsub = bd - z - v_E;
      adiag_storeu(a_buf[cur] + r + 1, adiag_max(asub, v_negP));
      adiag_storeu(b_buf[cur] + r + 1, adiag_max(bsub, v_negP));

      const adiag_v8 a_eq = (ad == z);
      const adiag_v8 b_eq = (bd == z);
      const adiag_v8 bp = (a_eq & v_cA) |
                          (~a_eq & ((b_eq & v_cB) | (~b_eq & v_cM)));
      const adiag_v8 a_ext = (asub >= v_negP);
      const adiag_v8 ap_n = (a_ext & v_cA) | (~a_ext & bp);
      const adiag_v8 b_gt = (bsub > v_negP);
      const adiag_v8 b_eqp = (bsub == v_negP);
      const adiag_v8 bpr_n =
        (b_gt & v_cB) |
        (~b_gt & ((a_eq & v_cA) |
                  (~a_eq & ((b_eqp & v_cB) | (~b_eqp & v_cM)))));
      adiag_storeu(bp_buf[b0] + r + 1, bp);
      adiag_storeu(ap_buf[cur] + r + 1, ap_n);
      adiag_storeu(bpr_buf[cur] + r + 1, bpr_n);
    }

    const size_t r_lo = d >= W ? d - W + 1 : 0;
    const size_t r_hi = MIN2(d, H - 1);
    for(size_t r = r_lo; r <= r_hi; r++) {
      const size_t x = d - r;
      trace[(size_t)(trace_rows[sy0 + r] + (ptrdiff_t)(c0 + 1 + x))] =
        (uint8_t)tb_out[r];
    }

    if(d >= H - 1 && d - (H - 1) < W) {
      const size_t bx = d - (H - 1);
      const size_t r = H - 1;
      const int md = (ca_rev[a_off + r] == cb[r]) ? smax : mm;
      const int vv = v_buf[prv][r];
      const int vu = u_buf[prv][r + 1];
      const int ad = a_buf[prv][r] + vv;
      const int bd = b_buf[prv][r + 1] + vu;
      const int z = MAX3(md, ad, bd);
      bot_H += (score_t)(z - vu);
      next_v[bx] = (int8_t)(z - vu);
      next_a[bx] = a_buf[cur][r + 1];
      next_bp[bx] = bp_buf[b0][r + 1];
      next_ap[bx] = ap_buf[cur][r + 1];
      if(bot_M != NULL) {
        bot_M[bx] = bot_H + (score_t)(md - z);
        bot_A[bx] = bot_H + (score_t)(ad - z);
        bot_B[bx] = bot_H + (score_t)(bd - z);
      }
    }

    if(d >= W - 1 && d - (W - 1) < H) {
      const size_t rr = d - (W - 1);
      const int md = (ca_rev[a_off + rr] == cb[rr]) ? smax : mm;
      const int vv = v_buf[prv][rr];
      const int vu = u_buf[prv][rr + 1];
      const int ad = a_buf[prv][rr] + vv;
      const int bd = b_buf[prv][rr + 1] + vu;
      const int z = MAX3(md, ad, bd);
      right_H += (score_t)(z - vv);
      if(rcM != NULL) {
        rcM[rr] = right_H + (score_t)(md - z);
        rcA[rr] = right_H + (score_t)(ad - z);
        rcB[rr] = right_H + (score_t)(bd - z);
      }
    }
  }
}

static bool alignment_adiag_fill_8(alignment_block_t *p)
{
  if(!p->band || p->width == 0 || p->y1 < p->y0) return false;
  if(!p->score_only && (p->trace == NULL || p->trace_rows == NULL)) return false;

  const sub_table_t *table = p->table;
  const scoring_t *scoring = p->aligner->scoring;
  int8_t eq_cls[64];
  int8_t smax = 0, mm = 0;
  if(!adiag8_eligible(table, scoring, eq_cls, &smax, &mm)) return false;

  const size_t W = p->width;
  const int8_t P = (int8_t)(-(scoring->gap_open + scoring->gap_extend));
  const int8_t E = (int8_t)(-scoring->gap_extend);
  const long long open = (long long)scoring->gap_open + scoring->gap_extend;
  const long long ext = (long long)scoring->gap_extend;
  const size_t c0 = p->c0, r0_c0 = p->r0_c0, ls = p->lstride, ly0 = p->ly0;
  const bool need_trace = !p->score_only;
  const size_t slab_h = (p->left_done != NULL || p->done != NULL)
                        ? MIN2((size_t)ADIAG_SLAB, MAX2((size_t)ADIAG_VL, (size_t)32))
                        : (size_t)ADIAG_SLAB;

  // Allocate reversed encoded A + two top-boundary ping-pong rows
  const size_t ca_sz = W + 2 * ADIAG_SLAB + ADIAG_VL;
  const size_t top_arrays = need_trace ? 8 : 4;
  int8_t *buf = aln_malloc(ca_sz + top_arrays * W);
  if(buf == NULL) {
    atomic_store_explicit(p->nomem, true, memory_order_relaxed);
    atomic_store_explicit(p->stop, true, memory_order_relaxed);
    return true;
  }
  int8_t *ca_rev = buf;
  int8_t *top_v = ca_rev + ca_sz;
  int8_t *top_a = top_v + W;
  int8_t *nxt_v = top_a + W;
  int8_t *nxt_a = nxt_v + W;
  int8_t *top_bp = need_trace ? (nxt_a + W) : NULL;
  int8_t *top_ap = need_trace ? (top_bp + W) : NULL;
  int8_t *nxt_bp = need_trace ? (top_ap + W) : NULL;
  int8_t *nxt_ap = need_trace ? (nxt_bp + W) : NULL;

  memset(ca_rev, (unsigned char)0xFF, ca_sz);
  const char *seq_a = p->aligner->seq_a + c0;
  for(size_t x = 0; x < W; x++)
    ca_rev[ADIAG_SLAB + W - 1 - x] = eq_cls[table->code[(unsigned char)seq_a[x]]];

  // Corner cell (c0, y0 - 1): for block 0 read from lc, for pipelined blocks
  // read directly from read-only r0 (identical to left block's rc[0], race-free)
  score_t lcM0, lcA0, lcB0;
  if(p->left_done == NULL) {
    const size_t lc_off0 = (p->y0 - 1 - ly0) * ls;
    lcM0 = p->lc[MATCH][lc_off0];
    lcA0 = p->lc[GAP_A][lc_off0];
    lcB0 = p->lc[GAP_B][lc_off0];
  } else {
    const size_t rx0 = c0 - r0_c0;
    lcM0 = p->r0[MATCH][rx0];
    lcA0 = p->r0[GAP_A][rx0];
    lcB0 = p->r0[GAP_B][rx0];
  }
  score_t prev_H = MAX3(lcM0, lcA0, lcB0);
  int8_t corner_bp = need_trace
    ? (int8_t)adiag_trace_code(prev_H, lcA0, lcB0, lcM0) : 0;

  // Initialize top row (y0 - 1) from exact 3-state r0
  score_t top_H_last = prev_H;
  for(size_t x = 0; x < W; x++) {
    const size_t rx = c0 + 1 + x - r0_c0;
    const score_t rM = p->r0[MATCH][rx];
    const score_t rA = p->r0[GAP_A][rx];
    const score_t rB = p->r0[GAP_B][rx];
    const score_t H = MAX3(rM, rA, rB);
    top_v[x] = (int8_t)(H - prev_H);
    const long long a_ext = (long long)rA - (long long)H - E;
    top_a[x] = (int8_t)(a_ext > -(long long)P ? a_ext : -(long long)P);
    if(need_trace) {
      top_bp[x] = (int8_t)adiag_trace_code(H, rA, rB, rM);
      const long long fa = (long long)rA + ext;
      const long long fb = (long long)rB + open;
      const long long fm = (long long)rM + open;
      const long long cA = MAX3(fa, fb, fm);
      top_ap[x] = (int8_t)(fa == cA ? GAP_A : (fb == cA ? GAP_B : MATCH));
    }
    prev_H = H;
    top_H_last = H;
  }

  // Export corner to rc[0] (row y0 - 1)
  if(p->rc[MATCH] != NULL) {
    const size_t rx = c0 + W - r0_c0;
    const size_t rci = (p->y0 - 1) - p->rc_y0;
    p->rc[MATCH][rci] = p->r0[MATCH][rx];
    p->rc[GAP_A][rci] = p->r0[GAP_A][rx];
    p->rc[GAP_B][rci] = p->r0[GAP_B][rx];
  }

  score_t lc_prev_H = MAX3(lcM0, lcA0, lcB0);
  const char *seq_b = p->aligner->seq_b;
  size_t left_seen = 0;

  for(size_t sy0 = p->y0; sy0 <= p->y1; sy0 += slab_h) {
    if(atomic_load_explicit(p->stop, memory_order_relaxed)) break;
    const size_t sy1 = MIN2(p->y1, sy0 + slab_h - 1);
    const size_t H = sy1 - sy0 + 1;

    if(p->left_done != NULL &&
       !alignment_wait_row(p->left_done, sy1, p->stop, &left_seen))
      break;

    int8_t cb[ADIAG_SLAB + ADIAG_VL];
    int8_t left_u[ADIAG_SLAB], left_b[ADIAG_SLAB];
    int8_t left_bp[ADIAG_SLAB], left_bpr[ADIAG_SLAB];
    memset(cb, (unsigned char)0xFE, sizeof(cb));

    for(size_t r = 0; r < H; r++) {
      const size_t y = sy0 + r;
      cb[r] = eq_cls[table->code[(unsigned char)seq_b[y - 1]]];
      const size_t loff = (y - ly0) * ls;
      const score_t lM = p->lc[MATCH][loff];
      const score_t lA = p->lc[GAP_A][loff];
      const score_t lB = p->lc[GAP_B][loff];
      const score_t lH = MAX3(lM, lA, lB);
      left_u[r] = (int8_t)(lH - lc_prev_H);
      const long long b_ext = (long long)lB - (long long)lH - E;
      left_b[r] = (int8_t)(b_ext > -(long long)P ? b_ext : -(long long)P);
      if(need_trace) {
        left_bp[r] = (int8_t)adiag_trace_code(lH, lA, lB, lM);
        const long long fa = (long long)lA + open;
        const long long fb = (long long)lB + ext;
        const long long fm = (long long)lM + open;
        const long long cB = MAX3(fa, fb, fm);
        left_bpr[r] = (int8_t)(fa == cB ? GAP_A : (fb == cB ? GAP_B : MATCH));
      }
      lc_prev_H = lH;
    }

    const bool is_last = (sy1 == p->y1);
    score_t *bot_M = (is_last && p->lastrow[MATCH] != NULL)
                     ? p->lastrow[MATCH] + c0 + 1 : NULL;
    score_t *bot_A = (is_last && p->lastrow[GAP_A] != NULL)
                     ? p->lastrow[GAP_A] + c0 + 1 : NULL;
    score_t *bot_B = (is_last && p->lastrow[GAP_B] != NULL)
                     ? p->lastrow[GAP_B] + c0 + 1 : NULL;
    score_t *rcM = p->rc[MATCH] != NULL ? p->rc[MATCH] + (sy0 - p->rc_y0) : NULL;
    score_t *rcA = p->rc[GAP_A] != NULL ? p->rc[GAP_A] + (sy0 - p->rc_y0) : NULL;
    score_t *rcB = p->rc[GAP_B] != NULL ? p->rc[GAP_B] + (sy0 - p->rc_y0) : NULL;

    if(!need_trace) {
      adiag_slab_score_only(ca_rev, cb, W, H, smax, mm, P, E,
                            top_v, top_a, left_u, left_b,
                            lc_prev_H, top_H_last,
                            nxt_v, nxt_a, bot_M, bot_A, bot_B, rcM, rcA, rcB);
    } else {
      adiag_slab_trace(ca_rev, cb, W, H, smax, mm, P, E,
                       top_v, top_a, top_bp, top_ap,
                       left_u, left_b, left_bp, left_bpr, corner_bp,
                       lc_prev_H, top_H_last,
                       nxt_v, nxt_a, nxt_bp, nxt_ap,
                       bot_M, bot_A, bot_B, rcM, rcA, rcB,
                       p->trace, p->trace_rows, sy0, c0);
      corner_bp = left_bp[H - 1];
      int8_t *tb_tmp = top_bp; top_bp = nxt_bp; nxt_bp = tb_tmp;
      tb_tmp = top_ap; top_ap = nxt_ap; nxt_ap = tb_tmp;
    }

    if(rcM != NULL) top_H_last = MAX3(rcM[H - 1], rcA[H - 1], rcB[H - 1]);
    else if(bot_M != NULL) top_H_last = MAX3(bot_M[W - 1], bot_A[W - 1], bot_B[W - 1]);
    else {
      // Advance top_H_last across bottom row when neither rc nor lastrow is requested
      score_t h_end = lc_prev_H;
      for(size_t x = 0; x < W; x++) h_end += nxt_v[x];
      top_H_last = h_end;
    }

    int8_t *tmp = top_v; top_v = nxt_v; nxt_v = tmp;
    tmp = top_a; top_a = nxt_a; nxt_a = tmp;

    if(p->done != NULL) aln_publish_row(p->done, sy1);
  }

  free(buf);
  return true;
}
