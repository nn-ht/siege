/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
#include "siege.h"
// Three overlapping repetitions for the first 114 generated symbols.
// Indices in this file are one-based except for the source string.
static bool smallTop;
// Shorter layouts put the two contributions to an
// output in different columns. The 198-word layout aligns them.
#ifdef SIEVE
#define DIRECT
#define SHIFTED
/* The two 184-word searches use different suffix boundaries. */
static int E;
static bool short_trials;
enum { N = 184, F = 112, S = 134, P = S - 6, Q = S + 6, minMass = 66 };
#elif defined(DIRECT)
#define SHIFTED
enum { N = 186, F = 82, E = 166, S = 102, P = S - 6, Q = S + 6, minMass = 66 };
#elif defined(SLIM)
#define SHIFTED
enum { N = 190, F = 74, E = 156, S = 80, P = S - 6, Q = S + 6, minMass = 66 };
#elif defined(SHIFTED)
enum { N = 192, F = 80, E = 168, S = 122, P = S - 6, Q = S + 6, minMass = 66 };
#else
enum { N = 198, F = 60, E = 170, S = 98, P = 92, Q = 104, minMass = 51 };
#endif
enum {
  D = 396 - 2 * N,
  R = 624 - 3 * N,
  distanceAB = 2 * N,
  axisBudget = 10000000
};

typedef struct {
  U d, e, h;
} Change;
static Change variants[200][16];
static U sizes[200];
static U basekey[200], last;
static inline int want(int j) {
  return j >= (int)length * 2 ? -1 : symbol(src[j / 2]);
}
static inline bool out(int j, U x, U y, U w) {
  return want(j) < 0 || inside(twist(x, y) ^ w, want(j));
}

#ifdef SHIFTED
static bool start(void) {
  a[0] = z[0];
  for (int j = N; j <= 3 * N; j += N) {
    a[j] = rnd();
    b[j] = rnd();
    b[j - 1] = back(b[j], j, a[j]);
  }
  b[1] = last = rnd();
  b[0] = H;
  for (int i = 1; i <= R + 1; i++) {
    for (int t = 0;; t++) {
      if (!(t & 0x3ffff))
        poll_time();
      if (t == 3000000)
        return false;
      k[i] = i == R ? last - mix(a[623], 624) : rnd();
      for (int j = i; j < 624; j += N) {
        a[j] = mix(a[j - 1], j) + k[i];
        if (j == 1)
          z[624] = a[1];
        else
          b[j] = step(b[j - 1], j, a[j]);
      }
      if (i % 2 == 0)
        break;
      if (i == D - 1 && !out(N - 1, back(b[N - 1], N - 1, revA(a[N], N, N)),
                             b[N - 1], b[3 * N + i]))
        continue;
      if (i > D + 1 && !out(i - D, b[i - D - 1], b[i - D], b[2 * N + i]))
        continue;
      if (i > D && i < R &&
          !out(N + i - D, b[N + i - D - 1], b[N + i - D], b[3 * N + i]))
        continue;
      if (i == R - 1 && !out(1, H, step(b[623], 1, last), b[397]))
        continue;
      break;
    }
  }
  return true;
}
static bool highcheck(int j, U y) {
  return out(j - D, b[j - D - 1], b[j - D], y);
}
static bool lowcheck(int j, U x, U y) { return out(j, x, y, b[j + 396]); }
#else
// Bootstrap the wrapped region. Positions 1..29 control up to two
// symbols apiece and position 30 closes A[624].
static bool start(void) {
  a[0] = z[0];
  for (int j = N; j <= 3 * N; j += N)
    a[j] = rnd(), b[j] = rnd();
  if (!smallTop) {
    while (!out(197, 0, back(b[198], 198, a[198]), back(b[594], 594, a[594])) &&
           !out(197, H, back(b[198], 198, a[198]), back(b[594], 594, a[594])))
      b[594] = rnd();
  } else
    while (!out(197,
                back(back(b[198], 198, a[198]), 197, revA(a[198], 198, 198)),
                back(b[198], 198, a[198]), back(b[594], 594, a[594])))
      b[594] = rnd();
  b[1] = last = rnd();
  for (int i = 1; i <= 29; i++) {
    for (int t = 0;; t++) {
      if (!(t & 0x3ffff))
        poll_time();
      if (t == 300000)
        return false;
      k[i] = rnd();
      for (int j = i; j < 624; j += N) {
        a[j] = mix(a[j - 1], j) + k[i];
        if (j == 1)
          z[624] = a[1];
        else
          b[j] = step(b[j - 1], j, a[j]);
      }
      if (!(i & 1))
        break;
      if (i > 1 && !out(i, b[i - 1], b[i], b[i + 396]))
        continue;
      if (!out(i + N, b[i + N - 1], b[i + N], b[i + 594]))
        continue;
      if (i == 29 && !out(1, H, step(b[623], 1, last), b[397]))
        continue;
      break;
    }
  }
  k[30] = last - mix(a[623], 624);
  for (int j = 30; j < 624; j += N)
    a[j] = mix(a[j - 1], j) + k[30], b[j] = step(b[j - 1], j, a[j]);
  for (int trial = 0;; trial++) {
    if (trial == 20000)
      return false;
    k[31] = rnd();
    for (int j = 31; j < 624; j += N)
      a[j] = mix(a[j - 1], j) + k[31], b[j] = step(b[j - 1], j, a[j]);
    if (out(31, b[30], b[31], b[427]))
      break;
  }
  for (int j = N; j <= 3 * N; j += N)
    b[j - 1] = back(b[j], j, a[j]);
  return true;
}
#endif
// x=A[i], y=A[i+1], p=B[i], q=B[i+1].  Vary the two inputs while
// holding q fixed. The following column then cancels each A difference.
#ifdef SIEVE
/* A displacement in the high byte that keeps a word in its original
   quadrant does not disturb the low 24 product bits. Index the allowed
   positive and negative shifts by the high six bits within that quadrant. */
typedef struct {
  L up, down;
} Allowed;
static Allowed byte_filter[64][64][64];
static void buildsieve(void) {
  for (int x = 0; x < 64; x++)
    for (int p = 0; p < 64; p++)
      for (int g0 = 0; g0 < 64; g0++) {
        Allowed m = {0, 0};
        for (int y = 0; y < 64; y++) {
          int u = (y ^ x ^ p) - p;
          if (((g0 + 101 * u) & 255) >= 64)
            continue;
          if (y > x)
            m.up |= UINT64_C(1) << (y - x);
          if (y < x)
            m.down |= UINT64_C(1) << (x - y);
        }
        byte_filter[x][p][g0] = m;
      }
}
static inline Allowed valid(U x, U p, U v) {
  return byte_filter[(x >> 24) & 63][(p >> 24) & 63][(v >> 24) & 63];
}
static inline int choices(bool keep, int i, U v, Change *buf, int shift) {
  (void)shift;
  int r = i + 2 * N;
  U x = a[i], X = a[r], y = a[i + 1], Y = a[r + 1], p = b[i], pp = b[r];
  if (((p + i) >> 24) != (p >> 24) || ((pp + r) >> 24) != (pp >> 24))
    return 0;
  U gx = g(p), gx2 = g(pp);
  Allowed u = valid(x, p, gx), t = valid(X, pp, gx2);
  int count = 0;
  for (int s = 0; s < 2; s++) {
    L m = s ? u.down & t.down : u.up & t.up;
    while (m) {
      U bit = (m & UINT32_MAX) ? ctz((U)m) : 32 + ctz((U)(m >> 32));
      m &= m - 1;
      U d = (s ? 0u - bit : bit) << 24;
      U a0 = x + d, a2 = X + d, b0 = p ^ x ^ a0, b2 = pp ^ X ^ a2;
      U y0 = y ^ gx ^ g(b0), y2 = Y ^ gx2 ^ g(b2);
      U e = y0 - mix(a0, i + 1) - v;
      if (y2 - mix(a2, r + 1) - v != e)
        continue;
      U h = mix(y, i + 2) - mix(y0, i + 2);
      if (mix(Y, r + 2) - mix(y2, r + 2) != h)
        continue;
      if (keep) {
        int j = i + N;
        U y1 = mix(a[j] + d, j + 1) + v + e;
        if (mix(a[j + 1], j + 2) - mix(y1, j + 2) != h)
          continue;
      }
      buf[++count] = (Change){d, e, h};
      if (count == 15)
        return count;
    }
  }
  return count;
}
#else
static inline int choices(bool keep, int i, U v, Change *buf, int shift) {
  int r = i + 2 * N;
  U x = a[i], y = a[i + 1], X = a[r], Y = a[r + 1], p = b[i], pp = b[r];
  U py = (p + i) ^ x, py2 = (pp + r) ^ X;
  U za = mix(y, i + 2), za2 = mix(Y, r + 2);
  U gx = g(p), gx2 = g(pp);
  int count = 0;
  U dx = 1u << shift;
  for (U blk = 0; blk < (1u << (32 - shift)); blk += 64) {
    U passing[64], hit = 0;
    for (int l = 0; l < 64; l++) {
      U d = (blk + l) * dx;
      U a0 = x + d, b0 = (a0 ^ py) - i;
      U a2 = X + d, b2 = (a2 ^ py2) - r;
      U y0 = y ^ gx ^ g(b0), y2 = Y ^ gx2 ^ g(b2);
      U e = y0 - mix(a0, i + 1) - v;
      U h = za - mix(y0, i + 2);
      /* Integer masks keep all four tests available for vectorization. */
      U good = (U)(((b0 ^ p) & H) == 0) & (U)(y2 - mix(a2, r + 1) - v == e) &
               (U)(za2 - mix(y2, r + 2) == h) & (U)(d != 0);
      passing[l] = good;
      hit |= good;
    }
    if (!hit)
      continue;
    for (int l = 0; l < 64; l++)
      if (passing[l]) {
        U d = (blk + l) * dx, a0 = x + d, b0 = (a0 ^ py) - i,
          y0 = y ^ gx ^ g(b0);
        U e = y0 - mix(a0, i + 1) - v, h = za - mix(y0, i + 2);
        if (keep) {
          int t = i + N;
          U y1 = mix(a[t] + d, t + 1) + v + e;
          if (mix(a[t + 1], t + 2) - mix(y1, t + 2) != h)
            continue;
        }
        buf[++count] = (Change){d, e, h};
        if (count == 15)
          return count;
      }
  }
  return count;
}
#endif
#ifdef DIRECT
/* The top byte of the tempered word is a linear map of either
   contribution. Compute right inverses once. A correction can then
   force a sample into a valid byte without rejecting 95 in 96 trials. */
static U corr[2][256];
static void corrections(void) {
  for (int side = 0; side < 2; side++) {
    U masks[8] = {0}, vectors[8] = {0};
    for (int bit = 0; bit < 32; bit++) {
      U v = 1u << bit, t = temp(side ? twist(0, v) : v) >> 24;
      while (t) {
        int i = msb(t);
        if (!masks[i]) {
          masks[i] = t;
          vectors[i] = v;
          break;
        }
        v ^= vectors[i];
        t ^= masks[i];
      }
    }
    for (U j = 1; j < 256; j++) {
      int i = msb(j);
      assert(masks[i]);
      corr[side][j] = vectors[i] ^ corr[side][j ^ masks[i]];
    }
  }
}
#endif
static int makepair(bool reverse, bool keep, int i, int loops, int minwant,
                    int shift) {
  Change buf[16] = {0};
#ifdef SIEVE
  U origin = 0, salt = 0;
  if (short_trials) {
    origin = rnd();
    salt = rnd();
    minwant = keep ? 1 : 2;
    loops = keep ? 4000000 : (reverse && i <= P + D ? 26000000 : 13000000);
  }
#endif
#ifdef DIRECT
  int wanted = want(reverse ? i - 1 : i + 1 - D);
  U raw = reverse ? b[i + 395] : twist(b[i - D], b[i + 1 - D]);
  U goal = (temp(raw) >> 24) ^ (U)((wanted * 256 + 128) / 96);
  if (reverse && i <= P + D)
#ifdef SIEVE
    loops *= 10;
#else
    loops *= 80;
#endif
#else
  if (want(i + 1 - (reverse ? 0 : D)) < 0)
    loops /= 96;
#endif
  int best = -1;
  U savea[6] = {0}, saveb[6] = {0}, saveu = 0, savev = 0;
  int r = i + 2 * N;
  for (int t = 0; t < loops; t++) {
    if (!(t & 0x3ffff))
      poll_time();
    U u, v;
#ifdef SIEVE
    /* Walk distinct first words. Mix a salted copy for the second
       word so retrying the pair does not replay the same sequence. */
    if (short_trials) {
      u = origin + (U)t * 2654435761u;
      v = (u ^ (u >> 16) ^ salt) * 0x7feb352du;
      v ^= v >> 15;
      v *= 0x846ca68bu;
      v ^= v >> 16;
    } else
#endif
    {
      u = rnd();
      v = rnd();
    }
    if (smallTop && i == N - 2)
      u = N;
#ifdef DIRECT
    if (!reverse) {
      a[r] = mix(a[r - 1], r) + u;
      b[r] = step(b[r - 1], r, a[r]);
      U y = v;
      if (wanted >= 0)
        y ^= corr[0][(temp(y) >> 24) ^ goal];
      b[r + 1] = y;
      a[r + 1] = (y + r + 1) ^ g(b[r]);
      v = a[r + 1] - mix(a[r], r + 1);
      a[i] = mix(a[i - 1], i) + u;
      b[i] = step(b[i - 1], i, a[i]);
      a[i + 1] = mix(a[i], i + 1) + v;
      b[i + 1] = step(b[i], i + 1, a[i + 1]);
    } else {
      a[i + 1] = revA(a[i + 2], i + 2, u);
      b[i] = back(b[i + 1], i + 1, a[i + 1]);
      if (!lowcheck(i + 1, b[i], b[i + 1]))
        continue;
      U y = v;
      if (wanted >= 0)
        y ^= corr[1][(temp(twist(0, y)) >> 24) ^ goal ^
                     ((v & 1) ? temp(twist(H, 0)) >> 24 : 0u)];
      b[i - 1] = y;
      a[i] = (b[i] + i) ^ g(b[i - 1]);
      v = a[i + 1] - mix(a[i], i + 1);
      a[r + 1] = revA(a[r + 2], r + 2, u);
      b[r] = back(b[r + 1], r + 1, a[r + 1]);
      a[r] = revA(a[r + 1], r + 1, v);
      b[r - 1] = back(b[r], r, a[r]);
      if (i <= P + D && !highcheck(i - 1, b[r - 1]))
        continue;
    }
#else
    if (!reverse) {
      for (int j = i; j <= r; j += 2 * N) {
        a[j] = mix(a[j - 1], j) + u;
        a[j + 1] = mix(a[j], j + 1) + v;
        b[j] = step(b[j - 1], j, a[j]);
        b[j + 1] = step(b[j], j + 1, a[j + 1]);
      }
    } else {
      for (int j = i; j <= r; j += 2 * N) {
        a[j + 1] = revA(a[j + 2], j + 2, u);
        b[j] = back(b[j + 1], j + 1, a[j + 1]);
      }
    }
#ifdef SHIFTED
    // At a forward step the upper word finishes a previous character.
    // Backward steps instead finish the lower contribution.
    if (reverse ? !lowcheck(i + 1, b[i], b[i + 1])
                : !highcheck(i + 1, b[r + 1]))
      continue;
#else
    if (!out(i + 1, b[i], b[i + 1], b[r + 1]))
      continue;
#endif
    if (reverse) {
      for (int j = i; j <= r; j += 2 * N) {
        a[j] = revA(a[j + 1], j + 1, v);
        b[j - 1] = back(b[j], j, a[j]);
      }
    }
#ifdef SHIFTED
    if (reverse && !lowcheck(i - 1, 0, b[i - 1]) &&
        !lowcheck(i - 1, H, b[i - 1]))
      continue;
    if (reverse && i <= P + D && !highcheck(i - 1, b[r - 1]))
      continue;
#else
    if (reverse && !out(i - 1, 0, b[i - 1], b[r - 1]) &&
        !out(i - 1, H, b[i - 1], b[r - 1]))
      continue;
#endif
#endif
    if (keep) {
      int j = i + N;
      if (reverse) {
        a[j + 1] = revA(a[j + 2], j + 2, u);
        a[j] = revA(a[j + 1], j + 1, v);
      } else {
        a[j] = mix(a[j - 1], j) + u;
        a[j + 1] = mix(a[j], j + 1) + v;
      }
    }
    int q = smallTop && i == N - 2 ? 0 : choices(keep, i, v, buf, shift);
    if (q > best) {
      best = q;
      saveu = u;
      savev = v;
      for (int j = 0; j < 6; j++) {
        int col = i + (j / 2) * N + j % 2;
        savea[j] = a[col];
        saveb[j] = b[col - reverse];
      }
      sizes[i] = q + 1;
      memcpy(variants[i], buf, sizes[i] * sizeof *buf);
      if ((smallTop && i == N - 2) || q >= minwant)
        break;
    }
  }
  if (best < 0)
    return -1;
  k[i + reverse * 2] = saveu;
  k[i + 1] = savev;
  for (int j = 0; j < 6; j++) {
    int col = i + (j / 2) * N + j % 2;
    a[col] = savea[j];
    b[col - reverse] = saveb[j];
  }
  return best;
}
static double entropyRange(int l, int r) {
  double x = 0;
  for (int i = l; i < r; i += 2)
    x += log2(sizes[i]);
  return x;
}
static bool side(bool reverse) {
#ifdef SIEVE
  const int outer = 28000000, inner = 135000000;
#elif defined(DIRECT)
  const int outer = 700000, inner = 3600000;
#elif defined(SLIM)
  const int outer = 84000000, inner = 75000000;
#else
  const int outer = D ? 55000000 : 9500000, inner = D ? 40000000 : 2200000;
#endif
  int lo = reverse ? Q : R + 2, hi = reverse ? N : P;
#ifdef SIEVE
  bool retried[N] = {false};
#endif
  for (int q = lo; q < hi; q += 2) {
    int i = reverse ? hi - 2 - (q - lo) : q;
    bool keep = i < F || i >= E;
    int got = keep ? makepair(reverse, true, i, outer, 2, 24)
                   : makepair(reverse, false, i, inner, 3, 24);
    if (got < 0)
      return false;
#ifdef SIEVE
    /* A preceding choice may leave no useful displacement. Retry the
       previous pair once without disturbing the leading key word. */
    if (short_trials && q > lo + (reverse ? 2 : 0) && !retried[i]) {
      retried[i] = true;
      if (!got || (!keep && got < 2 && (!reverse || i > P + D)))
        q -= 4;
    }
#endif
  }
  return true;
}
static bool initcase(void) {
  bool ok = false;
  for (int tries = 0; tries < 8; ++tries)
    if (start()) {
      ok = true;
      break;
    }
  return ok && side(false) && side(true);
}
#include "join.h"
typedef struct {
  U x, code;
} NodeA;
enum { DB = 25 };
static U hashA(U x) { return (x * 2654435761u) >> (32 - DB); }
static NodeA *hashset, pre[65536], suf[65536];
static int npre, nsuf;
static int compare_nodes(const void *p, const void *q) {
  const NodeA *l = p, *r = q;
  if (l->x != r->x)
    return l->x < r->x ? -1 : 1;
  return (l->code > r->code) - (l->code < r->code);
}
static void usepair(int j, Change d) {
  k[j] += d.d;
  k[j + 1] += d.e;
  k[j + 2] += d.h;
}
static void applyrange(int l, int r, L code, bool reverse) {
  for (int i = l; i < r; i += 2) {
    int j = reverse ? r - 2 - (i - l) : i;
    Change *v = variants[j];
    usepair(j, v[code % sizes[j]]);
    code /= sizes[j];
  }
  assert(!code);
}
// The outer blocks preserve the middle A track as well. They give sets
// of attainable B states at each end of the remaining middle interval.
static void boundaries(void) {
  for (int mode = 0; mode < 2; mode++) {
    int l = mode ? E : R + 2, r = mode ? N : F;
    L tot = 1;
    for (int i = l; i < r; i += 2)
      tot *= sizes[i];
    if (tot > 65536)
      tot = 65536;
    NodeA *dst = mode ? suf : pre;
    for (U t = 0; t < tot; t++) {
      memcpy(k, basekey, sizeof basekey);
      applyrange(l, r, t, false);
      if (!mode) {
        U u = a[N + R + 1], v = b[N + R + 1];
        for (int i = R + 2; i < F; i++) {
          u = mix(u, i + N) + k[i];
          v = step(v, i + N, u);
        }
        assert(mix(u, F + N) + k[F] == mix(a[F - 1 + N], F + N) + basekey[F]);
        dst[t] = (NodeA){v, t};
      } else {
        U u = a[2 * N], v = b[2 * N];
        for (int i = N; i >= E; i--) {
          v = back(v, i + N, u);
          u = revA(u, i + N, k[i]);
        }
        assert(mix(u, E + N) + basekey[E] == a[E + N]);
        dst[t] = (NodeA){v, t};
      }
    }
    qsort(dst, (size_t)tot, sizeof(*dst), compare_nodes);
    int n = 0;
    for (U t = 0; t < tot; t++)
      if (t + 1 == tot || dst[t].x != dst[t + 1].x)
        dst[n++] = dst[t];
    if (mode)
      nsuf = n;
    else
      npre = n;
  }
  memcpy(k, basekey, sizeof basekey);
}
static int splitA;
static L testedA, matched;
enum { block = 64 };
static U stamp[65536], codes[65536], words[65536], epoch;
static bool finalcheck(U fwd, U rev) {
  ++matched;
  memcpy(k, basekey, sizeof basekey);
  for (int j = splitA - 2; j >= F; j -= 2) {
    if (j == Q - 2) {
      U *v = solutions[fwd % solution_count].key;
      fwd /= solution_count;
      for (int i = P; i <= Q; i++)
        k[i] += v[i - P] - basekey[i];
      j = P;
      continue;
    }
    Change *v = variants[j];
    usepair(j, v[fwd % sizes[j]]);
    fwd /= sizes[j];
  }
  applyrange(splitA, E, rev, false);
  U arr[200];
  U u = a[N + F - 1];
  for (int i = F; i < E; i++)
    arr[i] = u = mix(u, N + i) + k[i];
  assert(mix(u, E + N) + k[E] == a[E + N]);
  U v[block];
  for (int start = 0; start < npre; start += block) {
    int len = min(npre - start, block);
    for (int i = 0; i < block; i++)
      v[i] = i < len ? pre[start + i].x : 0;
    for (int i = F; i < E; i++) {
      U t = arr[i];
      for (int l = 0; l < block; l++)
        v[l] = (((v[l] ^ (v[l] >> 30)) * 1566083941u) ^ t) - (i + N);
    }
    for (int l = 0; l < len; l++) {
      U pos = v[l] >> 16;
      if (stamp[pos] != epoch || words[pos] != v[l])
        continue;

      applyrange(R + 2, F, pre[start + l].code, false);
      applyrange(E, N, codes[pos], false);
      if (k[N] != N - 1 && check(N)) {
        return true;
      }
      return false;
    }
  }
  return false;
}
// Only the middle repetition remains. Match A in both directions, then
// test B for every compatible combination of endpoint choices.
// Batch the random probes while retaining the same enumeration order.
static NodeA pending[128];
static int npending;
static bool flushProbes(void) {
  int size = npending;
  npending = 0;
  for (int i = 0; i < size; i++) {
    NodeA p = pending[i];
    NodeA q = hashset[hashA(p.x)];
    if (q.x == p.x && q.code != ~0u && finalcheck(q.code, p.code))
      return true;
  }
  return false;
}
static bool scanA(bool reverse, int i, U x, U code) {
  if (i == splitA) {
    U h = hashA(x);
    if (reverse) {
#if defined(__GNUC__)
      __builtin_prefetch(&hashset[h], 0, 1);
#endif
      pending[npending++] = (NodeA){x, code};
      if (npending == 128 && flushProbes())
        return true;
    } else
      hashset[h] = (NodeA){x, code};
    if (!(++testedA & 0x3ffff))
      poll_time();
    return false;
  }
  if (!reverse && i == P) {
    U j = 0;
    for (; j < solution_count;) {
      U *v = solutions[j].key;
      U y = x - basekey[P] + v[0];
      for (int t = P + 1; t <= Q; t++)
        y = mix(y, t + N) + v[t - P];
      if (scanA(false, Q, y, code * solution_count + j))
        return true;
      ++j;
    }
    return false;
  }
  int col = reverse ? i - 2 : i;
  Change *v = variants[col];
  for (U j = 0; j < sizes[col]; j++) {
    Change d = v[j];
    U y;
    if (reverse) {
      y = revA(x, col + N + 2, basekey[col + 2] + d.h);
      y = revA(y, col + N + 1, basekey[col + 1] + d.e) - d.d;
    } else {
      y = mix(x + d.d, col + N + 1) + basekey[col + 1] + d.e;
      y = mix(y, col + N + 2) + basekey[col + 2] + d.h;
    }
    if (scanA(reverse, reverse ? col : col + 2, y, code * sizes[col] + j))
      return true;
  }
  return false;
}
static bool finish(void) {
  testedA = matched = 0;
  memcpy(basekey, k, sizeof basekey);
  boundaries();
  if (!++epoch) {
    memset(stamp, 0, sizeof stamp);
    epoch = 1;
  }
  for (int i = 0; i < nsuf; i++) {
    U x = suf[i].x, code = suf[i].code;
    stamp[x >> 16] = epoch, words[x >> 16] = x, codes[x >> 16] = code;
  }
  double left = entropyRange(F, P) + log2(solution_count);
  splitA = Q;
  while (splitA < E && left + log2(sizes[splitA]) < 25.1) {
    left += log2(sizes[splitA]);
    splitA += 2;
  }
  double right = entropyRange(splitA, E);

  if (left >= 32 || right >= 32 || exp2(left + right - 64) * npre * nsuf < .02)
    return false;
  hashset = grow(NULL, 1u << DB, sizeof *hashset);
  memset(hashset, 255, (1u << DB) * sizeof *hashset);
  scanA(false, F, mix(a[N + F - 1], F + N) + k[F], 0);

  npending = 0;
  bool ok = scanA(true, E, a[N + E], 0) || flushProbes();

  return ok;
}

#ifdef SIEVE
static int search_sieve(U stream, bool use_indexed) {
  short_trials = use_indexed;
  E = use_indexed ? N - 2 : N - 10;
  buildsieve();
  corrections();
  smallTop = true;
  reseed(5 + stream);
  if (!initcase() || entropyRange(R + 2, P) + entropyRange(Q, N) < 49)
    return 0;
  return center(1u << 24) && finish() ? N : 0;
}
int sieve(U stream) { return search_sieve(stream, false); }
int indexed(U stream) { return search_sieve(stream, true); }
#elif defined(DIRECT)
const U *direct_corrections(void) {
  corrections();
  return corr[0];
}
int direct(U stream) {
  corrections();
  smallTop = true;
  reseed(5 + stream);
  if (!initcase() || entropyRange(R + 2, P) + entropyRange(Q, N) < 57)
    return 0;
  return center(1u << 22) && finish() ? N : 0;
}
#elif defined(SLIM)
int slim(U stream) {
  smallTop = true;
  reseed(5u + stream);
  if (!initcase() || entropyRange(R + 2, P) + entropyRange(Q, N) < 54)
    return 0;
  return center(1u << 22) && finish() ? N : 0;
}
#elif defined(SHIFTED)
int shifted(U stream) {
  smallTop = true;
  reseed(5u + stream);
  return initcase() && center(1u << 22) && finish() ? N : 0;
}
#else
int aligned(U stream) {
  for (U trial = 0; trial < 5; trial++) {
    U index = stream + trial;
    smallTop = !(index & 1);
    reseed((smallTop ? 2 : 1) + index / 2);
    if (initcase() && center(1u << 23)) {
      hashset = NULL;
      if (finish())
        return N;
      release(hashset);
      release(solutions);
    }
  }
  return 0;
}
#endif
