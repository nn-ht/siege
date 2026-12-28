/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* Specialize the join for each row layout at compile time. */
#include "siege.h"
typedef struct {
  Delta *data;
  int count, cap;
} Options;
static Options opts[625];
static void append_delta(int i, U d, U fix) {
  Options *o = opts + i;
  if (o->count == o->cap) {
    o->cap = o->cap ? 2 * o->cap : 32;
    o->data = grow(o->data, (size_t)o->cap, sizeof(Delta));
  }
  o->data[o->count++] = (Delta){d, fix};
}
/* Guess the folded high bits, then lift the endpoint difference
   one bit at a time. This cancels the last common key word. */
typedef struct {
  int i;
  U l, d, diff, q, r;
} Two;
static inline U eval(Two *p, U x) {
  return (((x + p->d) ^ p->r) * 1664525u ^ z[p->i + distanceAB + 1]) -
         ((x ^ p->q) * 1664525u ^ z[p->i + 1]) - p->diff;
}
static bool lift(Two *p, U x, U bit) {
  int i = p->i;
  if (bit == (1u << 30)) {
    x |= p->q << 30;
    if (mix(x + p->d, i + distanceAB + 1) - mix(x, i + 1) != p->diff)
      return false;
    k[i] = x - p->l;
    k[i + 1] = a[i + 1] - mix(x, i + 1);
    a[i] = x;
    a[i + distanceAB] = x + p->d;
    return true;
  }
  if (!(eval(p, x) & (bit << 1)) && lift(p, x, bit << 1))
    return true;
  x |= bit;
  return !(eval(p, x) & (bit << 1)) && lift(p, x, bit << 1);
}
static bool solve_two(int i) {
  Two p;
  p.i = i;
  p.l = mix(a[i - 1], i);
  p.d = mix(a[i + distanceAB - 1], i + distanceAB) - p.l;
  p.diff = a[i + distanceAB + 1] - a[i + 1];
  for (p.q = 0; p.q < 4; p.q++)
    for (p.r = 0; p.r < 4; p.r++)
      if (!(eval(&p, 0) & 1) && lift(&p, 0, 1))
        return true;
  return false;
}
typedef struct {
  int i;
  U x, X, w, W, h, H0;
} DeltaPair;
static void find_delta(DeltaPair *p, U inc, U bit) {
  if (!bit) {
    U d = fi(p->x + inc) - a[p->i];
    if (fi(p->X + inc) - a[p->i + distanceAB] == d)
      append_delta(p->i, d, p->w - ((p->x + inc) ^ p->h));
    return;
  }
  for (int j = 0; j < 2; j++) {
    U t = j ? inc | bit : inc;
    if (!(((((p->x + t) ^ p->h) - p->w) ^ (((p->X + t) ^ p->H0) - p->W)) & bit))
      find_delta(p, t, bit << 1);
  }
}
static void options(int i) {
  DeltaPair p;
  p.i = i;
  p.x = f(a[i]);
  p.X = f(a[i + distanceAB]);
  p.h = z[i + 1];
  p.H0 = z[i + distanceAB + 1];
  p.w = p.x ^ p.h;
  p.W = p.X ^ p.H0;
  opts[i].count = 0;
  find_delta(&p, 0, 1);
}
// At S the two outer A words are equal. Their following XOR masks
// may disagree. Each agreeing bit leaves one bit free for the join.
#if defined(SLIM) || defined(DIRECT)
enum { rightMass = 63 };
#elif defined(SHIFTED)
enum { rightMass = 57 };
#else
enum { rightMass = 51 };
#endif
static bool axes(void) {
  for (int m = 0; m < 2; m++) {
    int lo = m ? S + 1 : P, hi = m ? Q : S - 1;
    for (int t = 0;; t++) {
      if (!(t & 1023))
        poll_time();
      if (t == axisBudget) {
        return false;
      }
      if (!m) {
        k[S] = rnd();
        a[S] = a[S + distanceAB] = k[S];
        U x = rnd();
        a[S - 1] = fi(x ^ z[S]);
        a[S - 1 + distanceAB] = fi(x ^ z[S + distanceAB]);
        k[S] -= x;
      }
      for (int j = lo; j <= hi - 2; j++) {
        k[j] = rnd();
        a[j] = mix(a[j - 1], j) + k[j];
        a[j + distanceAB] = mix(a[j + distanceAB - 1], j + distanceAB) + k[j];
      }
      if (!solve_two(hi - 1))
        continue;
      double mass = 0;
      for (int j = lo; j <= (m ? hi - 1 : hi); j++) {
        options(j);
        mass += log2(opts[j].count);
        shuffle(opts[j].data, (size_t)opts[j].count, sizeof(Delta));
      }
      if (mass < (m ? rightMass : minMass) ||
          opts[m ? S + 1 : S - 1].count < 128)
        continue;
      break;
    }
  }
  return true;
}
enum { width = 24 };

typedef struct {
  U id, x;
  L idx;
} Point;
typedef struct {
  U key[Q - P + 1];
} Keys;
static Keys *solutions;
static U solution_count, capacity;
static Point *bucket;
static U foundleft, foundright;
static int len[625];
static U mask;
static void apply(Keys *kk, int i, Delta d) {
  kk->key[i - P] += d.add;
  kk->key[i - P + 1] += d.fix;
}
// Eliminate the shared A[S] by XORing the two B recurrence equations.
// A match determines the word and its compensating change at S+1.
static inline void join(U u, U v, L idx) {
  U id = u ^ v;
  Point p = bucket[(id * 2654435761u) >> (32 - width)];
  if (p.id != id || p.idx == UINT64_MAX)
    return;
  U x = p.x ^ u;
  if ((f(x) ^ f(a[S])) & mask)
    return;
  Keys kk;
  for (int j = P; j <= Q; j++)
    kk.key[j - P] = k[j];
  apply(&kk, S, (Delta){x - a[S], mix(a[S], S + 1) - mix(x, S + 1)});
  L l = p.idx;
  for (int i = S - 1; i >= P; i--) {
    apply(&kk, i, opts[i].data[l % len[i]]);
    l /= len[i];
  }
  for (int i = S + 1; i < Q; i++) {
    apply(&kk, i, opts[i].data[idx % len[i]]);
    idx /= len[i];
  }
  if (solution_count == capacity) {
    capacity = capacity ? capacity * 2 : 32;
    solutions = grow(solutions, capacity, sizeof(Keys));
  }
  solutions[solution_count++] = kk;
}
#ifdef SHIFTED
// Screen final-column choices by both five-bit prefixes.
// Only survivors need both full symbol tests and a table insertion.
static U vv[65536];
#ifdef SIEVE
/* The top five output bits represent the digit divided by three.
   Of these bits, 1, 3 and 4 depend only on bits 15..31 of the upper
   word, and bits 16..30 plus parity of the lower word. Parity flips
   on subtracting the odd index. If a subtraction can borrow into
   those high bits, include that candidate regardless of its tag. */
static L tags[64][1024], borrow0[128][1024], borrow2[64][1024];
static inline U prefix_bits(U x) {
  return ((x >> 1) & 1u) | ((x >> 2) & 6u);
}
static inline U tag(U x, U y) {
  return prefix_bits(x) | (prefix_bits(y) << 3);
}
static void index_choices(void) {
  int i = S - 1;
  memset(tags, 0, sizeof tags);
  memset(borrow0, 0, sizeof borrow0);
  memset(borrow2, 0, sizeof borrow2);
  for (int w = 0; w < len[i]; w++) {
    U x = a[i] + vv[w], y = a[i + distanceAB] + vv[w];
    L bit = UINT64_C(1) << (w & 63);
    U h = tag(temp(twist(0, x ^ 1u)) >> 27, temp(y) >> 27);
    tags[h][w >> 6] |= bit;
    borrow0[(x >> 8) & 127][w >> 6] |= bit;
    borrow2[(y >> 9) & 63][w >> 6] |= bit;
  }
}
typedef struct {
  U u, v;
  L code;
} Probe;
static Probe probes[128];
static int in_flight;
static void drain(void) {
  for (int j = 0; j < in_flight; j++) {
    Probe p = probes[j];
    join(p.u, p.v, p.code);
  }
  in_flight = 0;
}
static inline void request_join(U u, U v, L code) {
#if defined(__GNUC__)
  __builtin_prefetch(&bucket[((u ^ v) * 2654435761u) >> (32 - width)], 0, 1);
#endif
  probes[in_flight++] = (Probe){u, v, code};
  if (in_flight == 128)
    drain();
}
#endif
#endif
static U visits;
static void extend(bool reverse, int j, U x, U y, L id, U cutoff) {
  const int i = reverse ? Q - 1 - j : P + j;
  U *count = reverse ? &foundright : &foundleft;
  if ((++visits & 0xffffu) == 0)
    poll_time();
  int r = i + distanceAB;
  U px = g(x), py = g(y);
  U low = x + i, high = y + r;
  bool final = reverse ? i == S + 1 : i == S - 1;
#ifdef SHIFTED

  if (!reverse && final) {
    U tbase = temp(twist(x, 0) ^ b[i + 396]),
      other = temp(twist(b[i - D - 1], b[i - D]));
    U h1 = (tbase >> 27) ^ (U)(want(i) / 3),
      h2 = (other >> 27) ^ (U)(want(i - D) / 3);
#ifdef SIEVE
    U h = tag(h1 ^ (temp(twist(0, px)) >> 27), h2 ^ (temp(py) >> 27));
    const L *t = tags[h], *p = borrow0[(px >> 8) & 127],
            *q = borrow2[(py >> 9) & 63];
    for (int l = 0; l * 64 < len[i]; l++) {
      L bits = t[l] | p[l] | q[l];
      while (bits) {
        int w = l * 64 + ((U)bits ? ctz((U)bits) : 32 + ctz((U)(bits >> 32)));
        bits &= bits - 1;
        U d = vv[w], u = ((d + a[i]) ^ px) - i, v = ((d + a[r]) ^ py) - r;
        if (!lowcheck(i, x, u) || !highcheck(i, v))
          continue;
        U gx = g(u), key = gx ^ g(v);
        bucket[(key * 2654435761u) >> (32 - width)] =
            (Point){key, gx, id * len[i] + w};
        if (++*count >= cutoff)
          return;
      }
    }
#else
    for (int w = 0; w < len[i]; w += 32) {
      U any = 0, keep[32];
      for (int l = 0; l < 32; l++) {
        U d = vv[w + l], u = ((d + a[i]) ^ px) - i, v = ((d + a[r]) ^ py) - r;
        keep[l] =
            (((temp(twist(0, u)) >> 27) ^ h1) | ((temp(v) >> 27) ^ h2)) == 0;
        any |= keep[l];
      }
      if (!any)
        continue;
      for (int l = 0; l < 32 && w + l < len[i]; l++)
        if (keep[l]) {
          U d = vv[w + l], u = ((d + a[i]) ^ px) - i, v = ((d + a[r]) ^ py) - r;
          if (!lowcheck(i, x, u) || !highcheck(i, v))
            continue;
          U t = g(u), key = t ^ g(v);
          bucket[(key * 2654435761u) >> (32 - width)] =
              (Point){key, t, id * len[i] + w + l};
          if (++*count >= cutoff)
            return;
        }
    }
#endif
    return;
  }
  if (reverse && (i & 1) &&
      (!highcheck(i, y) || (!lowcheck(i, 0, x) && !lowcheck(i, H, x))))
    return;
#else
  if (reverse && (i & 1) && !out(i, 0, x, y) && !out(i, H, x, y))
    return;
#endif
  for (U q = 0; q < (U)len[i]; q++) {
    U d = opts[i].data[q].add;
    U u = reverse ? gi(low ^ (a[i] + d)) : ((px ^ (a[i] + d)) - i);
    U v = reverse ? gi(high ^ (a[r] + d)) : ((py ^ (a[r] + d)) - r);
#ifdef SHIFTED
    if ((i & 1) &&
        !(reverse ? lowcheck(i, u, x) : (lowcheck(i, x, u) && highcheck(i, v))))
      continue;
#else
    if ((i & 1) && !(reverse ? out(i, u, x, y) : out(i, x, u, v)))
      continue;
#endif
    L code = id * len[i] + q;
    if (final) {
      if (!reverse) {
        U t = g(u), key = t ^ g(v);
        bucket[(key * 2654435761u) >> (32 - width)] = (Point){key, t, code};
      } else
#ifdef SIEVE
        request_join(u + S, v + S + distanceAB, code);
#else
        join(u + S, v + S + distanceAB, code);
#endif
      (*count)++;
    } else
      extend(reverse, j + 1, u, v, code, cutoff);
    if (*count >= cutoff)
      return;
  }
}
static int longest(int lo, int hi) {
  int at = lo;
  for (int i = lo + 1; i < hi; i++)
    if (len[i] > len[at])
      at = i;
  return at;
}
static bool center(U budget) {
  memset(opts, 0, sizeof opts);
  visits = 0;
  capacity = solution_count = 0;
  solutions = NULL;
  if (!axes()) {
    for (int i = P; i < Q; i++)
      release(opts[i].data);
    return false;
  }
  // Truncate per-column choices so paths can be encoded in a single integer.
  for (int pass = 0; pass < 2; pass++) {
    int hi = pass ? Q : S, lo = pass ? S + 1 : P;

    for (int i = lo; i < hi; i++) {
      len[i] = opts[i].count;
    }
    double maxbits = 0;
    for (int i = lo; i < hi; i++)
      maxbits += log2(len[i]);
#ifdef SHIFTED
    while (maxbits > 63.995 || (!pass && len[S - 1] > 65535)) {
      int at = (!pass && len[S - 1] > 65535) ? S - 1 : longest(lo, hi);
#else
    while (maxbits > 63.5) {
      int at = longest(lo, hi);
#endif
      len[at] /= 2;
      maxbits -= 1;
    }
  }
#ifdef SHIFTED
  for (int m = 0; m < len[S - 1]; m++)
    vv[m] = opts[S - 1].data[m].add;
#ifdef SIEVE
  index_choices();
  in_flight = 0;
  const U rb = 1u << 30;
#else
  const U rb = 1u << 27;
#endif
#else
  const U rb = budget;
#endif
  mask = z[S + 1] ^ z[S + distanceAB + 1];

  foundleft = foundright = 0;
  bucket = grow(NULL, 1u << width, sizeof(Point));
  memset(bucket, 255, (1u << width) * sizeof(Point));
  extend(false, 0, b[P - 1], b[P - 1 + distanceAB], 0, budget);

  extend(true, 0, b[Q - 1], b[Q - 1 + distanceAB], 0, rb);
#ifdef SIEVE
  drain();
#endif

  release(bucket);
  for (int i = P; i < Q; i++)
    release(opts[i].data);
  return solution_count > 0;
}
