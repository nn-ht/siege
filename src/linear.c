/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* Express output bits in the original state, then eliminate over GF(2).
   Word zero is fixed, so its slot stores the right hand side. */
#include "siege.h"
typedef struct {
  U c[MT];
} Equation;
static Equation *pivot[MT][32];
static int rank_of[MT], order[MT], group[MT], rank_count;
static U top[32];
static int n, r, limit;
static bool early;

static void put(int i, int g) {
  rank_of[i] = rank_count;
  order[rank_count++] = i;
  group[i] = g;
}
static void layout(int words) {
  n = words;
  r = MT - n;
  rank_count = 0;
  early = n < 400;
  limit = r - (early ? 2 : 1);
  put(0, 0);
  if (!r) {
    for (int i = 1; i < MT; i++)
      put(i, MT);
  } else {
    /* At 313 words B[n-2] belongs to both ends. Leave it in the
       repeated region and let the leading key word vary. */
    if (n >= 314)
      put(n - 2, 0);
    put(n - 1, 0);
    put(n, 0);
    if (early) {
      put(1, 0);
      put(623, 0);
    }
    for (int i = 1; i <= r; i++) {
      if (i > 1)
        put(i, min(i, limit));
      if (i <= limit)
        put(n + i, i);
    }
    if (!early)
      put(1, limit);
    for (int i = r + 1; i < n - 2; i++)
      put(i, MT);
  }
  assert(rank_count == MT);
  memset(top, 0, sizeof top);
  for (int j = 0; j < 32; j++) {
    U t = temp(1u << j);
    for (int h = 0; h < 32; h++)
      top[h] |= ((t >> (31 - h)) & 1u) << j;
  }
  memset(pivot, 0, sizeof pivot);
  rank_count = 0;
}
static void clear_matrix(void) {
  for (int i = 1; i < MT; i++)
    for (int j = 0; j < 32; j++)
      release(pivot[i][j]);
}

/* The input at index -624+i is B[i]. For a linear form m applied
   to twisted word t, push it back through the shifts and conditional
   XOR. Each position is expanded at most once. */
enum { HORIZON = 5000 };
static void trace(Equation *q, int t, U m) {
  /* Accumulate dependencies on the same word before expanding them.
     This bounds the work by the prefix length, even after many twists. */
  U dep[MT + 2 * HORIZON];
  assert(t < 2 * HORIZON);
  memset(dep, 0, (size_t)(MT + t) * sizeof(U));
  dep[MT + t] = m;
  for (int i = t; i >= 0; i--) {
    U v = dep[MT + i];
    if (!v)
      continue;
    dep[i + 397] ^= v;
    dep[i] ^= (v << 1) & H;
    dep[i + 1] ^= ((v << 1) & ~H) | parity(v & 0x9908b0dfu);
  }
  q->c[0] ^= dep[0] >> 31;
  for (int i = 1; i < MT; i++)
    q->c[rank_of[i]] ^= dep[i];
}
static bool insert(int j, U mask, U rhs) {
  Equation q = {{0}};
  q.c[0] = rhs;
  trace(&q, 2 * j, mask);
  for (int i = MT - 1; i > 0; i--) {
    while (q.c[i]) {
      int h = msb(q.c[i]);
      Equation *p = pivot[i][h];
      if (!p) {
        p = grow(NULL, 1, sizeof *p);
        memcpy(p->c, q.c, (size_t)(i + 1) * sizeof(U));
        pivot[i][h] = p;
        rank_count++;
        return true;
      }
      for (int k0 = 0; k0 <= i; k0++)
        q.c[k0] ^= p->c[k0];
    }
  }
  return !q.c[0];
}

#ifdef SIEGE_TEST
#include "../tests/coverage.h"
/* Used by the test suite as a constructive certificate of coverage. */
int matrix_rank(int symbols, int bits) {
  layout(MT);
  for (int i = 0; i < symbols; i++) {
    for (int j = 0; j < bits; j++)
      insert(i, top[j], 0);
    if ((i & 31) == 0)
      poll_time();
  }
  int count = rank_count;
  clear_matrix();
  return count;
}

#endif

static bool refine(int i, int third) {
  if (third == 1) {
    if (insert(i, top[6] ^ top[7], 0))
      return true;
    return insert(i, top[8] ^ top[6], 0) && insert(i, top[9] ^ top[6], 0);
  }
  if (insert(i, top[6], third / 2))
    return true;
  return insert(i, top[7] ^ top[5], 0) && insert(i, top[8] ^ top[5], 0);
}
/* 96 = 32 * 3. Five bits specify a group, then 00x / 011 or 100 /
   11x select the appropriate third. The sixth condition is necessary
   throughout that third. The last condition can be refined on conflict. */
static bool equations(int staged) {
  int m = (int)length;
  for (int i = 0; i < m; i++) {
    if ((i & 31) == 0)
      poll_time();
    int d = symbol(src[i]), third = d % 3;
    for (int j = 0; j < 5; j++)
      if (!insert(i, top[j], ((d / 3) >> (4 - j)) & 1))
        return false;
    if (third == 1) {
      if (!insert(i, top[5] ^ top[6], 1))
        return false;
    } else if (!insert(i, top[5], third / 2))
      return false;
    if (!staged && !refine(i, third))
      return false;
  }
  if (staged) {
    for (int j = m - 1; j >= 0; j--) {
      int i = staged == 1 ? j : m - 1 - j;
      if (!refine(i, symbol(src[i]) % 3))
        return false;
    }
  }
  return true;
}
static void solve_free(int t) {
  for (int i = 1; i < MT; i++)
    if (group[order[i]] == t) {
      for (int bit = 0; bit < 32; bit++) {
        Equation *p = pivot[i][bit];
        if (!p)
          continue;
        U x = p->c[0];
        for (int j = 1; j <= i; j++)
          x ^= p->c[j] & b[order[j]];
        b[order[i]] ^= parity(x) << bit;
      }
    }
}
static void recover(U last) {
  for (int i = 2; i <= n; i++)
    a[i] = (b[i] + i) ^ g(i == 2 ? last : b[i - 1]);
  for (int i = 1; i <= n; i++)
    k[i] = a[i] - mix(a[i - 1], i);
}
/* Each symbol fixes five top bits. At 4,361 symbols these equations
   alone have rank 19,936. The next compulsory equation can reduce that
   length on some inputs. The suffix is always verified independently. */
static bool mandatory(void) {
  size_t stop = length < 4361 ? length : 4361;
  for (size_t i = 0; i < stop; i++) {
    if ((i & 31) == 0)
      poll_time();
    int d = symbol(src[i]);
    for (int j = 0; j < 5; j++)
      if (!insert((int)i, top[j], ((d / 3) >> (4 - j)) & 1))
        return false;
    if (d % 3 == 1) {
      if (!insert((int)i, top[5] ^ top[6], 1))
        return false;
    } else if (!insert((int)i, top[5], d % 3 == 2))
      return false;
    if (rank_count == 19936)
      break;
  }
  return true;
}

/* Given the final state, A[2..624] and the index-adjusted key columns
   3..623 are fixed. Try their possible periods in ascending order.
   Even a key longer than 624 limbs cannot improve on the fallback. */
static int key_for_state(int first_period) {
  U last = (b[1] + 1) ^ g(b[623]);
  a[0] = z[0];
  a[624] = last;
  n = 623;
  recover(last);
  U c = mix(z[0], 1), x = f(a[623]);
  for (int p = first_period; p <= 622; p++) {
    if (p > 2 && k[p] == (U)(p - 1))
      continue;
    int j = 3 + p;
    while (j <= 623 && k[j] == k[j - p])
      j++;
    if (j <= 623)
      continue;
    U first = k[p == 1 ? 3 : p + 1];
    U second = a[2] - mix(c + first, 2);
    if (p == 1 && second != first)
      continue;
    if (p == 2 && second == 1)
      continue;
    if (p > 1 && p < 622 && second != k[p + 2])
      continue;
    U wrap = last - ((c + first) ^ x);
    int pos = 623 % p + 1;
    if (wrap != (pos == 1 ? first : pos == 2 ? second : k[pos]))
      continue;
    k[1] = first;
    k[2] = second;
    return p;
  }
  /* Period 623 requires A[1] + (A[1] XOR x) = last + c.
     The left side is x + 2*(A[1] AND ~x), modulo 2^32. */
  U t = last + c - x;
  if (k[623] != 622 && !(t & 1) && !((t >> 1) & x)) {
    U fixed = t >> 1, free_bits = x | H;
    k[1] = fixed - c;
    k[2] = a[2] - mix(fixed, 2);
    /* All but the two low limbs are fixed. If their interval straddles
       a decimal power, enumerate the remaining choices until a shorter
       decimal length is found or the interval is exhausted. */
    Key q;
    q.size = 623;
    for (int i = 2; i < 623; i++)
      q.limb[i] = k[i + 1] - i;
    char digits[MAX_DIGITS];
    q.limb[0] = q.limb[1] = 0;
    size_t least = decimal(&q, digits);
    q.limb[0] = q.limb[1] = UINT32_MAX;
    if (decimal(&q, digits) != least) {
      Key power = {.size = 1, .limb = {1}};
      for (size_t i = 0; i < least; i++) {
        L carry = 0;
        for (int l = 0; l < power.size; l++) {
          carry += (L)power.limb[l] * 10;
          power.limb[l] = (U)carry;
          carry >>= 32;
        }
        if (carry)
          power.limb[power.size++] = (U)carry;
      }
      L limit64 = ((L)power.limb[1] << 32) | power.limb[0];
      U u = 0, iter = 0;
      do {
        if (!(iter++ & 65535))
          poll_time();
        U v = fixed | u;
        L value = ((L)(a[2] - mix(v, 2) - 1) << 32) | (v - c);
        if (value < limit64) {
          k[1] = v - c;
          k[2] = a[2] - mix(v, 2);
          break;
        }
        u = (u - free_bits) & free_bits;
      } while (u);
    }
    return 623;
  }
  a[1] = (last - 624) ^ x;
  k[1] = a[1] - c;
  k[2] = a[2] - mix(a[1], 2);
  k[624] = 624;
  return 624;
}
static int finish_matrix(void) {
  memset(b, 0, sizeof b);
  b[0] = H;
  solve_free(MT);
  return key_for_state(1);
}
#include "interval.h"
static int solve_linear(U stream, bool all) {
  (void)stream;
  if (length > GUARANTEED) {
    layout(MT);
    if (!mandatory()) {
      verdict = UNREACHABLE;
      return 0;
    }
    if (rank_count == 19936) {
      int words = finish_matrix();
      if (!check(words)) {
        verdict = UNREACHABLE;
        return 0;
      }
      verdict = MINIMUM;
      return words;
    }
    if (length >= 4361)
      give_up(); /* violated rank invariant */
    return intervals(all);
  }
  for (int stage = 0; stage < 3; stage++) {
    layout(MT);
    if (equations(stage))
      return finish_matrix();
    clear_matrix();
  }
  return 0;
}

/* Parameterize a word by its free bits. Consecutive choices in Gray
   order differ by one vector. */
typedef struct {
  U mask[32], rhs[32], vec[32];
  int dim;
} Space;
static bool constrain(Space *s, U m, U v) {
  while (m) {
    int j = msb(m);
    if (!s->mask[j]) {
      s->mask[j] = m;
      s->rhs[j] = v;
      return true;
    }
    m ^= s->mask[j];
    v ^= s->rhs[j];
  }
  return !v;
}
static U solve(const Space *s, U x, bool affine) {
  for (int j = 0; j < 32; j++)
    if (s->mask[j])
      x ^= (parity(x & s->mask[j]) ^ (affine ? s->rhs[j] : 0)) << j;
  return x;
}
typedef struct {
  U rhs, mask[4];
} Test;
static inline bool bad(const Test *q, U x, U y, U w, U v) {
  return parity((x & q->mask[0]) ^ (y & q->mask[1]) ^ (w & q->mask[2]) ^
                (v & q->mask[3])) != q->rhs;
}
static U last_word;
static L budget;
static bool wrap(int i, U ax, U ay, U x, U y, const Test *tail, int nt) {
  U final_a = early ? ((b[623] + 623) ^ g(y)) : ay;
  U last_key = last_word - (a[1] ^ f(final_a));
  U w, v;
  if (early) {
    U next = mix(ax, i + 1) + final_a - mix(ay, 623);
    w = step(x, i + 1, next);
    v = step(w, i + 2, mix(next, i + 2) + last_key);
  } else {
    w = step(x, i + 1, mix(ax, i + 1) + last_key);
    v = step(y, 1, last_word);
  }
  for (int t = 0; t < nt; t++)
    if (bad(&tail[t], x, y, w, v))
      return false;
  b[i + 1] = w;
  b[early ? i + 2 : 1] = v;
  return true;
}

/* The low and high halves of a column interact only through two
   carries and two borrows. Match their contributions to all binary
   constraints before evaluating the nonlinear wrap. */
enum { HALF = 65536, HASH = 16384 };
typedef struct {
  U head[16][HASH], next[HALF], tag[HALF];
} HalfTable;
static HalfTable *halves;
static inline U signature(U map[8][256], int offset, U x, U y) {
  return map[offset][x & 255] ^ map[offset + 1][(x >> 8) & 255] ^
         map[offset + 2][y & 255] ^ map[offset + 3][(y >> 8) & 255];
}
static bool split_column(int i, U lo, U hi, U g0, U g1, const Test *eq,
                         int count, Test *tail, int nt) {
  U forms[2][32] = {{0}}, map[8][256], rhs = 0;
  int num = 0, j = i + n;
  for (int t = 0; t < count; t++) {
    const Test *q = eq + t;
    if (q->mask[2] || q->mask[3])
      continue;
    if (num == 32) {
      tail[nt++] = *q;
      continue;
    }
    for (int h = 0; h < 2; h++)
      for (U v = q->mask[h]; v; v &= v - 1)
        forms[h][ctz(v)] |= 1u << num;
    rhs |= q->rhs << num;
    num++;
  }
  for (int slot = 0; slot < 8; slot++) {
    map[slot][0] = 0;
    for (U t = 1; t < 256; t++)
      map[slot][t] =
          map[slot][t & (t - 1)] ^
          forms[(slot / 2) % 2][16 * (slot / 4) + 8 * (slot % 2) + ctz(t)];
  }
  if (!halves)
    halves = grow(NULL, 1, sizeof *halves);
  memset(halves->head, 0, sizeof halves->head);
  U classes = 0;
  poll_time();
  for (U word = 0; word < HALF; word++) {
    U l = (lo & 65535) + word, h = (hi & 65535) + word;
    U x = ((l ^ g0) & 65535) - i, y = ((h ^ g1) & 65535) - j;
    U cat = (l >> 16) | ((h >> 16) << 1) | ((x >> 31) << 2) | ((y >> 31) << 3);
    classes |= 1u << cat;
    U tag = signature(map, 0, x, y);
    U *bucket = &halves->head[cat][tag & (HASH - 1)];
    halves->next[word] = *bucket;
    halves->tag[word] = tag;
    *bucket = word + 1;
  }
  U start = rnd() & 65535;
  while (classes) {
    U cat = ctz(classes);
    classes &= classes - 1;
    U lx = (lo >> 16) + (cat & 1), hy = (hi >> 16) + ((cat >> 1) & 1);
    U bx = (cat >> 2) & 1, by = (cat >> 3) & 1;
    for (U t = 0; t < HALF; t++) {
      if ((t & 8191) == 0)
        poll_time();
      U v = t + start;
      U xh = ((lx + v) ^ (g0 >> 16)) - bx, yh = ((hy + v) ^ (g1 >> 16)) - by;
      U tag = signature(map, 4, xh, yh) ^ rhs;
      for (U link = halves->head[cat][tag & (HASH - 1)]; link;
           link = halves->next[link - 1]) {
        if (!budget)
          return false;
        if (!(--budget & 0x3ffff))
          poll_time();
        if (halves->tag[link - 1] != tag)
          continue;
        U word = (v << 16) | (link - 1);
        U x = ((lo + word) ^ g0) - i, y = ((hi + word) ^ g1) - j;
        if (!wrap(i, lo + word, hi + word, x, y, tail, nt))
          continue;
        a[i] = lo + word;
        a[j] = hi + word;
        b[i] = x;
        b[j] = y;
        return true;
      }
    }
  }
  budget = budget > HALF ? budget - HALF : 0;
  return false;
}

/* One unknown key word determines both state words. Satisfy all
   constraints that use only the more constrained one, recover the key,
   then test the other word and any conditions spanning the wrap. */
static bool advance(int i) {
  int j = n + i;
  bool end = i == limit;
  int which[4] = {i, j, i + 1, early ? i + 2 : 1};
  Test eq[128], fast[128], tail[128];
  int score[2] = {0}, count = 0, nf = 0, nt = 0;
  for (int c = 1; c < MT; c++)
    if (group[order[c]] == i) {
      for (int h = 0; h < 32; h++) {
        Equation *p = pivot[c][h];
        if (!p)
          continue;
        Test q = {p->c[0], {0}};
        for (int l = 1; l <= c; l++)
          if (p->c[l]) {
            int idx = order[l];
            if (group[idx] < i)
              q.rhs ^= parity(b[idx] & p->c[l]);
            else {
              int t = 0;
              while (t < 4 && which[t] != idx)
                t++;
              assert(t < 4);
              q.mask[t] = p->c[l];
            }
          }
        if (!q.mask[2] && !q.mask[3]) {
          if (!q.mask[0])
            score[1]++;
          if (!q.mask[1])
            score[0]++;
        }
        eq[count++] = q;
      }
    }
  bool upper = i == 1 || score[1] > score[0];
  Space s = {{0}, {0}, {0}, 0};
  for (int h = 0; h < count; h++) {
    Test q = eq[h];
    if (q.mask[2] || q.mask[3])
      tail[nt++] = q;
    else if (!q.mask[!upper]) {
      if (!constrain(&s, q.mask[upper], q.rhs))
        return false;
    } else
      fast[nf++] = q;
  }
  for (int h = 0; h < 32; h++)
    if (!s.mask[h])
      s.vec[s.dim++] = solve(&s, 1u << h, false);
  shuffle(s.vec, (size_t)s.dim, sizeof(U));
  U lo = mix(a[i - 1], i), hi = mix(a[j - 1], j);
  U g0 = g(i == 2 ? last_word : b[i - 1]), g1 = g(b[j - 1]);
  if (length > 465 && end && i > 1 && count - nt >= 13 && s.dim >= 19 &&
      count >= 31)
    return split_column(i, lo, hi, g0, g1, eq, count, tail, nt);
  U value = solve(&s, rnd(), true);
  L cap = UINT64_C(1) << min(s.dim, min(27, 6 + nf + nt));
  if (cap > budget)
    cap = budget;
  for (L it = 0; it < cap; it++) {
    if (!(it & 1048575))
      poll_time();
    if (it)
      value ^= s.vec[ctz((U)it)];
    U word = upper ? ((value + j) ^ g1) - hi : ((value + i) ^ g0) - lo;
    U x = ((lo + word) ^ g0) - i, y = ((hi + word) ^ g1) - j;
    int t = 0;
    while (t < nf && !bad(&fast[t], x, y, 0, 0))
      t++;
    if (t < nf)
      continue;
    if (end && !wrap(i, lo + word, hi + word, x, y, tail, nt))
      continue;
    a[i] = lo + word;
    a[j] = hi + word;
    if (i > 1)
      b[i] = x;
    b[j] = y;
    budget -= it + 1;
    return true;
  }
  budget -= cap;
  return false;
}

static bool solve_ends(void) {
  budget = 180000000;
  for (int rep = 0; rep < 12 && budget; rep++) {
    for (int i = 0; i <= MT; i++)
      b[i] = rnd();
    b[0] = H;
    a[0] = z[0];
    solve_free(0);
    last_word = early ? (b[1] + 1) ^ g(b[623]) : rnd();
    a[n] = (b[n] + n) ^ g(b[n - 1]);
    bool free_top = n >= 314;
    for (int h = 1; h < MT && group[order[h]] == 0; h++)
      for (int j = 0; j < 32; j++)
        if (pivot[h][j])
          free_top = false;
    if (free_top) {
      a[n - 1] = fi((a[n] - n) ^ z[n]);
      b[n - 2] = back(b[n - 1], n - 1, a[n - 1]);
    }
    int i = 1, backtracks = 0;
    while (i <= limit && budget && backtracks < 200) {
      if (advance(i))
        i++;
      else {
        if (i == 1)
          break;
        i = max(1, i - 1 - (backtracks % 6 == 5));
        backtracks++;
      }
    }
    if (i <= limit)
      continue;
    solve_free(MT);
    recover(last_word);
    if (k[n] != (U)(n - 1))
      return true;
  }
  return false;
}
/* At 313 words no spare column fixes the leading limb. Reuse the
   same reduced matrix across independent end assignments, keeping
   the smallest leading limb. */
static bool choose_ends(U stream) {
  if (length > 465) {
    reseed(stream + n);
    return solve_ends();
  }
  if (n != 313)
    return solve_ends();
  U best[314], leader = UINT32_MAX;
  for (U t = 0; t < 16; t++) {
    poll_time();
    reseed(16 * stream + t);
    if (!solve_ends()) {
      if (!t)
        return false;
      continue;
    }
    if (!t || k[n] - (n - 1) < leader) {
      leader = k[n] - (n - 1);
      memcpy(best, k, sizeof best);
      if (leader < 10000000)
        break;
    }
  }
  memcpy(k, best, sizeof best);
  return true;
}

int span(U stream) {
  halves = NULL;
  static const int plan[][2] = {
      {313, 535},  {314, 465},  {315, 621},  {317, 621},
      {319, 621},  {397, 615},  {400, 926},  {401, 1050},
      {427, 1340}, {455, 1500}, {457, 1560}, {513, 1960},
      {569, 2080}, {573, 2180}, {597, 2340}, {619, 2340}};
  for (size_t j = 0; j < COUNT(plan); j++) {
    if (length > (size_t)plan[j][1])
      continue;
    layout(plan[j][0]);
    if (equations(0) && choose_ends(stream))
      return n;
    clear_matrix();
  }
  return 0;
}

int linear(U stream) { return solve_linear(stream, false); }
int exact_state(U stream) { return solve_linear(stream, true); }
