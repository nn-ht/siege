/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* Six overlapping repetitions plus a partial seventh. Search for
   changes to adjacent key words that cancel in several rows. */
#include "siege.h"
enum { n = 92, mid = 81, lo = 68 };
#include "frontier.h"
static U topLimit, rightStream;
static bool tight;
static void limit_top(Options *o) {
  U w = 0;
  for (U i = 0; i < o->size; i++)
    if (k[n] + o->d[i].fix - n < topLimit)
      o->d[w++] = o->d[i];
  o->size = w;
}
static void prefix(void) {
  a[0] = Z[0];
  b[1] = a[624] = rnd();
  for (int i = n; i <= 5 * n; i += n)
    a[i] = rnd();
  b[396] = rnd();
  for (int i = 1; i < lo; i++) {
    int j = i - (396 - 4 * n);
    do {
      k[i] = rnd();
      a[i] = advance(a[i - 1], i, k[i]);
      if (i > 1)
        b[i] = step(b[i - 1], i, a[i]);
      else
        Z[624] = z[624] = a[1];
      a[4 * n + i] = advance(a[4 * n + i - 1], 4 * n + i, k[i]);
      if (j > 0)
        b[396 + j] = step(b[395 + j], 396 + j, a[396 + j]);
    } while (j > 1 && (j & 1) && (size_t)(j / 2) < length &&
             (int)(((L)temp(twist(b[j - 1], b[j]) ^ b[396 + j]) * 96) >> 32) !=
                 symbol(src[j / 2]));
  }
  for (int i = 1; i < lo; i++)
    for (int j = i + n; j <= i + 5 * n; j += n)
      a[j] = advance(a[j - 1], j, k[i]);
}
typedef struct {
  U x[6];
  double score;
  int parent;
  U key;
} State;

ORDER(State, states)
#undef ORDER
static void sort_states(State *v, int count) {
  while (count > 16) {
    int j = divide_states(v, count);
    sort_states(v + j, count - j);
    count = j;
  }
  insert_states(v, count);
}
/* Extend the high-entropy columns in both directions. Each batch of
   32 guesses supplies one proposal to the next layer of the beam. */
static void frontier(int l, int h, int width, bool rev) {
  State *layer = allocate((size_t)(h - l + 2) * width, sizeof(State));
  State *next = grow(NULL, (size_t)width * 128, sizeof(State));
  for (int m = 0; m < 6; m++)
    layer[0].x[m] = a[(rev ? h : l - 1) + m * n];
  Options changes = {0};
  for (int g = 0; g <= h - l; g++) {
    int pos = rev ? h - g : l + g, c = pos - rev;
    State *prev = layer + width * g;
    int len = 0;
    for (int p = 0; p < (g ? width : 1); p++) {
      U xs[6], key = 0;
      for (int m = 0; m < 6; m++)
        xs[m] = rev ? prev[p].x[m] : advance(prev[p].x[m], pos + m * n, 0);
      U best = 0;
      for (int it = 0; it < 4096 * (g ? 1 : width); it++) {
        if (!(it & 16383))
          poll_time();
        U v = rnd();
        if (pos == n)
          v = n + v % topLimit;
        for (int m = 0; m < 5; m++)
          a[c + n * m] = rev ? retreat(xs[m], pos + m * n, v) : xs[m] + v;
        options(c, 5, a, Z, false, &changes);
        U count = changes.size;
        if (c == n - 1)
          for (U t = 0; t < changes.size; t++)
            if (v + changes.d[t].fix - n >= topLimit)
              count--;
        if (count > best) {
          best = count;
          key = v;
        }
        if ((it & 31) == 31) {
          State *s = next + len++;
          for (int m = 0; m < 6; m++)
            s->x[m] = rev ? retreat(xs[m], pos + m * n, key) : xs[m] + key;
          s->parent = p;
          s->key = key;
          s->score = prev[p].score + log2(best);
          best = 0;
        }
      }
    }
    shuffle(next, (size_t)len, sizeof *next);
    select_states(next, len, width);
    sort_states(next, width);
    memcpy(prev + width, next, (size_t)width * sizeof *next);
  }
  int id = 0;
  for (int g = h - l; g >= 0; g--) {
    int p = rev ? h - g : l + g;
    State *s = layer + width * (g + 1) + id;
    k[p] = s->key;
    for (int m = 0; m < 6; m++)
      a[p - rev + n * m] = s->x[m];
    id = s->parent;
  }
  release(changes.d);
  release(next);
  release(layer);
}
static bool combine(void) {
  U first = a[72 + 4 * n], second = a[5 * n], save[625], keys[n + 1];
  memcpy(save, a, sizeof save);
  memcpy(keys, k, sizeof keys);
  for (int i = 73; i <= mid; i++)
    a[i + 4 * n] = first = advance(first, i + 4 * n, k[i]);
  for (int i = n; i > mid; i--)
    second = retreat(second, i + 4 * n, k[i]);
  for (int i = lo; i <= 71; i++)
    options(i, 6, a, Z, true, op + i);
  op[72].size = 0;
  append(op + 72, 0, 0);
  for (int i = 73; i < mid; i++)
    options(i, 5, a, Z, false, op + i);
  a[mid + 4 * n] = second;
  for (int i = mid; i < n; i++) {
    if (i > mid)
      a[i + 4 * n] = advance(a[i - 1 + 4 * n], i + 4 * n, k[i]);
    options(i, 5, a, Z, false, op + i);
  }
  a[5 * n] = advance(a[5 * n - 1], 5 * n, k[n]);
  limit_top(op + n - 1);
  double bits[2] = {0};
  for (int i = lo; i < n; i++)
    bits[i >= mid] += log2(op[i].size);
  if (bits[0] + bits[1] < (tight ? 52 : 53.1) || bits[0] >= 64 ||
      bits[1] >= 64) {
    memcpy(a, save, sizeof save);
    return false;
  }
  List left = expand(lo, mid - 1, second, true),
       right = expand(mid, n - 1, first, false);
  enum { db = 24 };
  U *table = grow(NULL, 1u << db, sizeof *table);
  memset(table, 255, (1u << db) * sizeof *table);
  for (int j = 0; j < left.size; j++) {
    U *l = table + ((left.d[j].x * 2654435761u) >> (32 - db));
    if (*l == UINT32_MAX || left.d[*l].score < left.d[j].score)
      *l = j;
  }
  Options family[n + 1] = {{0}};
  for (int j = 0; j < right.size; j += lanes) {
    U v[lanes] = {0};
    int len = min(lanes, right.size - j);
    for (int i = 0; i < len; i++)
      v[i] = right.d[j + i].x;
    for (int i = 1; i <= lo; i++)
      for (int t = 0; t < lanes; t++)
        v[t] = (z[n + i] ^ f(v[t])) + k[i];
    for (int l = 0; l < len; l++) {
      U id = table[v[l] * 2654435761u >> (32 - db)];
      if (id == UINT32_MAX || left.d[id].x != v[l])
        continue;
      L code = left.d[id].code;
      for (int i = lo; i < mid; i++)
        apply(i, op + i, &code);
      code = right.d[j + l].code;
      for (int i = n - 1; i >= mid; i--)
        apply(i, op + i, &code);
      origA[0] = z[0];
      for (int i = 1; i <= MT; i++)
        origA[i] = mix(origA[i - 1], i) + k[(i - 1) % n + 1];
      assert(origA[n] == right.d[j + l].x && origA[2 * n] == save[5 * n]);
      for (int i = lo; i < n; i++) {
        if (i != 72)
          options(i, i < 72 ? 7 : 6, origA, z, false, family + i);
        else {
          family[i].size = 0;
          append(family + i, 0, 0);
        }
      }
      limit_top(family + n - 1);
      if (batch(family, 0, 1))
        return true;
      memcpy(k, keys, sizeof keys);
    }
  }
  for (int i = lo; i < n; i++)
    release(family[i].d);
  release(table);
  release(left.d);
  release(right.d);
  memcpy(a, save, sizeof save);
  return false;
}
static bool compat(U x, U y, U mask) {
  if ((x ^ y) & 2)
    return false;
  U u = f(x), v = f(y);
  if ((u ^ v) & mask)
    return false;
  for (U q = mask; q; q = (q - 1) & mask) {
    if (fi(u ^ q) - x != fi(v ^ q) - y)
      return false;
    if (fi(u ^ q ^ H) - x != fi(v ^ q ^ H) - y)
      return false;
  }
  return true;
}
static bool same(int i, int offset, U mask) {
  return compat(a[i], a[i + offset], mask);
}
typedef struct {
  U first, last;
} Pair;
static bool prepare(U stream) {
  reseed(9242u + stream);
  prefix();
  U m68 = 524416;
  U m69 = 0;
  U m70 = 67111424;
  U m74 = 134218306, m75 = 0;
  for (int loop = 0;; loop++) {
    poll_time();
    prefix();
    bool ok = false;
    for (int z = 0; z < 8192 && !ok; z++) {
      for (int i = 68; i <= 70; i++) {
        k[i] = rnd();
        a[i] = advance(a[i - 1], i, k[i]);
        a[i + 368] = advance(a[i + 367], i + 368, k[i]);
      }
      if (!same(68, 368, m68) || !same(69, 368, m69) || !same(70, 368, m70))
        continue;
      for (int att = 0; att < 6000 && !ok; att++) {
        k[71] = rnd();
        k[72] = rnd();
        for (int i = 624; i > 620; i--)
          a[i - 1] = retreat(a[i], i, k[i - 552]);
        if (!same(68, 552, m68) || !same(69, 552, m69) || !same(70, 552, m70))
          continue;
        for (int i = 71; i <= 72; i++) {
          a[i] = advance(a[i - 1], i, k[i]);
          a[i + 368] = advance(a[i + 367], i + 368, k[i]);
        }
        if (!same(71, 368, 0) || !same(71, 552, 0))
          continue;
        for (int tries = 0; tries < 4096; tries++) {
          for (int i = 73; i <= 75; i++) {
            k[i] = rnd();
            a[i] = advance(a[i - 1], i, k[i]);
            a[i + 368] = advance(a[i + 367], i + 368, k[i]);
          }
          if (!same(73, 368, 0) || !same(74, 368, m74) || !same(75, 368, m75))
            continue;
          ok = true;
          break;
        }
      }
    }
    if (ok) {

      break;
    }
    if (loop == 450)
      return false;
  }
  for (int i = 620; i > 552; i--)
    a[i - 1] = retreat(a[i], i, k[i - 552]);
  int ends[3] = {184, 276, 460};
  Pair *candidates[3];
  U counts[3] = {0};
  for (int which = 0; which < 3; which++) {
    int p = ends[which];
    candidates[which] = grow(NULL, 125016, sizeof(Pair));

    U tries = 0;
    U offset = rnd();
    for (;;) {
      if (++tries == 1u << 27 || counts[which] >= 125000)
        break;
      if (!(tries & 0xffff))
        poll_time();
      U bad[16];
      U off = offset;
      offset += 16;
      for (int l = 0; l < 16; l++) {
        U y = off + l, fail = 0;
        for (int i = 68; i <= 70; i++) {
          fail |= (y ^ a[i]) & 2;
          U v = f(y);
          fail |= (v ^ f(a[i])) & (i == 68 ? m68 : i == 69 ? m69 : m70);
          y = (v ^ Z[p + i + 1]) + k[i + 1];
        }
        bad[l] = fail | ((y ^ a[71]) & 2);
      }
      for (int l = 0; l < 16; l++)
        if (!bad[l]) {
          a[p + 68] = off + l;
          if (!same(68, p, m68))
            continue;
          a[p + 69] = advance(a[p + 68], p + 69, k[69]);
          if (!same(69, p, m69))
            continue;
          a[p + 70] = advance(a[p + 69], p + 70, k[70]);
          if (!same(70, p, m70))
            continue;
          for (int i = 71; i <= 72; i++)
            a[p + i] = advance(a[p + i - 1], p + i, k[i]);
          if (!same(71, p, 0))
            continue;
          candidates[which][counts[which]++] = (Pair){a[p + 68], a[p + 72]};
        }
    }

    if (counts[which] < 100)
      return false;
  }
  reseed(9288);
  U m76 = 196608;
  Options opts = {0};
  for (int tries = 0;; tries++) {
    if (!(tries & 0xffff))
      poll_time();
    if (tries == 155000000) {

      return false;
    }
    for (int i = 73; i <= 77; i++) {
      k[i] = rnd();
      a[i] = advance(a[i - 1], i, k[i]);
      a[i + 368] = advance(a[i + 367], i + 368, k[i]);
    }
    if (!same(73, 368, 0) || !same(74, 368, m74) || !same(75, 368, m75) ||
        !same(76, 368, m76) || !same(77, 368, 0))
      continue;

    int t = 0;
    for (; t < 3; t++) {
      int p = ends[t];
      bool found = false;
      for (U idx = 0; idx < counts[t]; idx++) {
        U first = candidates[t][idx].first, last = candidates[t][idx].last;
        a[p + 73] = advance(last, p + 73, k[73]);
        if (!same(73, p, 0))
          continue;
        a[p + 74] = advance(a[p + 73], p + 74, k[74]);
        if (!same(74, p, m74))
          continue;
        a[p + 75] = advance(a[p + 74], p + 75, k[75]);
        if (!same(75, p, m75))
          continue;
        a[p + 76] = advance(a[p + 75], p + 76, k[76]);
        if (!same(76, p, m76))
          continue;
        a[p + 77] = advance(a[p + 76], p + 77, k[77]);
        if (!same(77, p, 0))
          continue;
        a[p + 68] = first;
        for (int i = 68; i > 0; i--)
          a[p + i - 1] = retreat(a[p + i], p + i, k[i]);
        for (int i = 69; i <= 72; i++)
          a[p + i] = advance(a[p + i - 1], p + i, k[i]);
        found = true;
        break;
      }
      if (!found)
        break;
    }
    if (t == 3) {
      int best = 0;
      Local fnd;
      U pick[5];
      int nrow = 0;
      for (int p0 = 0; p0 <= 460; p0 += n) {
        if (p0 == n)
          continue;
        pick[nrow] = advance(a[p0 + 77], p0 + 78, 0);
        fnd.mask[nrow++] = Z[p0 + 79];
      }
      for (int q = 0; q < 8000; ++q) {
        U k0 = rnd();
        for (int r = 0; r < 5; r++) {
          fnd.prev[r] = pick[r] + k0;
          fnd.x[r] = f(fnd.prev[r]);
          fnd.w[r] = fnd.x[r] ^ fnd.mask[r];
        }
        opts.size = 0;
        find(&fnd, 5, 0, 1, &opts);
        best = max(best, (int)opts.size);
        if (best >= 12)
          break;
      }

      if (best < 12 && tries < 110000000)
        continue;

      break;
    }
  }

  for (int i = 0; i < 3; i++)
    release(candidates[i]);
  release(opts.d);
  target = b[396];
  U old[625];
  memcpy(old, a, sizeof old);
  const int order[] = {2, 3, 4, 5, 0, 1};
  for (int r = 0; r < 6; r++)
    for (int i = lo; i <= n; i++) {
      int u = (i > mid && r >= 4) ? 9 - r : r;
      int j = i + order[u] * n;
      a[i + r * n] = old[j];
      Z[i + r * n] = z[j];
    }
  frontier(78, 80, tight ? 380 : 240, false);
  reseed(rightStream);
  frontier(85, 92, tight ? 555 : 380, true);
  return true;
}
typedef struct {
  U count, key;
} Proposal;
static int compare(const void *p, const void *q) {
  const Proposal *x = p, *y = q;
  if (x->count != y->count)
    return x->count > y->count ? -1 : 1;
  return (y->key > x->key) - (y->key < x->key);
}
int beam(U stream) {
  memset(op, 0, sizeof op);
  memcpy(Z, z, sizeof Z);
  tight = !(stream & 1);
  stream /= 2;
  topLimit = tight ? 25156639u : 2515663951u;
  rightStream = tight ? 9321u + stream : 9293u;
  if (!prepare(stream))
    return 0;
  reseed((tight ? 90321u : 92014u) + stream);
  int count = tight ? 3200000 : 1200000;
  Proposal *pool = grow(NULL, count, sizeof *pool);
  Options opts = {0};
  for (int w = 0; w < count; w++) {
    if (!(w & 16383))
      poll_time();
    U key = rnd();
    for (int j = 80; j <= 80 + 4 * n; j += n)
      a[j] = advance(a[j - 1], j, key);
    options(80, 5, a, Z, false, &opts);
    pool[w] = (Proposal){opts.size, key};
  }
  qsort(pool, count, sizeof *pool, compare);
  for (int i = 0; i < (tight ? 80000 : 29000); i++) {
    poll_time();
    k[80] = pool[i].key;
    for (int j = 80; j <= 80 + 4 * n; j += n)
      a[j] = advance(a[j - 1], j, k[80]);
    if (lift_four(81, n, Z) && combine())
      return n;
  }
  return 0;
}
