/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* Search periodic keys directly in the projected state. The total
   dimension can still be large when a three-word window has only a few
   free bits. Three consecutive B words determine one adjusted key word.
   Intersect the possible values at indices separated by a trial period. */
#include "siege.h"

typedef struct {
  U v[3];
} Window;
typedef struct {
  U *values;
  U count;
} Values;
enum { MAX_LOCAL = 18, COLUMN_CAP = 256 };
static int compare_words(const void *p, const void *q) {
  U x = *(const U *)p, y = *(const U *)q;
  return (x > y) - (x < y);
}
static U column(int i, Window x) {
  U prev = (x.v[1] + i - 1) ^ g(x.v[0]);
  U curr = (x.v[2] + i) ^ g(x.v[1]);
  return curr - mix(prev, i);
}
static Window toggle(Window x, Window y) {
  for (int i = 0; i < 3; i++)
    x.v[i] ^= y.v[i];
  return x;
}
static Values possibilities(int pos, const U *projection, int dim,
                            bool single) {
  int stride = 1 + dim / 32;
  Window input[1201] = {{{0}}};
  /* Transpose three groups of 32 bit expressions. Index zero is the
     particular solution with all free variables set to zero. */
  for (int j = single ? 2 : 0; j < 3; j++)
    for (int h = 0; h < 32; h++) {
      const U *p = projection + ((pos + j - 3) * 32 + h) * stride;
      for (int i = 0; i < stride; i++)
        for (U bits = p[i]; bits; bits &= bits - 1)
          input[i * 32 + ctz(bits)].v[j] ^= 1u << h;
    }
  Window pivots[96] = {{{0}}}, independent[MAX_LOCAL];
  int size = 0;
  for (int i = 1; i <= dim; i++) {
    Window w = input[i];
    for (int j = 2; j >= 0; j--) {
      while (w.v[j]) {
        int h = 32 * j + msb(w.v[j]);
        if (pivots[h].v[j])
          w = toggle(w, pivots[h]);
        else {
          if (size == MAX_LOCAL)
            return (Values){0};
          independent[size++] = pivots[h] = w;
          w = (Window){{0}};
        }
      }
    }
  }
  U count = 1u << size;
  U *values = grow(NULL, count, sizeof(U));
  Window sample = input[0];
  for (U t = 0; t < count; t++) {
    if (t)
      sample = toggle(sample, independent[ctz(t)]);
    values[t] = single ? sample.v[2] : column(pos, sample);
  }
  qsort(values, count, sizeof(U), compare_words);
  U kept = 1;
  for (U i = 1; i < count; i++)
    if (values[i] != values[kept - 1])
      values[kept++] = values[i];
  return (Values){values, kept};
}
static U intersection(U *dst, const U *x, U nx, Values y) {
  U i = 0, j = 0, w = 0;
  while (i < nx && j < y.count) {
    if (x[i] < y.values[j])
      i++;
    else if (x[i] > y.values[j])
      j++;
    else {
      dst[w++] = x[i++];
      j++;
    }
  }
  return w;
}

/* A column candidate alone does not capture its overlap with adjacent
   columns. Propagate A and B in parallel to reject inconsistent paths. */
typedef struct {
  U (*candidates)[COLUMN_CAP], counts[MT];
  Values states[MT];
  int period;
  L budget;
  bool found;
  U best[MT];
} Walk;
static bool contains(Values v, U word) {
  U lo = 0, hi = v.count;
  while (lo < hi) {
    U mid = lo + (hi - lo) / 2;
    if (v.values[mid] < word)
      lo = mid + 1;
    else
      hi = mid;
  }
  return lo < v.count && v.values[lo] == word;
}
static void walk(Walk *s, int i, U prev_a, U prev_b) {
  if (!s->budget)
    return;
  if (!(--s->budget & 0x3ffff))
    poll_time();
  int p = s->period;
  if (i == p + 4) {
    if (!check(p))
      return;
    int j = p;
    while (j > 1 && s->best[j] == k[j])
      j--;
    if (!s->found || k[j] - (j - 1) < s->best[j] - (j - 1))
      memcpy(s->best + 1, k + 1, (size_t)p * sizeof(U));
    s->found = true;
    return;
  }
  int slot = (i - 1) % p;
  U offset = mix(prev_a, i), mask = g(prev_b);
  if (i + p > 623) {
    /* The column occurs only once among K[4..623]. Reconstruct it
       directly by visiting its possible output states. */
    for (U j = 0; j < s->states[i].count && s->budget; j++) {
      U bx = s->states[i].values[j], ax = (bx + i) ^ mask;
      k[slot + 1] = ax - offset;
      walk(s, i + 1, ax, bx);
    }
    return;
  }
  for (U j = 0; j < s->counts[slot] && s->budget; j++) {
    U word = s->candidates[slot][j], ax = offset + word, bx = (ax ^ mask) - i;
    if (!contains(s->states[i], bx))
      continue;
    k[slot + 1] = word;
    walk(s, i + 1, ax, bx);
  }
}
/* A long gap of unrepeated columns can make the forward walk
   impractical. Filter local windows independently instead. An assignment
   to a window must generate a column that also occurs at its partner.
   Common bits over this superset are necessary for the trial period. */
static void bind_repeats(Walk *s, int p, const U *projection, int dim,
                         FixedBits *fixed) {
  L work = 4000000;
  if (p < 312 || p >= 620)
    return;
  for (int j = 4; j + p <= 623; j++) {
    poll_time();
    int slot = (j - 1) % p;
    Values allowed = {s->candidates[slot], s->counts[slot]};
    for (int i = j; i <= 623; i += p) {
      Values *x = s->states + i - 2;
      for (int h = 0; h < 3; h++)
        if (!x[h].count) {
          x[h] = possibilities(i - 2 + h, projection, dim, true);
          if (!x[h].count)
            return;
        }
      L cost = (L)x[0].count * x[1].count * x[2].count;
      if (cost > work)
        continue;
      work -= cost;
      Window mask = {{UINT32_MAX, UINT32_MAX, UINT32_MAX}}, base = {{0}};
      bool found = false;
      for (U u = 0; u < x[0].count; u++)
        for (U v = 0; v < x[1].count; v++)
          for (U w = 0; w < x[2].count; w++) {
            Window t = {{x[0].values[u], x[1].values[v], x[2].values[w]}};
            if (!contains(allowed, column(i, t)))
              continue;
            if (!found)
              base = t;
            found = true;
            for (int h = 0; h < 3; h++)
              mask.v[h] &= ~(t.v[h] ^ base.v[h]);
          }
      if (!found)
        return;
      for (int h = 0; h < 3; h++) {
        int at = i - 2 + h;
        fixed->mask[at] |= mask.v[h];
        fixed->value[at] |= mask.v[h] & base.v[h];
      }
    }
  }
  fixed->period = p;
}
/* Return a positive key length on success. A negative result gives
   the first period that was not rigorously ruled out. */
int short_period(const U *projection, int dim, FixedBits *fixed) {
  if (dim > 1200)
    return 0;
  Values possible[624] = {{0}};
  U *buffer = grow(NULL, 1u << MAX_LOCAL, sizeof(U));
  Walk s = {0};
  s.candidates = grow(NULL, 624, sizeof *s.candidates);
  int solution = -1;
  bool exact = true;
  L entries = 0;
  for (int period = 1; period <= 620; period++) {
    poll_time();
    if (exact)
      solution = -period;
    bool viable = true;
    for (int j = 4; j < 4 + period && j + period <= 623; j++) {
      int slot = (j - 1) % period;
      U total = 0;
      for (int i = j; i <= 623; i += period) {
        if (!possible[i].count) {
          if (entries > 1u << 24)
            goto done;
          possible[i] = possibilities(i, projection, dim, false);
          if (!possible[i].count)
            goto done;
          entries += possible[i].count;
        }
        if (i == j) {
          total = possible[i].count;
          memcpy(buffer, possible[i].values, total * sizeof(U));
        } else
          total = intersection(buffer, buffer, total, possible[i]);
        if (!total)
          break;
      }
      if (!total) {
        viable = false;
        break;
      }
      if (total > COLUMN_CAP) {
        exact = false;
        viable = false;
        break;
      }
      s.counts[slot] = total;
      memcpy(s.candidates[slot], buffer, total * sizeof(U));
    }
    if (!viable)
      continue;
    for (int i = 2; i <= period + 3; i++)
      if (!s.states[i].count) {
        s.states[i] = possibilities(i, projection, dim, true);
        if (!s.states[i].count)
          goto done;
      }
    L possibilities_count = 1;
    for (int i = 624 - period; i <= period + 3; i++) {
      possibilities_count *= s.states[i].count;
      if (possibilities_count > 65536) {
        if (exact)
          bind_repeats(&s, period, projection, dim, fixed);
        goto done;
      }
    }
    s.period = period;
    s.budget = 5000000;
    for (U i = 0; i < s.states[2].count && s.budget; i++)
      for (U j = 0; j < s.states[3].count && s.budget; j++) {
        U b2 = s.states[2].values[i], b3 = s.states[3].values[j];
        walk(&s, 4, (b3 + 3) ^ g(b2), b3);
      }
    if (!s.budget)
      exact = false;
    if (s.found) {
      solution = period;
      memcpy(k + 1, s.best + 1, (size_t)period * sizeof(U));
      if (exact)
        verdict = MINIMUM;
      break;
    }
  }
  if (solution < 0 && exact)
    solution = -621;
done:
  for (int i = 2; i <= 623; i++) {
    release(possible[i].values);
    release(s.states[i].values);
  }
  release(s.candidates);
  release(buffer);
  return solution;
}
