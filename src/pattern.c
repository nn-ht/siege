/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* Anchored templates for small Funge programs. A star stays on one row.
   The rest of the compiler never treats any source byte as a wildcard. */
#include "siege.h"

typedef struct {
  bool accepts[96];
} Cell;
typedef struct {
  Cell cells[PATTERN_MAX];
  int fixed, prefix, longest;
} Template;
static Template forms[64];
static L starters[96];
static int shortest, longest, budget;
/* Search scratch is released before the generic candidate verifier runs.
   The winning playfield must stay valid until then. */
static unsigned char *decoded;

static int literal(const unsigned char *p, size_t n, size_t *i) {
  if (*i == n)
    return -1;
  if (p[*i] == '\\' && ++*i == n)
    return -1;
  return symbol(p[(*i)++]);
}

static bool compile(Template *t, const unsigned char *p, size_t n, int limit) {
  if (!n)
    return false;
  int prefix = -1, fixed = 0;
  for (size_t i = 0; i < n;) {
    if (p[i] == '*') {
      if (prefix >= 0)
        return false;
      prefix = fixed;
      i++;
      continue;
    }
    if (fixed == limit || fixed == PATTERN_MAX)
      return false;
    Cell *c = &t->cells[fixed++];
    memset(c, 0, sizeof *c);
    if (p[i] == '?') {
      for (int j = 0; j < 95; j++)
        c->accepts[j] = true;
      i++;
    } else if (p[i] == '[') {
      i++;
      if (i == n || p[i] == ']')
        return false;
      while (i < n && p[i] != ']') {
        int a = literal(p, n, &i), b = a;
        if (i + 1 < n && p[i] == '-' && p[i + 1] != ']') {
          i++;
          b = literal(p, n, &i);
        }
        if (a < 0 || a > b)
          return false;
        for (int j = a; j <= b; j++)
          c->accepts[j] = true;
      }
      if (i == n)
        return false;
      i++;
    } else {
      int a = literal(p, n, &i);
      if (a < 0)
        return false;
      c->accepts[a] = true;
    }
  }
  t->longest = prefix < 0 ? fixed : limit;
  t->prefix = prefix < 0 ? fixed : prefix;
  t->fixed = fixed;
  return true;
}

static bool parse(const unsigned char *p, size_t n, int limit, int bytes,
                  bool list) {
  if (!n || limit < 1 || bytes < 3 || bytes > 14)
    return false;
  for (size_t j = 0; j < n; j++)
    if (p[j] != '\n' && (p[j] < 32 || p[j] > 126))
      return false;
  budget = bytes;
  memset(starters, 0, sizeof starters);
  shortest = limit;
  longest = 0;
  size_t used = 0;
  while (n) {
    const unsigned char *lf = list ? memchr(p, '\n', n) : NULL;
    size_t size = lf ? (size_t)(lf - p) : n;
    if (used == COUNT(forms) || !compile(&forms[used], p, size, limit))
      return false;
    const Template *t = &forms[used];
    shortest = min(shortest, max(1, t->fixed));
    longest = max(longest, t->longest);
    /* A leading star can be empty, even immediately before a literal LF. */
    for (int a = 0; a < 96; a++)
      if (!t->prefix || t->cells[0].accepts[a])
        starters[a] |= (L)1 << used;
    used++;
    if (!lf)
      break;
    p = lf + 1;
    n -= size + 1;
  }
  return true;
}

bool parse_pattern(const unsigned char *p, size_t n, int limit, int bytes) {
  return parse(p, n, limit, bytes, false);
}

bool parse_patterns(const unsigned char *p, size_t n, int limit, int bytes) {
  return parse(p, n, limit, bytes, true);
}

/* Source positions 0..112 use MT offsets no later than 622. No
   in-place twist dependency occurs before the 228th output word. */
static inline int cell(Bank *v, int j, int pos) {
  int i = pos * 2;
  U h = temp(v[i + 397][j] ^ twist(i ? v[i][j] : H, v[i + 1][j]));
  U l = temp(v[i + 398][j] ^ twist(v[i + 1][j], v[i + 2][j]));
  return bin96(h, l);
}
/* Most prefixes fail on the first few cells. Only start scalar generation
   if a gap actually crosses the boundary of the transposed calculation.
   All surviving templates at the current key share this lazy suffix. */
typedef struct {
  Generator gen;
  U key;
  int size;
  size_t capacity;
  unsigned char *data;
} Tail;

static inline int lookup(Bank *v, int j, int pos, Tail *tail) {
  if (pos < PATTERN_MAX)
    return cell(v, j, pos);
  if (!tail->size) {
    init_mt(&tail->gen, &tail->key, 1);
    for (int i = 0; i < PATTERN_MAX; i++)
      next_symbol(&tail->gen);
  }
  pos -= PATTERN_MAX;
  while (tail->size <= pos) {
    if (!(tail->size & 16383))
      poll_time();
    if ((size_t)tail->size == tail->capacity) {
      tail->capacity = tail->capacity ? 2 * tail->capacity : 128;
      tail->data = grow(tail->data, tail->capacity, 1);
    }
    tail->data[tail->size++] = (unsigned char)symbol(next_symbol(&tail->gen));
  }
  return tail->data[pos];
}
static int fit(const Template *t, Bank *v, int j, int end, Tail *tail) {
  const Cell *cells = t->cells;
  int fixed = t->fixed, prefix = t->prefix;
  end = min(end, t->longest);
  if (end < fixed)
    return 0;
  /* The first prefix cell was already checked by the dispatch mask. */
  for (int i = 1; i < prefix; i++)
    if (!cells[i].accepts[cell(v, j, i)])
      return 0;
  for (int n = fixed;; n++) {
    int gap = n - fixed, i = prefix;
    while (i < fixed && cells[i].accepts[lookup(v, j, i + gap, tail)])
      i++;
    if (i == fixed && n)
      return n;
    if (n == end || lookup(v, j, prefix + gap, tail) == 95)
      return 0;
  }
}
static int length_cap(int digits) {
  static const int caps[] = {0,     9,      99,      999,      9999,
                             99999, 999999, 9999999, 99999999, 999999999};
  if (digits < 1)
    return 0;
  return digits >= 10 ? INT_MAX : caps[digits];
}

int pattern_search(U first) {
  Bank *v = allocate(625, sizeof *v);
  Tail tail = {0};
  int best = budget + 1, len = 0, digits = 1;
  L boundary = 10;
  for (L start = first; start <= UINT32_MAX; start += LANES) {
    if (!((start - first) & 16383))
      poll_time();
    seed_bank(v, (U)start, 396 + 2 * min(longest, PATTERN_MAX));
    for (int j = 0; j < LANES && start + j <= UINT32_MAX; j++) {
      while (start + j >= boundary) {
        digits++;
        boundary *= 10;
      }
      /* Allow the space and require a strict improvement. Once even
         the shortest length no longer fits, later keys cannot win. */
      int d = best - digits - 2;
      int end = min(longest, length_cap(d));
      if (end < shortest)
        goto done;
      int n = 0;
      tail.key = (U)(start + j);
      tail.size = 0;
      for (L mask = starters[cell(v, j, 0)]; mask; mask &= mask - 1) {
        int id = (U)mask ? ctz((U)mask) : 32 + ctz((U)(mask >> 32));
        int hit = fit(&forms[id], v, j, end, &tail);
        if (hit) {
          n = hit;
          if (n == shortest)
            break;
          end = n - 1;
        }
      }
      if (!n)
        continue;
      len = n;
      best = digits + 2;
      for (int q = n; q >= 10; q /= 10)
        best++;
      unsigned char *buf = realloc(decoded, (size_t)n);
      if (!buf)
        give_up();
      decoded = buf;
      k[1] = (U)(start + j);
      for (int i = 0; i < n; i++) {
        int a = lookup(v, j, i, &tail);
        decoded[i] = (unsigned char)(a == 95 ? '\n' : a + 32);
      }
    }
  }
done:
  release(v);
  if (!len)
    return 0;
  set_source(decoded, (size_t)len);
  return 1;
}
