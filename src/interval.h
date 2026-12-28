/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* Resolve the exact 53-bit symbol intervals after mandatory elimination.
   Bit zero of each projected row is its constant term. Other bits are
   coefficients of the remaining independent state variables. */

enum { STATE_BITS = (MT - 1) * 32, SAMPLES = 4361 };
typedef struct {
  L bound[2];
  int first, anchor;
  U *bit[54];
} Interval;
typedef struct {
  int base;
  U *row;
} Decision;
static U *representation, *basis;
static int *history, variables, stride, used;
static bool *assigned;
static Interval *interval;
static Key incumbent;

static void add_words(U *restrict dst, const U *restrict p, int size) {
  for (int i = 0; i < size; i++)
    dst[i] ^= p[i];
}
static void flip(U *p, int pos) { p[pos / 32] ^= 1u << (pos % 32); }
static U *expression(int i, int h) {
  return representation + ((i - 1) * 32 + h) * stride;
}
/* Forward substitution once for all right hand sides. Each original
   state bit becomes an affine form in the independent variables. */
static void project(void) {
  int count = 0;
  variables = STATE_BITS - rank_count;
  stride = variables / 32 + 1;
  representation = allocate(STATE_BITS, (size_t)stride * sizeof(U));
  for (int i = 1; i < MT; i++) {
    if (!(i & 15))
      poll_time();
    for (int h = 0; h < 32; h++) {
      U *dst = expression(i, h);
      const Equation *p = pivot[i][h];
      if (!p) {
        flip(dst, ++count);
        continue;
      }
      dst[0] = p->c[0];
      for (int j = 1; j <= i; j++) {
        U v = p->c[j];
        if (j == i)
          v ^= 1u << h;
        for (; v; v &= v - 1)
          add_words(dst, expression(j, ctz(v)), count / 32 + 1);
      }
    }
  }
  assert(count == variables);
  clear_matrix();
}
/* In each outer third take the low end as the origin. Reflect the high
   third, and reflect the lower of the two central half-intervals. Each
   test is now an unsigned comparison with an inclusive upper bound.
   Find both central endpoints separately to account for rounding. */
static L endpoint(int d, int first, int anchor) {
  int bits = 53 - first;
  L mask = (UINT64_C(1) << bits) - 1;
  L base = ((L)(d / 3) << 48) | ((L)(first == 7 ? 2 - anchor : anchor) << bits);
  L lo = 0, hi = mask;
  while (lo < hi) {
    L m = (lo + hi + 1) / 2;
    L x = base | (anchor ? mask - m : m);
    if (bin96((U)(x >> 26) << 5, (U)x << 6) == d)
      lo = m;
    else
      hi = m - 1;
  }
  return lo;
}
static U *coordinate(int j, int bit) {
  Interval *q = interval + j;
  if (q->bit[bit])
    return q->bit[bit];
  Equation eq = {{0}};
  if (bit < 53) {
    trace(&eq, 2 * j + (bit >= 27), top[bit < 27 ? bit : bit - 27]);
    if (q->first == 6)
      eq.c[0] ^= q->anchor;
    else
      trace(&eq, 2 * j, top[6]);
  } else
    trace(&eq, 2 * j, top[6]); /* central orientation */
  U *dst = q->bit[bit] = allocate(stride, sizeof(U));
  dst[0] = eq.c[0];
  for (int i = 1; i < MT; i++)
    for (U v = eq.c[i]; v; v &= v - 1)
      add_words(dst, expression(i, ctz(v)), stride);
  return dst;
}
static void undo(int mark) {
  while (used > mark)
    assigned[history[--used]] = false;
}
/* Return the value of an implied bit, or 2 for a free one. An input
   of 0 or 1 for choose also binds a free bit to that value. */
static int reduce(const U *row, int choose) {
  U tmp[STATE_BITS / 32 + 1];
  memcpy(tmp, row, (size_t)stride * sizeof(U));
  for (int i = stride - 1; i >= 0; i--) {
    while (tmp[i]) {
      int h = 32 * i + msb(tmp[i]);
      if (!h)
        return 1;
      U *p = basis + h * stride;
      if (!assigned[h]) {
        if (choose == 2)
          return 2;
        tmp[0] ^= (U)choose;
        memcpy(p, tmp, (size_t)(i + 1) * sizeof(U));
        assigned[h] = true;
        history[used++] = h;
        return choose;
      }
      add_words(tmp, p, i + 1);
    }
  }
  return 0;
}
/* Reduce the comparison from most significant bit to least. On a
   free bit under a 1 in the bound, 0 satisfies the whole comparison
   and 1 continues to the next position. */
static int inspect(int j, U **branch, bool greedy) {
  Interval *q = interval + j;
  int anchor = q->anchor;
  for (int h = q->first; h < 53; h++) {
    int shift = 52 - h;
    if (anchor == 2 && ((q->bound[0] ^ q->bound[1]) >> shift)) {
      U *orientation = coordinate(j, 53);
      anchor = reduce(orientation, greedy ? 0 : 2);
      if (anchor == 2) {
        *branch = orientation;
        return 0;
      }
    }
    int bound = (int)(q->bound[anchor & 1] >> shift) & 1;
    U *row = coordinate(j, h);
    int t = reduce(row, greedy || !bound ? 0 : 2);
    if (t == 2) {
      *branch = row;
      return 0;
    }
    if (t != bound)
      return t < bound ? 1 : -1;
  }
  return 1;
}
static U dot(const U *p, const U *v, int size) {
  U t = 0;
  for (int j = 0; j < size; j++)
    t ^= p[j] & v[j];
  return parity(t);
}
static void record(const U *choice) {
  U v[STATE_BITS / 32 + 1];
  memcpy(v, choice, (size_t)stride * sizeof(U));
  v[0] |= 1;
  for (int h = 1; h <= variables; h++)
    if (assigned[h]) {
      if (dot(basis + h * stride, v, h / 32 + 1))
        flip(v, h);
    }
  b[0] = H;
  for (int i = 1; i < MT; i++) {
    U word = 0;
    for (int h = 0; h < 32; h++)
      word |= dot(expression(i, h), v, stride) << h;
    b[i] = word;
  }
  int size = key_for_state(1);
  if (incumbent.size && size > incumbent.size)
    return;
  if (size == incumbent.size) {
    int i = size - 1;
    while (i > 0 && k[i + 1] - i == incumbent.limb[i])
      i--;
    if (k[i + 1] - i >= incumbent.limb[i])
      return;
  }
  incumbent.size = size;
  for (int i = 0; i < size; i++)
    incumbent.limb[i] = k[i + 1] - i;
}
static int result(void) {
  for (int i = 0; i < incumbent.size; i++)
    k[i + 1] = incumbent.limb[i] + i;
  return incumbent.size;
}
static void enumerate_space(bool all) {
  U choice[STATE_BITS / 32 + 1] = {0};
  for (;;) {
    poll_time();
    record(choice);
    if (!all)
      return;
    int h = 1;
    while (h <= variables) {
      if (!assigned[h]) {
        flip(choice, h);
        if ((choice[h / 32] >> (h % 32)) & 1)
          break;
      }
      h++;
    }
    if (h > variables)
      break;
  }
}
/* Try high-volume subintervals first. Move a conflicting symbol earlier
   on each restart. No conclusive rejection can be made in this phase. */
static bool greedy_intervals(int m, int *perm) {
  unsigned char *bad = allocate(m, 1);
  for (int trial = 0; trial < 160; trial++) {
    undo(0);
    int lost = 0;
    for (int j = 0; j < m; j++) {
      if (!(j & 127))
        poll_time();
      U *ignored;
      int id = perm[j], mark = used;
      if (inspect(id, &ignored, true) < 0) {
        undo(mark);
        bad[id] = 1;
        lost++;
      }
    }
    if (!lost) {
      enumerate_space(false);
      return true;
    }
    int pos = 0;
    for (int j = 0; j < m; j++)
      if (bad[perm[j]]) {
        int t = perm[j];
        perm[j] = perm[pos];
        perm[pos++] = t;
      }
    shuffle(perm, pos, sizeof(int));
    if (trial % 40 == 39) {
      shuffle(perm, m, sizeof(int));
      memset(bad, 0, (size_t)m);
    }
  }
  undo(0);
  return false;
}
/* Once propagation stops at the root, remove the newly fixed variables
   from the local period search. No branch choices have been made yet. */
static int periodic_solution(FixedBits *fixed) {
  int dim = variables - used;
  if (dim > 1200)
    return 0;
  int words = 1 + dim / 32, count = 0;
  U *map = allocate(variables + 1, (size_t)words * sizeof(U));
  map[0] = 1;
  for (int h = 1; h <= variables; h++) {
    U *dst = map + h * words;
    if (!assigned[h]) {
      flip(dst, ++count);
      continue;
    }
    U *row = basis + h * stride;
    for (int j = 0; j <= h / 32; j++) {
      U t = row[j];
      if (j == h / 32)
        t ^= 1u << (h % 32);
      for (; t; t &= t - 1)
        add_words(dst, map + (j * 32 + ctz(t)) * words, words);
    }
  }
  assert(count == dim);
  U *sub = allocate(STATE_BITS, (size_t)words * sizeof(U));
  for (int i = 0; i < STATE_BITS; i++) {
    U *p = representation + i * stride;
    for (int j = 0; j < stride; j++)
      for (U bits = p[j]; bits; bits &= bits - 1)
        add_words(sub + i * words, map + (32 * j + ctz(bits)) * words, words);
  }
  int size = short_period(sub, dim, fixed);
  release(sub);
  release(map);
  return size;
}
/* Propagate every forced comparison to a fixed point before branching. */
static bool propagate(int m, const int *perm, U **branch) {
  for (;;) {
    int start = used;
    U *next = NULL;
    for (int i = 0; i < m; i++) {
      if (!(i & 127))
        poll_time();
      U *row = NULL;
      if (inspect(perm[i], &row, false) < 0)
        return false;
      if (row && variables <= 1200) {
        /* First test whether equality at the current upper bound can
           possibly satisfy the suffix of this comparison. If it cannot,
           taking the strict branch is mandatory. */
        int mark = used;
        reduce(row, 1);
        U *unused = NULL;
        bool impossible = inspect(perm[i], &unused, false) < 0;
        undo(mark);
        if (impossible) {
          reduce(row, 0);
          continue;
        }
      }
      if (row && !next)
        next = row;
    }
    if (!next || used == start) {
      *branch = next;
      return true;
    }
  }
}

static void explore(int m, const int *perm, Decision *stack, bool all) {
  int base = used, depth = 0;
  for (;;) {
    U *next = NULL;
    if (propagate(m, perm, &next)) {
      if (next) {
        stack[depth++] = (Decision){used, next};
        reduce(next, 0);
        continue;
      }
      enumerate_space(all);
      if (!all)
        break;
    }
    if (!depth)
      break;
    Decision p = stack[--depth];
    undo(p.base);
    reduce(p.row, 1);
  }
  undo(base);
}

/* For periods p >= 312 a key column is repeated at most twice. Once
   all periods shorter than p are excluded, only the first 624-p and
   last 626-p B words matter for periodicity and the leading key word.
   Bind an independent basis of those bits. The middle may have hundreds
   of free dimensions, but it needs just one feasible completion per
   boundary assignment, unless a decimal boundary is crossed. */
static bool boundaries(int first, int m, const int *perm, Decision *stack,
                       bool single) {
  enum { CAP = 16 };
  if (first < 312 || first > 623)
    return false;
  U *forms[CAP];
  int base = used, count = 0;
  for (int i = 1; i < MT; i++) {
    if (i > MT - first && i < first - 2)
      continue;
    for (int h = 0; h < 32; h++) {
      U *p = expression(i, h);
      if (reduce(p, 2) == 2) {
        reduce(p, 0);
        if (count == CAP) {
          undo(base);
          return false;
        }
        forms[count++] = p;
      }
    }
  }
  undo(base);
  if (verbose)
    fprintf(stderr, "period %s %d, %d independent boundary bits, ",
            single ? "=" : ">=", first, count);
  for (U t = 0; t < (1u << count); t++) {
    if (!(t & 255))
      poll_time();
    for (int h = 0; h < count; h++)
      reduce(forms[h], (t >> h) & 1);
    for (int i = 1; i < MT; i++) {
      if (i > MT - first && i < first - 2)
        continue;
      U word = 0;
      for (int h = 0; h < 32; h++) {
        int bit = reduce(expression(i, h), 2);
        assert(bit != 2);
        word |= (U)bit << h;
      }
      b[i] = word;
    }
    int size = key_for_state(first);
    if ((!single || size == first) && size < MT &&
        (!incumbent.size || size < incumbent.size ||
         (size == incumbent.size &&
          k[size] - (size - 1) < incumbent.limb[size - 1])))
      explore(m, perm, stack, false);
    undo(base);
  }
  if (single && incumbent.size != first)
    return false;
  if (!incumbent.size)
    explore(m, perm, stack, false);
  if (!incumbent.size)
    return true;
  /* Prove the number of digits even if the free middle is nonunique. */
  Key floor_key = {.size = incumbent.size};
  floor_key.limb[incumbent.size - 1] = incumbent.limb[incumbent.size - 1];
  char digits[MAX_DIGITS];
  size_t lower = decimal(&floor_key, digits);
  return decimal(&incumbent, digits) == lower;
}

static int intervals(bool all) {
  int m = (int)length;
  project();

  basis = allocate(variables + 1, (size_t)stride * sizeof(U));
  history = allocate(variables, sizeof(int));
  assigned = allocate(variables + 1, sizeof(bool));
  interval = allocate(m, sizeof(Interval));
  Decision *stack = allocate(variables, sizeof(Decision));
  int *perm = allocate(m, sizeof(int));
  used = 0;
  incumbent.size = 0;
  for (int j = 0; j < m; j++) {
    int d = symbol(src[j]);
    Interval *q = interval + j;
    q->first = d % 3 == 1 ? 7 : 6;
    q->anchor = d % 3 == 1 ? 2 : d % 3 == 2;
    for (int t = 0; t < 2; t++)
      if (q->anchor == 2 || q->anchor == t)
        q->bound[t] = endpoint(d, q->first, t);
    perm[j] = j;
  }
  if (!all && variables > 1000 && greedy_intervals(m, perm))
    return result();
  U *next = NULL;
  if (!propagate(m, perm, &next)) {
    verdict = UNREACHABLE;
    return 0;
  }
  FixedBits fixed = {0};
  int size = periodic_solution(&fixed);
  if (size > 0 && (!all || verdict == MINIMUM))
    return size;
  if (fixed.period) {
    int mark = used;
    for (int j = 1; j < MT; j++)
      for (U bits = fixed.mask[j]; bits; bits &= bits - 1) {
        int h = ctz(bits);
        reduce(expression(j, h), (fixed.value[j] >> h) & 1);
      }
    if (boundaries(fixed.period, m, perm, stack, true)) {
      verdict = MINIMUM;
      return result();
    }
    undo(mark);
  }
  if (size < 0 && boundaries(-size, m, perm, stack, false)) {
    verdict = incumbent.size ? MINIMUM : UNREACHABLE;
    return result();
  }
  if (!incumbent.size || all)
    explore(m, perm, stack, all);
  if (all || !incumbent.size)
    verdict = incumbent.size ? MINIMUM : UNREACHABLE;
  return result();
}
