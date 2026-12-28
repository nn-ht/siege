/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* Private to the two beam searches. Each translation unit specializes
   the arrays and loops for its period n and first mutable column lo. */
enum { lanes = 128, prefix_rows = 396 / n };
static U Z[625], origA[625], target;
static U advance(U x, int i, U u) { return (Z[i] ^ f(x)) + u; }
static U retreat(U x, int i, U u) { return fi(Z[i] ^ (x - u)); }

typedef struct {
  U size, capacity;
  Delta *d;
} Options;
static Options op[n + 1];
static void append(Options *o, U add, U fix) {
  if (o->size == o->capacity) {
    o->capacity = o->capacity ? 2 * o->capacity : 16;
    o->d = grow(o->d, o->capacity, sizeof(Delta));
  }
  o->d[o->size++] = (Delta){add, fix};
}
typedef struct {
  U prev[7], x[7], mask[7], w[7];
} Local;
static void find(const Local *c, int rows, U inc, U bit, Options *out) {
  if (!bit) {
    U d = fi(c->x[0] + inc) - c->prev[0];
    for (int j = 1; j < rows; j++)
      if (fi(c->x[j] + inc) - c->prev[j] != d)
        return;
    append(out, d, c->w[0] - ((c->x[0] + inc) ^ c->mask[0]));
    return;
  }
  for (int t = 0; t < 2; t++) {
    U v = t ? inc | bit : inc;
    U ref = ((c->x[0] + v) ^ c->mask[0]) - c->w[0];
    int j = 1;
    for (; j < rows; j++)
      if (((((c->x[j] + v) ^ c->mask[j]) - c->w[j]) ^ ref) & bit)
        break;
    if (j == rows)
      find(c, rows, v, bit << 1, out);
  }
}
static void options(int i, int rows, const U *base, const U *mask, bool skip,
                    Options *out) {
  Local c;
  for (int r = 0; r < rows; r++) {
    int j = i + n * (r + (skip && r == 5));
    c.prev[r] = base[j];
    c.x[r] = f(base[j]);
    c.mask[r] = mask[j + 1];
    c.w[r] = c.x[r] ^ c.mask[r];
  }
  out->size = 0;
  find(&c, rows, 0, 1, out);
}
typedef struct {
  L code;
  U x;
  float score;
} Node;
/* Use a deterministic partition even when many transitions have equal
   weights. Rank only the part of the array that survives truncation. */
#define ORDER(T, name)                                                         \
  static void swap_##name(T *x, T *y) {                                        \
    T tmp = *x;                                                                \
    *x = *y;                                                                   \
    *y = tmp;                                                                  \
  }                                                                            \
  static int divide_##name(T *v, int size) {                                   \
    T *u = v + 1, *m = v + size / 2, *w = v + size - 1;                        \
    T *p = u->score > m->score ? (m->score > w->score   ? m                    \
                                  : u->score > w->score ? w                    \
                                                        : u)                   \
                               : (u->score > w->score   ? u                    \
                                  : m->score > w->score ? w                    \
                                                        : m);                  \
    swap_##name(v, p);                                                         \
    int i = 1, j = size;                                                       \
    for (;;) {                                                                 \
      while (v[i].score > v[0].score)                                          \
        i++;                                                                   \
      do {                                                                     \
        j--;                                                                   \
      } while (v[0].score > v[j].score);                                       \
      if (i >= j)                                                              \
        return i;                                                              \
      swap_##name(v + i, v + j);                                               \
      i++;                                                                     \
    }                                                                          \
  }                                                                            \
  static void insert_##name(T *v, int size) {                                  \
    for (int i = 1; i < size; i++) {                                           \
      int j = i;                                                               \
      T q = v[i];                                                              \
      while (j > 0 && q.score > v[j - 1].score) {                              \
        v[j] = v[j - 1];                                                       \
        j--;                                                                   \
      }                                                                        \
      v[j] = q;                                                                \
    }                                                                          \
  }                                                                            \
  static void select_##name(T *v, int size, int limit) {                       \
    while (size > 3) {                                                         \
      int j = divide_##name(v, size);                                          \
      if (j <= limit) {                                                        \
        limit -= j;                                                            \
        size -= j;                                                             \
        v += j;                                                                \
      } else                                                                   \
        size = j;                                                              \
    }                                                                          \
    insert_##name(v, size);                                                    \
  }
ORDER(Node, nodes)
typedef struct {
  Node *d;
  int size, cap;
} List;
static void reserve(List *v, int need) {
  if (v->cap >= need)
    return;
  v->cap = need + 128;
  v->d = grow(v->d, v->cap, sizeof(Node));
}
/* Keep a representative and multiplicity for equivalent transitions. */
static List expand(int l, int h, U x, bool rev) {
  static U stamp[32768], tag[32768], epoch, ind[32768];
  List v = {0}, w = {0};
  reserve(&v, 1);
  v.d[0] = (Node){0, x, 1};
  v.size = 1;
  for (int i = rev ? h : l; rev ? i >= l : i <= h; i += rev ? -1 : 1) {
    int pos = i + 1 + (n >= 124 ? 4 : MT / n - 1) * n;
    int cap = n >= 124 ? (1 << 20)
              : rev    ? (1 << (i == 68   ? 22
                                : i == 69 ? 21
                                          : 20))
                       : 1 << 22;
    if (op[i].size == 1) {
      for (int j = 0; j < v.size; j++)
        v.d[j].x = rev ? retreat(v.d[j].x, pos, k[i + 1])
                       : advance(v.d[j].x, pos, k[i + 1]);
      continue;
    }
    w.size = 0;
    L total = (L)op[i].size * v.size;
    if (op[i].size > 1u << 24)
      give_up();
    reserve(&w, (int)(total > 2u * cap ? 2u * cap + op[i].size : total));
    for (int p = 0; p < v.size; p++) {
      if (!(p & 0xffff))
        poll_time();
      Node prev = v.d[p];
      if (!++epoch) {
        memset(stamp, 0, sizeof stamp);
        epoch = 1;
      }
      for (U j = 0; j < op[i].size; j++) {
        Delta u = op[i].d[j];
        U t = rev ? retreat(prev.x, pos, k[i + 1] + u.fix) - u.add
                  : advance(prev.x + u.add, pos, k[i + 1] + u.fix);
        U hash = t * 2654435761u >> 17;
        if (stamp[hash] != epoch || tag[hash] != t) {
          stamp[hash] = epoch;
          tag[hash] = t;
          ind[hash] = w.size;
          w.d[w.size++] = (Node){prev.code * op[i].size + j, t, prev.score};
        } else
          w.d[ind[hash]].score += prev.score;
      }
      if (w.size > 2 * cap) {
        select_nodes(w.d, w.size, cap);
        w.size = cap;
      }
    }
    if (w.size > cap) {
      select_nodes(w.d, w.size, cap);
      w.size = cap;
    }
    List tmp = v;
    v = w;
    w = tmp;
  }
  release(w.d);
  return v;
}

static void apply(int i, Options *o, L *code) {
  Delta d = o->d[*code % o->size];
  *code /= o->size;
  k[i] += d.add;
  k[i + 1] += d.fix;
}
static bool confirm(Options *family, L code) {
  U saved[n + 1];
  memcpy(saved, k, sizeof saved);
  for (int j = n - 1; j >= lo; j--)
    apply(j, family + j, &code);
  if (check(n))
    return true;
  memcpy(k, saved, sizeof saved);
  return false;
}
/* Evaluate the second pass in independent lanes. A single equality at
   B[396] filters out nearly every candidate before full replay. */
static bool batch(Options *family, U part, U parts) {
  assert(parts > 0 && part < parts);
  static U masks[prefix_rows][n][lanes];
  U iv[397];
  L size = 1, inner = 1;
  int cut = n;
  for (int i = n - 1; i >= lo; i--) {
    if (!family[i].size || size > UINT64_MAX / family[i].size)
      return false;
    size *= family[i].size;
    if (inner < lanes) {
      cut = i;
      inner = size;
    }
  }
  /* Split the outer product without overflowing at large sizes. */
  L count = size / inner, width = count / parts, tail = count % parts;
  L begin = width * part + tail * part / parts;
  L end = width * (part + 1) + tail * (part + 1) / parts;
  if (begin == end)
    return false;
  memcpy(iv, origA, sizeof iv);
  U pre = origA[624];
  for (int i = 2; i < lo; i++)
    pre = step(pre, i, iv[i]);
  for (L off = 0; off < inner; off += lanes) {
    for (int j = 0; j < lanes; j++) {
      L code = off + j;
      for (int i = n - 1; i >= cut; i--) {
        U d = family[i].d[code % family[i].size].add;
        code /= family[i].size;
        for (int r = 0; r < prefix_rows; r++)
          masks[r][i][j] = origA[i + r * n] + d;
      }
    }
    for (L it = begin; it < end; it++) {
      if (!((it - begin) & 16383))
        poll_time();
      L code = it;
      U t = pre, x[lanes];
      for (int i = cut - 1; i >= lo; i--) {
        if (family[i].size == 1)
          continue;
        U d = family[i].d[code % family[i].size].add;
        code /= family[i].size;
        for (int r = i; r < 396; r += n)
          iv[r] = origA[r] + d;
      }
      for (int i = lo; i < cut; i++)
        t = step(t, i, iv[i]);
      for (int j = 0; j < lanes; j++)
        x[j] = t;
      for (int r = 0; r < prefix_rows; r++) {
        for (int i = cut; i < n; i++)
          for (int j = 0; j < lanes; j++)
            x[j] = step(x[j], i + r * n, masks[r][i][j]);
        int top = r == prefix_rows - 1 ? 397 : cut + (r + 1) * n;
        for (int i = n + r * n; i < top; i++)
          for (int j = 0; j < lanes; j++)
            x[j] = step(x[j], i, iv[i]);
      }
      for (int j = 0; j < lanes && off + j < inner; j++)
        if (x[j] == target && confirm(family, it * inner + off + j))
          return true;
    }
  }
  return false;
}
