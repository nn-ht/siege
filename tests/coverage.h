/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* Compiled only with the full test driver. Track dependencies of
   high-byte rows while retaining just two coefficient bits per symbol.
   A dependence among the seven chosen rows at every symbol would
   induce a nonzero dependence here satisfying x => y for all symbols.
   See DESIGN.md. */
enum { REL_MAX = 351, REL_WORDS = (REL_MAX + 32) / 32 };
typedef struct {
  U w[REL_WORDS];
} Form;
typedef struct {
  Form row[REL_MAX + 1];
  int rank;
} System;
typedef struct {
  Form x, y;
} Rule;
static int eliminate(const System *s, Form *v) {
  for (int i = REL_WORDS - 1; i >= 0; i--) {
    while (v->w[i]) {
      int h = i * 32 + msb(v->w[i]);
      if (!h || !s->row[h].w[i])
        return h;
      for (int j = 0; j <= i; j++)
        v->w[j] ^= s->row[h].w[j];
    }
  }
  return 0;
}
static bool bind_form(System *s, Form v, U value) {
  v.w[0] ^= value;
  int h = eliminate(s, &v);
  if (!h)
    return !v.w[0];
  s->row[h] = v;
  s->rank++;
  return true;
}
static bool implications(System *s, const Rule *rules, int m) {
  int before;
  do {
    before = s->rank;
    for (int i = 0; i < m; i++) {
      Form x = rules[i].x, y = rules[i].y;
      if (!eliminate(s, &x)) {
        if (x.w[0] && !bind_form(s, y, 1))
          return false;
        continue;
      }
      if (!eliminate(s, &y)) {
        if (!y.w[0] && !bind_form(s, x, 0))
          return false;
        continue;
      }
      /* x XOR y = 1 forces x = 0. */
      for (int j = 0; j < REL_WORDS; j++)
        y.w[j] ^= x.w[j];
      if (!eliminate(s, &y) && y.w[0] && !bind_form(s, x, 0))
        return false;
    }
  } while (s->rank != before);
  return true;
}
int coverage(int m) {
  layout(MT);
  int words = (m + 15) / 16;
  U **labels = allocate(MT * 32, sizeof *labels);
  U *tag = allocate(words, sizeof(U));
  int relations = 0;
  Rule *rules = allocate(m, sizeof *rules);
  for (int j = 0; j < m; j++) {
    for (int h = 0; h < 8; h++) {
      memset(tag, 0, (size_t)words * sizeof(U));
      if (h >= 5)
        tag[j / 16] |= (h == 7 ? 1u : 2u) << (2 * (j % 16));
      Equation q = {{0}};
      trace(&q, 2 * j, top[h]);
      bool added = false;
      for (int i = MT - 1; i > 0 && !added; i--) {
        while (q.c[i]) {
          int t = msb(q.c[i]);
          Equation *row = pivot[i][t];
          U **label = labels + 32 * i + t;
          if (!row) {
            row = pivot[i][t] = allocate(1, sizeof *row);
            *row = q;
            *label = allocate(words, sizeof(U));
            memcpy(*label, tag, (size_t)words * sizeof(U));
            added = true;
            break;
          }
          for (int l = 1; l <= i; l++)
            q.c[l] ^= row->c[l];
          for (int l = 0; l <= j / 16; l++)
            tag[l] ^= (*label)[l];
        }
      }
      if (added)
        continue;
      if (++relations > REL_MAX)
        return -1;
      for (int i = 0; i <= j; i++) {
        U v = tag[i / 16] >> (2 * (i % 16));
        if (v & 1)
          rules[i].x.w[relations / 32] |= 1u << (relations % 32);
        if (v & 2)
          rules[i].y.w[relations / 32] |= 1u << (relations % 32);
      }
    }
  }
  if (relations != 334)
    return -1;
  System base = {0};
  while (base.rank < relations) {
    if (!implications(&base, rules, m))
      return -1;
    int before = base.rank;
    for (int i = 0; i < m; i++) {
      Form x = rules[i].x;
      if (!eliminate(&base, &x))
        continue;
      System trial = base;
      if (!bind_form(&trial, x, 1) || !implications(&trial, rules, m)) {
        if (!bind_form(&base, x, 0))
          return -1;
        break;
      }
    }
    if (base.rank == before)
      break;
  }
  return relations - base.rank;
}
