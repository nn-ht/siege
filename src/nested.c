/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* Search either five complete rows or four rows and part of the fifth. */
#include "siege.h"
enum {
#ifdef PARTIAL
  n = PARTIAL,
#else
  n = 124,
#endif
  partial = n > 124,
  rows = MT / n,
  rem = MT % n,
  offset = 396 % n,
  stop = n - 5,
  endpoint = partial ? rem : n - 1,
  pivot = (partial ? rem : stop) - 20,
  parts = partial ? 128 : 4096
};
static int lo;
#include "frontier.h"
#undef ORDER

/* Match the source prefix while leaving B[1] for the final wrap.
   The first row and the fourth row meet in each output constraint. */
static bool prefix(U last) {
  a[0] = z[0];
  b[0] = H;
  b[1] = last;
  target = b[396] = rnd();
  for (int r = 1; r < rows + partial; r++)
    a[r * n] = rnd();
  for (int i = 1; i < lo; i++) {
    int j = i - offset;
    for (int t = 0;; t++) {
      if (t == 10000)
        return false;
      k[i] = rnd();
      for (int l = i; l < rows * n; l += n)
        a[l] = mix(a[l - 1], l) + k[i];
      if (i == 1)
        Z[624] = z[624] = a[1];
      else
        b[i] = step(b[i - 1], i, a[i]);
      if (j > 0)
        b[396 + j] = step(b[395 + j], 396 + j, a[396 + j]);
      if (j <= 1 || !(j & 1) ||
          inside(b[396 + j] ^ twist(b[j - 1], b[j]), symbol(src[j / 2])))
        break;
    }
  }
  a[624] = last;
  for (int i = MT; !partial && i > rows * n; i--)
    a[i - 1] = revA(a[i], i, k[i - rows * n]);
  /* The most significant limb is 1. */
  k[n] = n;
  for (int r = 1; r <= rows; r++)
    a[r * n - 1] = revA(a[r * n], r * n, n);
  return true;
}

/* Rank each free column by the number of two-word corrections that
   leave the following state unchanged. Near the join, protect just
   four copies. The fifth one is repaired by the next search. */
static bool close_four(void) {
  Options tmp = {0};
  for (int i = lo; i < stop; i++) {
    int wanted = partial || i >= pivot ? 4 : rows;
    poll_time();
    U best = 0;
    for (int t = 0; t < 4096; t++) {
      U key = rnd();
      for (int l = i; l < wanted * n; l += n)
        a[l] = mix(a[l - 1], l) + key;
      options(i, wanted, a, z, false, &tmp);
      if (tmp.size > best) {
        best = tmp.size;
        k[i] = key;
      }
    }
    for (int l = i; l < n * rows; l += n)
      a[l] = mix(a[l - 1], l) + k[i];
  }
  release(tmp.d);
  for (int t = 0; t < 4096; t++) {
    if (!(t & 7))
      poll_time();
    k[stop] = rnd();
    for (int i = stop; i < rows * n; i += n)
      a[i] = mix(a[i - 1], i) + k[stop];
    if (lift_four(stop + 1, n, z))
      return true;
  }
  return false;
}

static double choices(int start, int end, int count, const U *base) {
  double bits = 0;
  for (int i = start; i < end; i++) {
    options(i, count, base, z, false, op + i);
    shuffle(op[i].d, op[i].size, sizeof(Delta));
    bits += log2(op[i].size);
  }
  return bits;
}

/* Meet halfway through the last row, keeping the collision with
   highest multiplicity. Codes on each side must fit in 64 bits. */
static bool close_fifth(void) {
  int l = max(lo, pivot);
  double bits = choices(l, endpoint, 4, a);
  while (bits > 107)
    bits -= log2(op[l++].size);
  /* When the fifth row ends at 624, reconstruct it up to the join.
     Its initial state was selected independently of the endpoint. */
  if (partial)
    for (int i = 4 * n + 1; i <= 4 * n + l; i++)
      a[i] = mix(a[i - 1], i) + k[i - 4 * n];
  double part = 0;
  int mid = l;
  while (mid < endpoint && part < bits / 2)
    part += log2(op[mid++].size);
  if (bits < 32 || part >= 64 || bits - part >= 64)
    return false;
  List left = expand(l, mid - 1, a[4 * n + l], false);
  List right = expand(mid, endpoint - 1, a[4 * n + endpoint], true);
  enum { db = 21 };
  U *table = allocate(1u << db, sizeof *table);
  for (int t = left.size; t > 0; t--)
    table[left.d[t - 1].x * 2654435761u >> (32 - db)] = t;
  double best = -1;
  L forward = 0, reverse = 0;
  for (int j = 0; j < right.size; j++) {
    Node y = right.d[j];
    U r = table[y.x * 2654435761u >> (32 - db)];
    if (r && left.d[r - 1].x == y.x) {
      Node x = left.d[r - 1];
      double score = log2(x.score) + log2(y.score);
      if (score > best) {
        best = score;
        forward = x.code;
        reverse = y.code;
      }
    }
  }
  release(left.d);
  release(right.d);
  release(table);
  if (best < 0)
    return false;
  for (int i = mid - 1; i >= l; i--)
    apply(i, op + i, &forward);
  for (int i = mid; i < endpoint; i++)
    apply(i, op + i, &reverse);
  return true;
}

#if defined(PARTIAL) && PARTIAL == 128
int partial128(U stream) {
#elif defined(PARTIAL)
int partial_row(U stream) {
#else
int nested(U stream) {
#endif
  lo = offset + 2 * (int)length;
  if (!partial)
    lo = max(rem + 1, lo);
  if (partial ? rem - lo < 10 : stop - lo < 14)
    return 0;
  reseed(stream / parts);
  memcpy(Z, z, sizeof Z);
  memset(op, 0, sizeof op);
  U last = rnd();
  if (!prefix(last) || !close_four() || !close_fifth())
    return 0;
  origA[0] = z[0];
  for (int i = 1; i <= MT; i++)
    origA[i] = mix(origA[i - 1], i) + k[1 + (i - 1) % n];
  if (origA[624] != last)
    return 0;
  /* A change at rem has no succeeding column in the short fifth row.
     Leave it fixed. Later columns occur in only the four full rows. */
  double bits = choices(lo, endpoint, 5, origA);
  if (partial) {
    op[rem].size = 0;
    append(op + rem, 0, 0);
    bits += choices(rem + 1, n - 1, 4, origA);
  }
  op[n - 1].size = 0;
  append(op + n - 1, 0, 0);
  while (bits > (partial ? 35 : 40))
    bits -= log2(op[lo++].size);
  if (verbose)
    fprintf(stderr, "%.1f bits, part %u/%d, ", bits,
            (unsigned)(stream % parts) + 1, parts);
  return batch(op, stream % parts, parts) ? n : 0;
}
