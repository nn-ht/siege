/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
#include "siege.h"
// Vary A[i] by d, then cancel its effect in K[i+1]. Search only
// increments for which all three repetitions accept identical corrections.
static int rows;
static struct {
  U x[4], w[4], v[4], s[4];
} trial;
typedef struct {
  U size, cap;
  Delta *data;
} Choices;
static Choices op[625], tmp;
static void push(U add, U fix) {
  if (tmp.size == tmp.cap) {
    tmp.cap = tmp.cap ? tmp.cap * 2 : 64;
    tmp.data = grow(tmp.data, tmp.cap, sizeof(Delta));
  }
  tmp.data[tmp.size++] = (Delta){add, fix};
}
static void dfs(U inc, U bit) {
  if (bit == 0) {
    U d = fi(trial.v[0] + inc) - trial.x[0];
    if (fi(trial.v[1] + inc) - trial.x[1] == d &&
        fi(trial.v[2] + inc) - trial.x[2] == d &&
        (rows == 3 || fi(trial.v[3] + inc) - trial.x[3] == d))
      push(d, trial.w[0] - ((trial.v[0] + inc) ^ trial.s[0]));
    return;
  }
  for (int j = 0; j < 2; j++) {
    U t = j ? inc | bit : inc;
    U p = ((trial.v[0] + t) ^ trial.s[0]) - trial.w[0];
    if (!(((((trial.v[1] + t) ^ trial.s[1]) - trial.w[1]) ^ p) & bit) &&
        !(((((trial.v[2] + t) ^ trial.s[2]) - trial.w[2]) ^ p) & bit) &&
        (rows == 3 ||
         !(((((trial.v[3] + t) ^ trial.s[3]) - trial.w[3]) ^ p) & bit)))
      dfs(t, bit << 1);
  }
}
static void choose(int i, int n, int tries) {
  U offset[4];
  for (int r = 0; r < rows; r++) {
    offset[r] = mix(a[i - 1 + r * n], i + r * n);
    trial.s[r] = z[i + 1 + r * n];
  }
  op[i].size = 0;
  for (int t = 0; t < tries; t++) {
    U u = rnd();
    for (int r = 0; r < rows; r++) {
      trial.x[r] = offset[r] + u;
      trial.v[r] = f(trial.x[r]);
      trial.w[r] = trial.v[r] ^ trial.s[r];
    }
    tmp.size = 0;
    dfs(0, 1);
    if (tmp.size > op[i].size) {
      op[i].size = tmp.size;
      if (op[i].cap < tmp.size) {
        op[i].cap = tmp.size;
        op[i].data = grow(op[i].data, tmp.size, sizeof(Delta));
      }
      memcpy(op[i].data, tmp.data, tmp.size * sizeof(Delta));
      k[i] = u;
    }
    if (tmp.size > 2048)
      break;
  }
  for (int r = 0; r < rows; r++)
    a[i + r * n] = offset[r] + k[i];
}

// Join three first-pass tracks in three common steps. The first two key
// words are x and y. Cancel the third by equating its required values.
static struct {
  int idx[3];
  U pre[3], out[3], qx[3], qy[3];
} columns;
static U err(U x, U y) {
  U c[3];
  for (int r = 0; r < 3; r++) {
    int i = columns.idx[r];
    U v = ((((columns.pre[r] + x) ^ columns.qx[r]) * 1664525u) ^ z[i + 1]) + y;
    c[r] = columns.out[r] - (((v ^ columns.qy[r]) * 1664525u) ^ z[i + 2]);
  }
  return (c[0] ^ c[1]) | (c[0] ^ c[2]);
}
static bool lift(U x, U y, U bit) {
  if (bit == 1u << 30) {
    int i = columns.idx[0];
    x |= (columns.qx[0] - ((columns.pre[0] + x) >> 30)) << 30;
    U t = mix(columns.pre[0] + x, i + 1);
    y |= (columns.qy[0] - ((t + y) >> 30)) << 30;
    U last = columns.out[0] - mix(t + y, i + 2);
    for (int r = 1; r < 3; r++) {
      int j = columns.idx[r];
      if (mix(mix(columns.pre[r] + x, j + 1) + y, j + 2) + last !=
          columns.out[r])
        return false;
    }
    k[i] = x;
    k[i + 1] = y;
    k[i + 2] = last;
    return true;
  }
  for (int w = 0; w < 4; w++) {
    U xx = w & 2 ? x | bit : x, yy = w & 1 ? y | bit : y;
    if (!(err(xx, yy) & (bit << 1)) && lift(xx, yy, bit << 1))
      return true;
  }
  return false;
}
static bool connect(int n) {
  for (int r = 0; r < 3; r++) {
    int i = columns.idx[r] = (r + 1) * n - 3;
    columns.pre[r] = mix(a[i - 1], i);
    columns.out[r] = fi((a[i + 3] - n) ^ z[i + 3]);
  }
  k[n] = n;
  for (int s = 0; s < 12; s++) {
    U x = ((U)(s % 4) << 30) - columns.pre[s / 4];
    for (int r = 0; r < 3; r++)
      columns.qx[r] = (columns.pre[r] + x) >> 30;
    for (int t = 0; t < 64; t++) {
      for (int r = 0; r < 3; r++)
        columns.qy[r] = (t >> (2 * r)) & 3;
      if (!(err(0, 0) & 1) && lift(0, 0, 1))
        return true;
    }
  }
  return false;
}

// Each adjacent change applies to a single A column. Compose such changes
// in blocks. First meet inside each block to preserve its B exit in row 0.
// A second meet across whole blocks now controls row 1 independently.
typedef struct {
  int begin, mid, end;
  U count, cap;
  Delta *data;
} Block;
typedef struct {
  U state, code;
} Entry;
enum { Bits = 21 };
static Entry *table, *buf1, *buf2;
static U hashword(U x) { return (x * 2654435761u) >> (32 - Bits); }
static void reset_table(void) {
  memset(table, 255, (1u << Bits) * sizeof(Entry));
}
static Entry *enumerate(int l, int r, U limit, U initial, bool rev, U *size) {
  Entry *cur = buf1, *next = buf2;
  cur[0] = (Entry){initial, 0};
  U count = 1;
  for (int q = l; q < r; q++) {
    int i = rev ? r - 1 - (q - l) : q;
    U len = op[i].size, at = 0;
    for (U t = 0; t < count && at < limit; t++) {
      Entry d = cur[t];
      for (U j = 0; j < len && at < limit; j++) {
        U x = a[i] + op[i].data[j].add;
        U y = rev ? back(d.state, i, x) : step(d.state, i, x);
        next[at++] = (Entry){y, d.code * len + j};
      }
    }
    Entry *p = cur;
    cur = next;
    next = p;
    count = at;
  }
  *size = count;
  return cur;
}
static void unpack(int l, int r, U code, Delta *v, int offset, bool rev) {
  for (int q = l; q < r; q++) {
    int i = rev ? q : r - 1 - (q - l);
    v[i - offset] = op[i].data[code % op[i].size];
    code /= op[i].size;
  }
}
static Delta *at(Block *blk, U i) {
  return blk->data + (size_t)i * (blk->end - blk->begin);
}
static bool fill(Block *blk, U limit) {
  poll_time();
  U size;
  reset_table();
  Entry *cur =
      enumerate(blk->begin, blk->mid, limit, b[blk->begin - 1], false, &size);
  for (U j = 0; j < size; j++)
    table[hashword(cur[j].state)] = cur[j];
  cur = enumerate(blk->mid, blk->end, limit, b[blk->end - 1], true, &size);
  for (U j = 0; j < size; j++) {
    Entry e = cur[j], d = table[hashword(e.state)];
    if (e.state != d.state || d.code == UINT32_MAX)
      continue;
    if (blk->count == blk->cap) {
      blk->cap = blk->cap ? blk->cap * 2 : 64;
      blk->data =
          grow(blk->data, blk->cap, (blk->end - blk->begin) * sizeof(Delta));
    }
    Delta *v = at(blk, blk->count++);
    unpack(blk->begin, blk->mid, d.code, v, blk->begin, false);
    unpack(blk->mid, blk->end, e.code, v, blk->begin, true);
  }
  return blk->count > 1;
}
static bool merge_blocks(Block *blocks, int mid, int n, U target) {
  U left = b[n + blocks[0].begin - 1], right = target;
  for (int i = 396; i >= n + blocks[2 * mid - 1].end; i--)
    right = back(right, i, a[i]);
  Entry *cur = buf1, *next = buf2;
  U count = 0;
  for (int rev = 0; rev < 2; rev++) {
    cur[0] = (Entry){rev ? right : left, 0};
    count = 1;
    for (int q = 0; q < mid; q++) {
      poll_time();
      Block *blk = blocks + (rev ? 2 * mid - 1 - q : q);
      U end = 0;
      for (U j = 0; j < count && end < (1u << 21); j++) {
        Entry e = cur[j];
        for (U w = 0; w < blk->count && end < (1u << 21); w++) {
          U x = e.state;
          Delta *v = at(blk, w);
          for (int t = blk->begin; t < blk->end; t++) {
            int i = rev ? blk->end - 1 - (t - blk->begin) : t;
            U ax = a[n + i] + v[i - blk->begin].add;
            x = rev ? back(x, n + i, ax) : step(x, n + i, ax);
          }
          next[end++] = (Entry){x, e.code * blk->count + w};
        }
      }
      Entry *p = cur;
      cur = next;
      next = p;
      count = end;
    }
    if (!rev) {
      reset_table();
      for (U j = 0; j < count; j++)
        table[hashword(cur[j].state)] = cur[j];
    }
  }
  U saved[625];
  memcpy(saved, k, sizeof k);
  for (U j = 0; j < count; j++) {
    Entry e = cur[j], p = table[hashword(e.state)];
    if (e.state != p.state || p.code == UINT32_MAX)
      continue;
    memcpy(k, saved, sizeof k);
    U l = p.code, r = e.code;
    for (int q = 0; q < 2 * mid; q++) {
      Block *blk = blocks + (q < mid ? mid - 1 - q : q);
      U *num = q < mid ? &l : &r;
      Delta *v = at(blk, *num % blk->count);
      *num /= blk->count;
      for (int i = blk->begin; i < blk->end; i++) {
        k[i] += v[i - blk->begin].add;
        k[i + 1] += v[i - blk->begin].fix;
      }
    }
    if (check(n))
      return true;
  }
  return false;
}
static bool extend(int *l, int stop, int n, U limit, bool tight) {
  L size = 1;
  while (*l < stop && size < limit) {
    poll_time();
    int j = (*l)++;
    choose(j, n, tight ? 512 : 128);
    shuffle(op[j].data, op[j].size, sizeof(Delta));
    size *= op[j].size;
  }
  return size >= limit;
}
static bool build(int n, bool tight, Block *blocks) {
  const int off = 396 - 2 * n, rem = 624 - 3 * n;
  const int lo = max(rem, off + 2 * (int)length - 1) + 1;
  const int stop = n - 4;
  if (lo + 16 > stop || n > 198 || n < 157)
    return false;
  U target = rnd(), last = rnd();
  a[0] = z[0];
  a[n] = rnd();
  a[2 * n] = rnd();
  b[1] = last;
  b[396] = target;
  for (int i = 1; i < lo; i++) {
    int j = i - off;
    int guard = 0;
    do {
      if (++guard > 10000)
        return false;
      k[i] = rnd();
      for (int r = 0; r < 3; r++)
        a[i + r * n] = mix(a[i + r * n - 1], i + r * n) + k[i];
      if (i == 1)
        z[624] = a[i];
      else
        b[i] = step(b[i - 1], i, a[i]);
      if (j > 0)
        b[396 + j] = step(b[395 + j], 396 + j, a[396 + j]);
    } while (j > 1 && (j & 1) && j < 2 * (int)length &&
             !inside(b[396 + j] ^ twist(b[j - 1], b[j]), symbol(src[j / 2])));
  }
  U endpoint = last;
  for (int i = 624; i > 3 * n; i--)
    endpoint = fi((endpoint - k[i - 3 * n]) ^ z[i]);
  a[3 * n] = endpoint;
  int l = lo;
  const U limit = tight ? 3050000 : 860000;
  for (int i = 0; i < (tight ? 4 : 6); i++) {
    Block blk = {0};
    blk.begin = l;
    if (!extend(&l, stop, n, limit, tight))
      return false;
    blk.mid = l;
    if (!extend(&l, stop, n, limit, tight))
      return false;
    blk.end = l;
    blocks[i] = blk;
  }
  for (int i = l; i < stop; i++) {
    k[i] = rnd();
    for (int j = i; j < 3 * n; j += n)
      a[j] = mix(a[j - 1], j) + k[i];
  }
  bool ok = false;
  for (int trial = 0; trial < 100; trial++) {
    k[stop] = rnd();
    for (int j = stop; j < 3 * n; j += n)
      a[j] = mix(a[j - 1], j) + k[stop];
    if (connect(n)) {
      ok = true;
      break;
    }
  }
  if (!ok)
    return false;
  for (int j = 1; j <= 624; j++)
    a[j] = mix(a[j - 1], j) + k[1 + (j - 1) % n];
  if (a[624] != last)
    return false;
  b[1] = last;
  for (int j = 2; j <= 396; j++)
    b[j] = step(b[j - 1], j, a[j]);
  for (int i = 0; i < (tight ? 4 : 6); i++)
    if (!fill(&blocks[i], limit))
      return false;
  return merge_blocks(blocks, tight ? 2 : 3, n, target);
}

static int search(U stream, bool tight) {
  rows = 3;
  memset(op, 0, sizeof op);
  tmp = (Choices){0};
  reseed(stream);
  U cap = tight ? 3050000 : 1u << 21;
  buf1 = grow(NULL, cap, sizeof *buf1);
  buf2 = grow(NULL, cap, sizeof *buf2);
  table = grow(NULL, 1u << Bits, sizeof *table);
  int m = (int)length;
  int first = tight ? max(164, (433 + 2 * m) / 3)
                    : min(198, max(170, (453 + 2 * m) / 3));
  for (int i = 0; i < (tight ? 20 : 8); i++) {
    int n = first + i / (tight ? 4 : 2);
    if (tight && n > 198)
      break;
    n = min(198, n);
    Block blocks[6] = {{0}};
    if (build(n, tight, blocks))
      return n;
    for (int j = 0; j < 6; j++)
      release(blocks[j].data);
  }
  return 0;
}
int triple(U stream) { return search(stream, false); }
int compact(U stream) { return search(stream, true); }

/* Shorter periods leave fewer adjustable columns. Distribute them over
   three blocks with six unequal halves. The first block provides the
   left side of the final join. The last two together provide its right. */
enum { DENSE_BITS = 24, WIDE = 1 << DENSE_BITS, NARROW = 5900000 };
static bool partition(Block *blocks, int first, int end) {
  double score[7][200] = {{0}}, sum[200] = {0};
  int previous[7][200] = {{0}};
  for (int i = first; i < end; i++)
    sum[i + 1] = sum[i] + log2(op[i].size);
  for (int j = 1; j <= 6; j++) {
    double cap = j <= 2 ? DENSE_BITS : log2(NARROW);
    for (int i = first + j; i <= end; i++) {
      score[j][i] = -1;
      for (int l = first + j - 1; l < i; l++) {
        if (j == 1 && l != first)
          break;
        double mass = score[j - 1][l] + fmin(cap, sum[i] - sum[l]);
        if (mass > score[j][i]) {
          score[j][i] = mass;
          previous[j][i] = l;
        }
      }
    }
  }
  if (score[6][end] < 133.5)
    return false;
  for (int j = 2; j >= 0; j--) {
    Block *blk = blocks + j;
    blk->end = end;
    blk->mid = previous[2 * j + 2][end];
    blk->begin = previous[2 * j + 1][blk->mid];
    end = blk->begin;
  }
  return true;
}
static U dense_hash(U x) { return (x * 2654435761u) >> (32 - DENSE_BITS); }
static void collect(Block *blk, bool rev, int i, U value, U code, U *left,
                    int base) {
  int stop = rev ? blk->mid : blk->mid - 1;
  U count = op[i].size;
  for (U t = 0; t < count && *left; t++) {
    U ax = a[base + i] + op[i].data[t].add;
    U x = rev ? back(value, base + i, ax) : step(value, base + i, ax);
    U id = code * count + t;
    if (i != stop) {
      collect(blk, rev, i + (rev ? -1 : 1), x, id, left, base);
      continue;
    }
    if (!(--*left & 0x3ffff))
      poll_time();
    Entry *e = table + dense_hash(x);
    if (!rev) {
      *e = (Entry){x, id};
      continue;
    }
    if (x != e->state || e->code == UINT32_MAX)
      continue;
    if (blk->count == blk->cap) {
      blk->cap = blk->cap ? blk->cap * 2 : 64;
      if (blk->cap > (1u << 18)) {
        if (!base)
          give_up();
        *left = 0;
        break;
      }
      blk->data =
          grow(blk->data, blk->cap, (blk->end - blk->begin) * sizeof(Delta));
    }
    Delta *v = at(blk, blk->count++);
    unpack(blk->begin, blk->mid, e->code, v, blk->begin, false);
    unpack(blk->mid, blk->end, id, v, blk->begin, true);
  }
}
static U walk(Block *blk, int n, U initial, U index, bool rev) {
  Delta *v = at(blk, index);
  for (int j = blk->begin; j < blk->end; j++) {
    int i = rev ? blk->end - 1 - (j - blk->begin) : j;
    U ax = a[n + i] + v[i - blk->begin].add;
    initial = rev ? back(initial, n + i, ax) : step(initial, n + i, ax);
  }
  return initial;
}
static bool finish_dense(Block *blocks, int n, U target) {
  if (!table)
    table = grow(NULL, WIDE, sizeof(Entry));
  for (int i = 0; i < 3; i++) {
    Block *blk = blocks + i;
    memset(table, 255, WIDE * sizeof(Entry));
    U cap = i ? NARROW : WIDE;
    collect(blk, false, blk->begin, b[blk->begin - 1], 0, &cap, 0);
    cap = i ? NARROW : WIDE;
    collect(blk, true, blk->end - 1, b[blk->end - 1], 0, &cap, 0);
    if (!blk->count)
      return false;
  }
  U left = b[n + blocks[0].begin - 1], right = target;
  for (int i = 396; i >= n + blocks[2].end; i--)
    right = back(right, i, a[i]);
  reset_table();
  for (U i = 0; i < blocks[0].count; i++) {
    U x = walk(blocks, n, left, i, false);
    table[hashword(x)] = (Entry){x, i};
  }
  U *last = grow(NULL, blocks[2].count, sizeof(U));
  for (U i = 0; i < blocks[2].count; i++)
    last[i] = walk(blocks + 2, n, right, i, true);
  U saved[625];
  memcpy(saved, k, sizeof k);
  enum { W = 128 };
  for (U i = 0; i < blocks[1].count; i++) {
    if (!(i & 63))
      poll_time();
    Delta *v = at(blocks + 1, i);
    for (U off = 0; off < blocks[2].count; off += W) {
      U values[W] = {0};
      int len = min(W, (int)(blocks[2].count - off));
      memcpy(values, last + off, (size_t)len * sizeof(U));
      for (int col = blocks[1].end - 1; col >= blocks[1].begin; col--) {
        U ax = a[n + col] + v[col - blocks[1].begin].add;
        for (int j = 0; j < W; j++)
          values[j] = back(values[j], n + col, ax);
      }
      for (int j = 0; j < len; j++) {
        Entry e = table[hashword(values[j])];
        if (values[j] != e.state || e.code == UINT32_MAX)
          continue;
        U ids[] = {e.code, i, off + j};
        memcpy(k, saved, sizeof k);
        for (int q = 0; q < 3; q++) {
          Block *blk = blocks + q;
          Delta *d = at(blk, ids[q]);
          for (int l = blk->begin; l < blk->end; l++, d++) {
            k[l] += d->add;
            k[l + 1] += d->fix;
          }
        }
        if (check(n))
          return true;
      }
    }
  }
  release(last);
  return false;
}
static bool dense_attempt(int n, Block *blocks, bool partial) {
  rows = n <= 156 ? 4 : 3;
  int off = 396 - 2 * n, rem = 624 - rows * n;
  int lo = off + 2 * (int)length, stop = n - rows - 1;
  if (partial) {
    if (lo >= rem || stop - lo < 22 || rem >= stop)
      return false;
  } else
    lo = max(lo, rem + 1);
  if (stop - lo < (rows == 4 ? 29 : 16))
    return false;
  U target = rnd(), last = rnd();
  a[0] = z[0];
  for (int j = 1; j < rows; j++)
    a[n * j] = rnd();
  b[1] = last;
  b[396] = target;
  for (int i = 1; i < lo; i++) {
    int j = i - off, tries = 0;
    do {
      if (++tries > 10000)
        return false;
      k[i] = rnd();
      for (int r = 0; r < rows; r++)
        a[i + r * n] = mix(a[i + r * n - 1], i + r * n) + k[i];
      if (i == 1)
        z[624] = a[1];
      else
        b[i] = step(b[i - 1], i, a[i]);
      if (j > 0)
        b[396 + j] = step(b[395 + j], 396 + j, a[396 + j]);
    } while (j > 1 && (j & 1) && j < 2 * (int)length &&
             !inside(b[396 + j] ^ twist(b[j - 1], b[j]), symbol(src[j / 2])));
  }
  /* A partial fourth row can reach into the changeable interval.
     In that case carry it forward to the wrap, fix K[rem] so that
     A[624] has the desired value, then continue with three rows. */
  if (partial) {
    a[3 * n] = rnd();
    for (int i = 1; i < lo; i++)
      a[3 * n + i] = mix(a[3 * n + i - 1], 3 * n + i) + k[i];
  } else {
    U endpoint = last;
    for (int j = 624; j > rows * n; j--)
      endpoint = revA(endpoint, j, k[j - rows * n]);
    a[rows * n] = endpoint;
  }
  for (int i = lo; i < stop; i++) {
    poll_time();
    if (partial)
      rows = i < rem ? 4 : 3;
    if (partial && i == rem) {
      k[i] = last - mix(a[623], 624);
      for (int j = i; j < 624; j += n)
        a[j] = mix(a[j - 1], j) + k[i];
      if (!op[i].cap) {
        op[i].cap = 1;
        op[i].data = allocate(1, sizeof(Delta));
      }
      op[i].size = 1;
      op[i].data[0] = (Delta){0, 0};
    } else {
      choose(i, n, rows == 4 ? (partial ? 32768 : 16384) : 4096);
      shuffle(op[i].data, op[i].size, sizeof(Delta));
    }
  }
  if (!partition(blocks, lo, stop))
    return false;
  bool closed = false;
  if (rows == 4) {
    k[n] = n;
    for (int j = n; j <= 4 * n; j += n)
      a[j - 1] = revA(a[j], j, n);
  }
  for (int trial = 0; trial < (rows == 4 ? 2048 : 100); trial++) {
    if (!(trial & 31))
      poll_time();
    k[stop] = rnd();
    for (int j = stop; j < rows * n; j += n)
      a[j] = mix(a[j - 1], j) + k[stop];
    if (rows == 4 ? lift_four(n - 4, n, z) : connect(n)) {
      closed = true;
      break;
    }
  }
  if (!closed)
    return false;
  for (int j = 1; j <= 624; j++)
    a[j] = mix(a[j - 1], j) + k[1 + (j - 1) % n];
  if (a[624] != last)
    return false;
  b[1] = last;
  for (int j = 2; j <= 396; j++)
    b[j] = step(b[j - 1], j, a[j]);
  return finish_dense(blocks, n, target);
}
int dense(U stream) {
  reseed(stream);
  table = NULL;
  tmp = (Choices){0};
  memset(op, 0, sizeof op);
  int m = (int)length;
  for (int pass = 0; pass < 3; pass++) {
    int first, high, trials;
    if (pass == 0) {
      first = max(151, (443 + 2 * m) / 3);
      high = 156;
      trials = 2;
    } else if (pass == 1) {
      first = max(160, (434 + 2 * m) / 3);
      high = 162;
      trials = 3;
    } else {
      first = max(163, (422 + 2 * m) / 3);
      high = min(198, first + 2);
      trials = 4;
    }
    for (int n = first; n <= high; n++) {
      for (int t = 0; t < trials; t++) {
        Block blocks[3] = {{0}};
        bool ok = dense_attempt(n, blocks, pass == 1);
        if (ok)
          return n;
        for (int i = 0; i < 3; i++)
          release(blocks[i].data);
      }
    }
  }
  return 0;
}

static bool divide(Block *blk, int l, int h) {
  double opt = 0, all[201] = {0};
  for (int i = l; i < h; i++)
    all[i + 1] = all[i] + log2(op[i].size);
  for (int i = l + 1; i < h; i++)
    for (int j = i + 1; j < h; j++)
      for (int t = j + 1; t < h; t++) {
        double x = fmin(24, all[i]) + fmin(27, all[j] - all[i]);
        double y = fmin(24, all[t] - all[j]) + fmin(27, all[h] - all[t]);
        double d = fmin(50, x) + fmin(50, y) - fabs(x - y) * 0.1;
        if (d > opt) {
          opt = d;
          blk[0] = (Block){l, i, j, 0, 0, NULL};
          blk[1] = (Block){j, t, h, 0, 0, NULL};
        }
      }
  return opt >= 97.3;
}
/* Each block preserves its fourth-row exit. Compute the first block
   forward on row zero and the last backward on row two. Across their
   product only two periods of B remain between those cuts. */
static bool run2(Block *blk, int n, U target, int pos) {
  enum { W = 128 };
  Block *left = blk, *right = blk + 1;
  int lo = left->begin, cut = left->end, hi = right->end;
  U *lx = grow(NULL, left->count, sizeof(U));
  U *ry = grow(NULL, right->count, sizeof(U));
  for (U i = 0; i < left->count; i++)
    lx[i] = walk(left, 0, b[lo - 1], i, false);
  for (int i = pos; i >= hi; i--)
    target = back(target, 2 * n + i, a[2 * n + i]);
  for (U i = 0; i < right->count; i++)
    ry[i] = walk(right, 2 * n, target, i, true);
  U v[625], orig[625];
  memcpy(v, a, sizeof v);
  memcpy(orig, k, sizeof orig);
  U m[2][80][W];
  for (U off = 0; off < right->count; off += W) {
    int count = min(W, (int)(right->count - off));
    for (int j = 0; j < W; j++) {
      Delta *d = at(right, off + j % count);
      for (int i = cut; i < hi; i++)
        for (int r = 0; r < 2; r++)
          m[r][i - cut][j] = a[r * n + i] + d[i - cut].add;
    }
    for (U l = 0; l < left->count; l++) {
      if (!(l & 8191))
        poll_time();
      Delta *d = at(left, l);
      for (int i = lo; i < cut; i++) {
        v[n + i] = a[n + i] + d[i - lo].add;
        v[2 * n + i] = a[2 * n + i] + d[i - lo].add;
      }
      U x[W];
      for (int j = 0; j < W; j++)
        x[j] = lx[l];
      for (int r = 0; r < 2; r++) {
        for (int i = cut; i < hi; i++)
          for (int j = 0; j < W; j++)
            x[j] = step(x[j], r * n + i, m[r][i - cut][j]);
        for (int i = hi + r * n; i < cut + (r + 1) * n; i++)
          for (int j = 0; j < W; j++)
            x[j] = step(x[j], i, v[i]);
      }
      for (int j = 0; j < count; j++)
        if (x[j] == ry[off + j]) {
          memcpy(k, orig, sizeof orig);
          for (int s = 0; s < 2; s++) {
            Delta *d = at(blk + s, s ? off + j : l);
            for (int i = blk[s].begin; i < blk[s].end; i++, d++)
              k[i] += d->add, k[i + 1] += d->fix;
          }
          if (check(n))
            return true;
          return false;
        }
    }
  }
  release(lx);
  release(ry);
  return false;
}
/* Keep several prefixes alive. A column with many corrections now can
   leave very few corrections at its neighbour. Each batch nominates
   one child so a single column cannot absorb the entire frontier. */
enum { BEAM_WIDTH = 32, NOMINEES = 32, TRIES = 16 };
typedef struct {
  U x[4], key;
  int parent, order;
  double score;
} Branch;
static int rank_branch(const void *p, const void *q) {
  const Branch *x = p, *y = q;
  if (x->score != y->score)
    return x->score > y->score ? -1 : 1;
  return x->order - y->order;
}
static U variants4(int i, int n, const U offset[4], U u) {
  for (int r = 0; r < 4; r++) {
    trial.x[r] = offset[r] + u;
    trial.v[r] = f(trial.x[r]);
    trial.s[r] = z[i + 1 + r * n];
    trial.w[r] = trial.v[r] ^ trial.s[r];
  }
  tmp.size = 0;
  dfs(0, 1);
  return tmp.size;
}
static void plan_ring(int n, int lo, int stop) {
  Branch *path = allocate((size_t)(stop - lo + 1) * BEAM_WIDTH, sizeof(Branch));
  Branch *candidates = allocate(BEAM_WIDTH * NOMINEES, sizeof(Branch));
  for (int r = 0; r < 4; r++)
    path[0].x[r] = a[lo - 1 + r * n];
  for (int i = lo; i < stop; i++) {
    Branch *prev = path + (i - lo) * BEAM_WIDTH;
    int count = 0;
    for (int p = 0; p < (i == lo ? 1 : BEAM_WIDTH); p++) {
      poll_time();
      U off[4];
      for (int r = 0; r < 4; r++)
        off[r] = mix(prev[p].x[r], i + r * n);
      for (int t = 0; t < NOMINEES * (i == lo ? BEAM_WIDTH : 1); t++) {
        U key = 0, best = 0;
        for (int j = 0; j < TRIES; j++) {
          U u = rnd(), size = variants4(i, n, off, u);
          if (size > best) {
            best = size;
            key = u;
          }
        }
        Branch *v = &candidates[count];
        for (int r = 0; r < 4; r++)
          v->x[r] = off[r] + key;
        v->key = key;
        v->score = prev[p].score + log2(best);
        v->order = count++;
        v->parent = p;
      }
    }
    qsort(candidates, (size_t)count, sizeof *candidates, rank_branch);
    memcpy(prev + BEAM_WIDTH, candidates, BEAM_WIDTH * sizeof *candidates);
  }
  int id = 0;
  for (int i = stop - 1; i >= lo; i--) {
    Branch *v = path + (i - lo + 1) * BEAM_WIDTH + id;
    k[i] = v->key;
    U off[4];
    for (int r = 0; r < 4; r++) {
      a[i + r * n] = v->x[r];
      off[r] = v->x[r] - k[i];
    }
    variants4(i, n, off, k[i]);
    Choices keep = op[i];
    op[i] = tmp;
    tmp = keep;
    shuffle(op[i].data, op[i].size, sizeof(Delta));
    id = v->parent;
  }
  release(candidates);
  release(path);
}

/* For n > 132, the high output window straddles the boundary at 3*n.
   At n = 132 it starts exactly at the boundary, so B[396] is the
   target itself. Pin B[623] in both cases. */
static bool make_ring(int n, Block *blk) {
  int rem = 624 - 4 * n, shift = 3 * n - 396,
      lo = max(rem + 1, 2 * (int)length);
  int pos = n - shift + (shift > 0), stop = min(n - 5, pos - 3);
  if (stop - lo < 16)
    return false;
  U last = rnd();
  a[0] = z[0];
  b[0] = H;
  b[1] = last;
  for (int i = n; i < 4 * n; i += n)
    a[i] = rnd();
  b[3 * n] = rnd();
  b[3 * n - 1] = back(b[3 * n], 3 * n, a[3 * n]);
  for (int i = 1; i < lo; i++) {
    int j = i;
    for (int t = 0;; t++) {
      if (t == 10000)
        return false;
      k[i] = rnd();
      for (int r = 0; r < 4; r++) {
        int l = i + r * n;
        a[l] = mix(a[l - 1], l) + k[i];
      }
      if (i == 1)
        z[624] = a[1];
      else
        b[i] = step(b[i - 1], i, a[i]);
      int h = 3 * n + i;
      if (h > 396)
        b[h] = step(b[h - 1], h, a[h]);
      if (j <= 1 || !(j & 1) || j >= 2 * (int)length || (j < shift - 1) ||
          inside(b[396 + j] ^ twist(b[j - 1], b[j]), symbol(src[j / 2])))
        break;
    }
  }
  a[624] = last;
  for (int i = 624; i > 4 * n; i--)
    a[i - 1] = revA(a[i], i, k[i - 4 * n]);
  if (n == 132)
    plan_ring(n, lo, stop);
  else
    for (int i = lo; i < stop; i++) {
      poll_time();
      choose(i, n, 8192);
      shuffle(op[i].data, op[i].size, sizeof(Delta));
    }
  if (!divide(blk, lo, stop))
    return false;
  k[n] = n;
  int reverse_end = stop + 5;
  for (int i = n; i >= reverse_end; i--) {
    int j = i - 2 + 2 * n;
    for (int t = 0;; t++) {
      if (t == 10000)
        return false;
      if (i < n)
        k[i] = rnd();
      for (int r = 0; r < 4; r++) {
        int p = i + r * n;
        a[p - 1] = revA(a[p], p, k[i]);
      }

      b[j] = back(b[j + 1], j + 1, a[j + 1]);
      int g = j - 396;
      if (g <= 1 || !(g & 1) || g >= 2 * (int)length ||
          inside(b[j] ^ twist(b[g - 1], b[g]), symbol(src[g / 2])))
        break;
    }
  }
  bool closed = false;
  for (int q = 0; q < 1600; q++) {
    if (!(q & 15))
      poll_time();
    k[stop] = rnd();
    for (int i = stop; i < 4 * n; i += n)
      a[i] = mix(a[i - 1], i) + k[stop];
    if (lift_four(stop + 1, n, z)) {
      closed = true;
      break;
    }
  }
  if (!closed)
    return false;
  U target = b[2 * n + pos];

  for (int i = 1; i <= 624; i++)
    assert(a[i] == mix(a[i - 1], i) + k[(i - 1) % n + 1]);
  for (int i = 2; i < lo; i++)
    b[i] = step(b[i - 1], i, a[i]);
  for (int i = 398; i < 3 * n + stop; i++)
    b[i] = step(b[i - 1], i, a[i]);
  U y;
  do {
    y = rnd();
  } while (!inside(b[397] ^ twist(H, step(y, 1, last)), symbol(src[0])));
  for (int i = 623; i >= 3 * n + stop; i--)
    y = back(y, i, a[i]);
  b[3 * n + stop - 1] = y;
  if (!table)
    table = grow(NULL, WIDE, sizeof(Entry));
  for (int i = 0; i < 2; i++) {
    Block *p = blk + i;
    memset(table, 255, WIDE * sizeof(Entry));
    U cap = WIDE;
    collect(p, false, p->begin, b[3 * n + p->begin - 1], 0, &cap, 3 * n);
    cap = 1u << 27;
    collect(p, true, p->end - 1, b[3 * n + p->end - 1], 0, &cap, 3 * n);
    if (!p->count)
      return false;
  }
  return run2(blk, n, target, pos);
}
static int ring_search(int n, U seed) {
  reseed(seed);
  tmp = (Choices){0};
  memset(op, 0, sizeof op);
  table = NULL;
  rows = 4;
  for (int i = 0; i < 10; i++) {
    Block blk[2] = {{0}};
    if (make_ring(n, blk))
      return n;
    release(blk[0].data);
    release(blk[1].data);
  }
  return 0;
}

int ring(U stream) {
  const int periods[] = {134, 133, 136};
  return ring_search(periods[stream % COUNT(periods)], stream / COUNT(periods));
}

int ring132(U stream) { return ring_search(132, stream); }
