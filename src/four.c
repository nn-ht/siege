/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
#include "siege.h"
/* Four consecutive words close the four retained rows. Once the fold
   bits are fixed, equality through bit j+1 depends only on the unknown
   words through bit j. Tabulate the eight possible bit increments. */
typedef struct {
  U add[4], mask[3][4], out[4], q[3][4], key[4];
  L lut[30];
  U work;
} Lift;
static inline U calc(U x, U q, U mask) { return ((x ^ q) * 1664525u) ^ mask; }
static bool complete(Lift *p, U x, U y, U w) {
  U v[4];
  memcpy(v, p->add, sizeof v);
  p->key[0] = x;
  p->key[1] = y;
  p->key[2] = w;
  for (int i = 0; i < 3; i++) {
    U t = p->key[i];
    t |= (p->q[i][0] - ((v[0] + t) >> 30)) << 30;
    p->key[i] = t;
    for (int r = 0; r < 4; r++) {
      v[r] += t;
      if (v[r] >> 30 != p->q[i][r])
        return false;
      v[r] = f(v[r]) ^ p->mask[i][r];
    }
  }
  p->key[3] = p->out[0] - v[0];
  for (int r = 1; r < 4; r++)
    if (p->out[r] - v[r] != p->key[3])
      return false;
  return true;
}
static U extract(const U v[4], int shift) {
  return (((v[1] ^ v[0]) >> shift) & 1) |
         ((((v[2] ^ v[0]) >> shift) & 1) << 1) |
         ((((v[3] ^ v[0]) >> shift) & 1) << 2);
}
static L mapping(Lift *p, int i) {
  U c[4] = {0}, bits[3];
  for (int j = 2; j >= 0; j--) {
    for (int r = 0; r < 4; r++)
      c[r] ^= p->mask[j][r] ^ (i == 1 ? p->q[j][r] : 0);
    bits[j] = 8 * extract(c, i);
  }
  U x = bits[0], y = bits[1], t = bits[2];
  return 1ull | (2ull << x) | (4ull << y) | (8ull << (x ^ y)) | (16ull << t) |
         (32ull << (t ^ x)) | (64ull << (t ^ y)) | (128ull << (t ^ x ^ y));
}
static inline U difference(Lift *p, int r, U x, U y, U w) {
  U u = calc(p->add[r] + x, p->q[0][r], p->mask[0][r]) + y;
  u = calc(u, p->q[1][r], p->mask[1][r]) + w;
  return p->out[r] - calc(u, p->q[2][r], p->mask[2][r]);
}
static bool lift(Lift *p, U x, U y, U w, int i) {
  if (i == 30)
    return complete(p, x, y, w);
  if (++p->work > 30000)
    return false;
  U d[4];
  for (int r = 0; r < 4; r++)
    d[r] = difference(p, r, x, y, w);
  L dict = i == 1 ? mapping(p, i) : p->lut[i];
  U allowed = (U)(dict >> (8 * extract(d, i + 1))) & 255u;
  U bit = 1u << i;
  while (allowed) {
    int t = ctz(allowed);
    allowed &= allowed - 1;
    if (lift(p, x + ((t & 1) ? bit : 0), y + ((t & 2) ? bit : 0),
             w + ((t & 4) ? bit : 0), i + 1))
      return true;
  }
  return false;
}
bool lift_four(int pos, int period, const U *masks) {
  Lift d;
  d.work = 0;
  for (int r = 0; r < 4; r++) {
    int j = pos + r * period;
    d.add[r] = (masks[j] ^ f(a[j - 1]));
    for (int h = 0; h < 3; h++)
      d.mask[h][r] = masks[j + 1 + h];
    d.out[r] = a[j + 3];
  }
  for (int i = 2; i < 30; i++)
    d.lut[i] = mapping(&d, i);
  U start = rnd();
  for (U i = 0; i < 16; i++) {
    U sel = (i + start) % 16;
    for (int r = 0; r < 4; r++)
      d.q[0][r] = (d.add[r] + ((sel & 3) << 30) - d.add[sel >> 2]) >> 30;
    for (U j = 0; j < 256; j++) {
      for (int r = 0; r < 4; r++)
        d.q[1][r] = ((j + start / 16) >> (2 * r)) & 3;
      for (U q = 0; q < 32; q++) {
        for (int r = 0; r < 4; r++) {
          U v = calc(d.add[r], d.q[0][r], d.mask[0][r]);
          v = calc(v, d.q[1][r], d.mask[1][r]);
          d.q[2][r] = (((q >> r) & 1) << 1) |
                      ((d.out[r] ^ v ^ d.mask[2][r] ^ (q >> 4)) & 1);
        }
        for (U t = 0; t < 8; t++) {
          U x = t & 1, y = (t >> 1) & 1, w = t >> 2, ds[4];
          for (int r = 0; r < 4; r++)
            ds[r] = difference(&d, r, x, y, w);
          if (!extract(ds, 1) && lift(&d, x, y, w, 1)) {
            for (int h = 0; h < 4; h++)
              for (int r = 0; r < 4; r++) {
                int col = pos + h + r * period;
                k[pos + h] = d.key[h];
                a[col] = (masks[col] ^ f(a[col - 1])) + d.key[h];
                assert(h < 3 || a[col] == d.out[r]);
              }
            return true;
          }
        }
        if (d.work > 30000)
          return false;
      }
    }
  }
  return false;
}
