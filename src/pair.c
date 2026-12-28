/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
#include "siege.h"
// Two synchronized repetitions of the Seed key. See DESIGN.md for the two initialization passes.

// Three shared keys, two A tracks, and one B track. x and y are the first
// two intermediate values of track A. The target B fixes y as a function
// of x. The last common key drops out of the endpoint difference.
static struct {
  U d, h, v, goal, mask1, mask2, mask3, mask4;
  int i, j;
  U left, right;
  U qx, qr, qt, qy, qw;
} state;
static U diff(U x) {
  U y = ((((x ^ state.h) - state.i) ^ state.qt) * 1566083941u) ^ state.v;
  U w = y + (((x + state.d) ^ state.qr) * 1664525u ^ state.mask2) -
        ((x ^ state.qx) * 1664525u ^ state.mask1);
  return (((w ^ state.qw) * 1664525u) ^ state.mask4) -
         (((y ^ state.qy) * 1664525u) ^ state.mask3) - state.goal;
}
static bool lift(U x, U bit) {
  if (bit == (1u << 30)) {
    x |= state.qx << 30;
    U y = g((x ^ state.h) - state.i) ^ state.v;
    U w = y + mix(x + state.d, state.j + 1) - mix(x, state.i + 1);
    if (mix(w, state.j + 2) - mix(y, state.i + 2) != state.goal)
      return false;
    k[state.i] = x - state.left;
    k[state.i + 1] = y - mix(x, state.i + 1);
    k[state.i + 2] = a[state.i + 2] - mix(y, state.i + 2);
    return true;
  }
  // Bit r of x toggles bit r in both branches. Their difference
  // through bit r+1 can therefore be tested before choosing bit r+1.
  for (int m = 0; m < 2; m++) {
    U t = m ? x | bit : x;
    if (!(diff(t) & (bit * 2)) && lift(t, bit * 2))
      return true;
  }
  return false;
}
static bool connect(int n, U an, U bn, U a2n) {
  state.i = n - 3;
  state.j = state.i + n;
  k[n] = n; // actual leading 32-bit word is 1
  a[n - 1] = fi((an - k[n]) ^ z[n]);
  a[2 * n - 1] = fi((a2n - k[n]) ^ z[2 * n]);
  U by = back(back(bn, n, an), n - 1, a[n - 1]);
  state.v = by + state.i + 1;
  state.left = mix(a[state.i - 1], state.i);
  state.right = mix(a[state.j - 1], state.j);
  state.d = state.right - state.left;
  state.h = g(b[state.i - 1]);
  // B at step state.i is (state.h XOR x) - state.i.
  state.goal = a[state.j + 2] - a[state.i + 2];
  state.mask1 = z[state.i + 1];
  state.mask2 = z[state.j + 1];
  state.mask3 = z[state.i + 2];
  state.mask4 = z[state.j + 2];
  for (state.qx = 0; state.qx < 4; state.qx++)
    for (state.qr = 0; state.qr < 4; state.qr++) {
      if (state.qr != ((state.qx + (state.d >> 30)) & 3) &&
          state.qr != ((state.qx + (state.d >> 30) + 1) & 3))
        continue;
      for (state.qt = 0; state.qt < 4; state.qt++)
        for (state.qy = 0; state.qy < 4; state.qy++)
          for (state.qw = 0; state.qw < 4; state.qw++)
            if (!(diff(0) & 1) && lift(0, 1))
              return true;
    }
  return false;
}
static bool attempt(int n) {
  const int off = 396 - n, rem = 624 % n, m = (int)length;
  const int end = n - (n <= 312 ? 4 : 3);
  const U an = rnd(), last = rnd(), b396 = rnd(), first = rnd() & H;
  a[0] = z[0];
  a[n] = an;
  b[1] = last;
  b[396] = b396;
  for (int i = 1; i <= end; i++) {
    int j = i - off;
    for (int tries = 0;; tries++) {
      if (tries == 160000)
        return false;
      U u = (n > 312 && i == rem) ? last - mix(a[623], 624) : rnd();
      k[i] = u;
      a[i] = mix(a[i - 1], i) + u;
      if (i == 1)
        z[624] = a[1];
      else
        b[i] = step(b[i - 1], i, a[i]);
      if (n + i <= 624) {
        a[n + i] = mix(a[n + i - 1], n + i) + u;
        if (j > 0 && n + i <= 623) {
          b[n + i] = step(b[n + i - 1], n + i, a[n + i]);
          if (j >= 3 && (j & 1) && j < 2 * m &&
              !inside(b[n + i] ^ twist(b[j - 1], b[j]), symbol(src[j / 2])))
            continue;
        }
      }
      // After the twist wraps, the other input is an earlier odd
      // twisted word. All its inputs are already available.
      if (i >= 229 && (i & 1) && i < 2 * m) {
        int r = i - 228;
        U t = b[r + 397] ^ twist(r == 1 ? first : b[r], b[r + 1]);
        if (!inside(t ^ twist(b[i - 1], b[i]), symbol(src[i / 2])))
          continue;
      }
      break;
    }
  }
  U bn = b396;
  for (int j = 396; j > n; j--)
    bn = back(bn, j, a[j]);
  if (n <= 312) {
    U end2 = last;
    for (int j = 624; j > 2 * n; j--)
      end2 = fi((end2 - k[j - 2 * n]) ^ z[j]);
    if (!connect(n, an, bn, end2))
      return false;
  } else {
    k[n] = n;
    U pen = fi((an - n) ^ z[n]), bp = back(bn, n, an);
    U earlier = (back(bp, n - 1, pen) + n - 2) ^ g(b[n - 3]);
    k[n - 2] = earlier - mix(a[n - 3], n - 2);
    k[n - 1] = pen - mix(earlier, n - 1);
  }
  return check(n);
}

int pair_search(U stream) {
  reseed(stream);
  int m = (int)length;
  int n = m <= 112 ? max(210, m + 200) : max(314, 2 * m + 2);
  for (int run = 0; run < 8000; run++) {
    if (!(run % 8))
      poll_time();
    if (attempt(n))
      return n;
  }
  return 0;
}
