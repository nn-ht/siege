/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* Enumerate integers in increasing order. The transposed array gives
   the C99 compiler independent operations for SIMD code generation. */
#include "siege.h"
void seed_bank(Bank *v, U start, int keep) {
  U x[LANES];
  U base = mix(z[0], 1);
  for (int j = 0; j < LANES; j++)
    x[j] = v[1][j] = base + start + j;
  for (int i = 2; i < 624; i++) {
    for (int j = 0; j < LANES; j++)
      x[j] = v[i][j] = (z[i] ^ f(x[j])) + start + j;
  }
  for (int j = 0; j < LANES; j++)
    x[j] = v[624][j] = (v[1][j] ^ f(x[j])) + start + j;
  for (int i = 2; i <= 623; i++) {
    for (int j = 0; j < LANES; j++)
      x[j] = step(x[j], i, v[i][j]);
    if (i <= keep)
      memcpy(v[i], x, sizeof x);
  }
  for (int j = 0; j < LANES; j++)
    v[1][j] = step(x[j], 1, v[624][j]);
}
static bool scan(Bank *v, U start) {
  seed_bank(v, start, 400);
  for (int j = 0; j < LANES; j++) {
    U h = temp(v[397][j] ^ twist(H, v[1][j]));
    if (h >> 27 != (U)(symbol(src[0]) / 3))
      continue;
    k[1] = start + j;
    U l = temp(v[398][j] ^ twist(v[1][j], v[2][j]));
    if (bin96(h, l) != symbol(src[0]))
      continue;
    if (length > 1) {
      U hi = temp(v[399][j] ^ twist(v[2][j], v[3][j]));
      U low = temp(v[400][j] ^ twist(v[3][j], v[4][j]));
      if (bin96(hi, low) != symbol(src[1]))
        continue;
    }
    if (length <= 2 || check(1))
      return true;
  }
  return false;
}
static int one_limb(L cap) {
  Bank *v = allocate(625, sizeof *v);
  bool found = false;
  for (L start = 0; start < cap; start += LANES) {
    if (!(start & 16383))
      poll_time();
    if (scan(v, (U)start)) {
      found = true;
      break;
    }
  }
  release(v);
  if (found)
    verdict = MINIMUM;
  return found ? 1 : 0;
}
int quick(U stream) {
  (void)stream;
  /* Four bytes are common enough to justify a larger fast prefix. */
  return one_limb(length == 4 ? (UINT64_C(1) << 22) : 65536);
}
int tiny(U stream) {
  (void)stream;
  return one_limb(UINT64_C(1) << 32);
}
int exhaustive(U stream) {
  if (tiny(stream))
    return 1;
  /* Very expensive for all but the shortest inputs. No nonzero limb
     beyond 624 is needed, since every reachable state has a 624-limb
     representative. Include every shorter candidate before returning. */
  for (int size = 2; size <= MT; size++) {
    for (int i = 1; i <= size; i++)
      k[i] = (U)(i - 1);
    ++k[size];
    for (;;) {
      if ((k[1] & 4095) == 0)
        poll_time();
      if (check(size)) {
        verdict = MINIMUM;
        return size;
      }
      int i = 1;
      while (i <= size && ++k[i] == (U)(i - 1))
        i++;
      if (i > size)
        break;
    }
  }
  verdict = UNREACHABLE;
  return 0;
}
