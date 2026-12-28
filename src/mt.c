/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* Seed's CPython 2.7 integer seeding and random() stream. */
#include "siege.h"
#include <ctype.h>
U z[625];
static Generator random_source;

static void init_scalar(U *v, U seed) {
  v[0] = seed;
  for (int i = 1; i < MT; i++)
    v[i] = 1812433253u * fold(v[i - 1]) + i;
}
void init_tables(void) { init_scalar(z, 19650218u); }

void init_mt(Generator *rng, const U *key, size_t count) {
  assert(count != 0);
  U *v = rng->state;
  init_scalar(v, 19650218u);
  int i = 1;
  size_t j = 0;
  for (size_t left = count > MT ? count : MT; left; left--) {
    v[i] = (v[i] ^ f(v[i - 1])) + key[j] + (U)j;
    if (++i == MT) {
      v[0] = v[MT - 1];
      i = 1;
    }
    if (++j == count)
      j = 0;
  }
  for (int left = MT - 1; left; left--) {
    v[i] = step(v[i - 1], i, v[i]);
    if (++i == MT) {
      v[0] = v[MT - 1];
      i = 1;
    }
  }
  v[0] = H;
  rng->pos = 0;
}
U next_word(Generator *rng) {
  unsigned i = rng->pos;
  U *v = rng->state;
  unsigned j = i == MT - 1 ? 0 : i + 1;
  v[i] = v[i < 227 ? i + 397 : i - 227] ^ twist(v[i], v[j]);
  rng->pos = j;
  return temp(v[i]);
}
int next_symbol(Generator *rng) {
  U hi = next_word(rng);
  int d = bin96(hi, next_word(rng));
  return d == 95 ? '\n' : d + 32;
}
bool matches(const U *key, size_t count, const unsigned char *data,
             size_t len) {
  Generator rng;
  init_mt(&rng, key, count);
  for (size_t i = 0; i < len; i++)
    if (next_symbol(&rng) != data[i])
      return false;
  return true;
}

/* A separate, reproducible stream for exploring solutions. This uses
   scalar initialization, while Seed always uses integer-array seeding. */
void reseed(U seed) {
  init_scalar(random_source.state, seed);
  random_source.pos = 0;
}
U rnd(void) { return next_word(&random_source); }
U bounded(U bound) {
  assert(bound != 0);
  U threshold = (0u - bound) % bound;
  for (;;) {
    L v = (L)rnd() * bound;
    if ((U)v >= threshold)
      return (U)(v >> 32);
  }
}
static void swap_items(unsigned char *p, unsigned char *q, size_t size) {
  while (size--) {
    unsigned char v = *p;
    *p++ = *q;
    *q++ = v;
  }
}
void shuffle(void *base, size_t count, size_t size) {
  if (count < 2)
    return;
  unsigned char *p = base;
  size_t i = 1;
  if (count > 65535) {
    for (; i < count; i++)
      swap_items(p + i * size, p + bounded((U)i + 1) * size, size);
    return;
  }
  if (!(count & 1)) {
    swap_items(p + size, p + bounded(2) * size, size);
    i++;
  }
  for (; i < count; i += 2) {
    U r = bounded((U)((i + 1) * (i + 2)));
    swap_items(p + i * size, p + (r / (i + 2)) * size, size);
    swap_items(p + (i + 1) * size, p + (r % (i + 2)) * size, size);
  }
}

/* Base conversion by blocks of nine digits. Always emit the shortest
   decimal spelling, with no trailing newline. */
size_t decimal(const Key *key, char *out) {
  U digits[MAX_DIGITS / 9 + 1] = {0};
  int n = 1;
  for (int j = key->size - 1; j >= 0; j--) {
    L carry = key->limb[j];
    for (int i = 0; i < n; i++) {
      L v = ((L)digits[i] << 32) + carry;
      digits[i] = (U)(v % 1000000000);
      carry = v / 1000000000;
    }
    while (carry) {
      digits[n++] = (U)(carry % 1000000000);
      carry /= 1000000000;
    }
  }
  size_t at = (size_t)sprintf(out, "%" PRIu32, digits[n - 1]);
  while (--n)
    at += (size_t)sprintf(out + at, "%09" PRIu32, digits[n - 1]);
  return at;
}
bool parse_decimal(const char *s, size_t len, U **out, size_t *count) {
  if (len && (*s == '+' || *s == '-')) {
    s++;
    len--;
  }
  if (!len)
    return false;
  while (len > 1 && *s == '0') {
    s++;
    len--;
  }
  for (size_t i = 0; i < len; i++)
    if (s[i] < '0' || s[i] > '9')
      return false;
  if (len / 9 >= SIZE_MAX / sizeof(U) - 1)
    return false;
  U *d = calloc(len / 9 + 1, sizeof(U));
  if (!d)
    return false;
  size_t n = 1;
  for (size_t i = 0; i < len;) {
    size_t end = len - i < 9 ? len : i + 9;
    U factor = 1;
    L carry = 0;
    for (; i < end; i++) {
      carry = carry * 10 + (unsigned)(s[i] - '0');
      factor *= 10;
    }
    for (size_t j = 0; j < n; j++) {
      carry += (L)d[j] * factor;
      d[j] = (U)carry;
      carry >>= 32;
    }
    if (carry)
      d[n++] = (U)carry;
  }
  *out = d;
  *count = n;
  return true;
}
