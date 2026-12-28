/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
#ifndef SIEGE_H
#define SIEGE_H

#include <assert.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* The only arithmetic ring used for the word recurrences is Z/(2^32). */
typedef uint32_t U;
typedef uint64_t L;
enum { MT = 624, MAX_DIGITS = 6012, GUARANTEED = 2292 };
#define H UINT32_C(0x80000000)
#define COUNT(x) (sizeof(x) / sizeof((x)[0]))
static inline int min(int a, int b) { return a < b ? a : b; }
static inline int max(int a, int b) { return a > b ? a : b; }
static inline int symbol(int c) { return c == '\n' ? 95 : c - 32; }
static inline U fold(U x) { return x ^ (x >> 30); }
static inline U f(U x) { return fold(x) * 1664525u; }
static inline U g(U x) { return fold(x) * 1566083941u; }
static inline U fi(U x) { return fold(x * 0xfee058c5u); }
static inline U gi(U x) { return fold(x * 0x6a76ae6du); }
static inline U step(U x, int i, U y) { return (g(x) ^ y) - i; }
static inline U back(U x, int i, U y) { return gi((x + i) ^ y); }
static inline U twist(U x, U y) {
  return (((x & H) | (y & ~H)) >> 1) ^ ((0u - (y & 1u)) & 0x9908b0dfu);
}
static inline U temp(U x) {
  x ^= x >> 11;
  x ^= (x << 7) & 0x9d2c5680u;
  x ^= (x << 15) & 0xefc60000u;
  return x ^ (x >> 18);
}

/* Exact CPython 2.7 small-range randint, including ties at the next bin.
   Multiplication by 96 is multiplication by 3 and a change of exponent.
   Immediately below a bin boundary, binary64 spacing is 1, 2 or 4.
   In a tie the boundary is the even choice. */
static inline int bin96(U hi, U lo) {
  L x = (((L)(hi >> 5) << 26) | (lo >> 6)) * 3;
  U d = (U)(x >> 48);
  return (int)(d + ((((L)d + 1) << 48) - x <= (d >> 5)));
}
static inline bool inside(U word, int digit) {
  L base = (L)(temp(word) >> 5) * 96;
  return (int)(base >> 27) == digit && (int)((base + 95) >> 27) == digit;
}
static inline int msb(U x) {
#if defined(__GNUC__) && UINT_MAX == UINT32_MAX
  return 31 - __builtin_clz(x);
#else
  int i = 0;
  while (x >>= 1)
    i++;
  return i;
#endif
}
static inline int ctz(U x) { return msb(x & (0u - x)); }
static inline U parity(U x) {
#if defined(__GNUC__) && UINT_MAX == UINT32_MAX
  return (U)__builtin_parity(x);
#else
  x ^= x >> 16;
  x ^= x >> 8;
  x ^= x >> 4;
  return (0x6996u >> (x & 15)) & 1u;
#endif
}

typedef struct {
  U state[MT];
  unsigned pos;
} Generator;
typedef struct {
  U limb[MT];
  int size;
} Key;
void init_mt(Generator *rng, const U *key, size_t count);
U next_word(Generator *rng);
int next_symbol(Generator *rng);
bool matches(const U *key, size_t count, const unsigned char *data,
             size_t length);
size_t decimal(const Key *key, char *out);
bool parse_decimal(const char *s, size_t len, U **out, size_t *count);
void init_tables(void);
void reseed(U seed);
U rnd(void);
U bounded(U bound);
void shuffle(void *base, size_t count, size_t size);

/* One search runs at a time. The working key has one-based columns,
   with the zero-based column index already added to each limb. */
extern U z[625], a[625], b[625], k[625];
extern const unsigned char *src;
extern const char *first_choices;
extern U gap_start, gap_end, window_slice;
extern bool window_sliced;
extern size_t length;
extern int verbose;
enum Verdict { UNKNOWN, MINIMUM, UNREACHABLE };
extern enum Verdict verdict;
static inline U mix(U x, int i) { return z[i] ^ f(x); }
static inline U revA(U x, int i, U u) { return fi((x - u) ^ z[i]); }
bool check(int n);
typedef struct {
  U add, fix;
} Delta;

/* Per-attempt storage. Release on return, timeout or allocation failure. */
void *allocate(size_t count, size_t size);
void *grow(void *old, size_t count, size_t size);
void release(void *ptr);
void poll_time(void);
void give_up(void);
typedef int (*Search)(U);
bool attempt_search(Search search, U stream, double seconds, Key *answer);
void set_source(const unsigned char *data, size_t len);

int span(U stream);
int linear(U stream);
int exact_state(U stream);
typedef struct {
  U mask[MT], value[MT];
  int period;
} FixedBits;
int short_period(const U *projection, int dim, FixedBits *fixed);
#ifdef SIEGE_TEST
int matrix_rank(int symbols, int bits);
int coverage(int m);
#endif
int pair_search(U stream);
int triple(U stream);
int compact(U stream);
int aligned(U stream);
int direct(U stream);
int ring(U stream);
int ring132(U stream);
int sieve(U stream);
int indexed(U stream);
const U *direct_corrections(void);
int window_search(U stream);
int cross(U stream);
int slim(U stream);
int shifted(U stream);
int bridge(U stream);
int beam(U stream);
int nested(U stream);
int partial_row(U stream);
int partial128(U stream);
bool lift_four(int pos, int period, const U *masks);
int dense(U stream);
enum { LANES = 64, PATTERN_MAX = 113 };
typedef U Bank[LANES];
void seed_bank(Bank *v, U start, int keep);
bool parse_pattern(const unsigned char *p, size_t n, int limit, int bytes);
bool parse_patterns(const unsigned char *p, size_t n, int limit, int bytes);
int pattern_search(U first);
int quick(U stream);
int tiny(U stream);
int exhaustive(U stream);
#endif
