/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
#include "siege.h"
// Two full rows, then a short repeated prefix. Leave an internal
// interval open for a simultaneous join of both mixing passes.
#ifdef CROSS
enum { N = 214, R = 624 - 2 * N, P = 200, S = 206, Q = 212, D = 396 - N };
#else
enum { N = 242, R = 624 - 2 * N, P = 142, S = 148, Q = 154 };
#endif
static int orderAt[624];
typedef struct {
  int j, d;
  bool guess;
} Test;
static bool pass(Test t) {
  int j = t.j, d = t.d;
  bool guess = t.guess;
  U x = j <= 226 ? b[j + 397] : b[j + 170] ^ twist(b[j - 227], b[j - 226]);
  if (guess)
    return inside(x ^ twist(0, b[j + 1]), d) ||
           inside(x ^ twist(H, b[j + 1]), d);
  return inside(x ^ twist(b[j], b[j + 1]), d);
}
static Test todo[624][16];
static int counts[624];
static void add_test(int i, int j, bool guess) {
  if (counts[i] >= 16)
    give_up();
  todo[i][counts[i]++] = (Test){j, symbol(src[j / 2]), guess};
}
// Assign each output test to the first step at which its dependencies
// are known. The high bit of B[j] can be tried both ways one step early.
static void schedule(void) {
  for (int i = 1; i < P; i++)
    for (int j = i; j < 624; j += N)
      orderAt[j] = i <= R ? min(i, R - 2) : i;
  orderAt[1] = orderAt[623] = 0;
  memset(counts, 0, sizeof counts);
  for (int i = N - 2; i >= Q - 1; i--)
    orderAt[i] = orderAt[N + i] = 2 * N - i;
  for (int i = 0; i < 2 * (int)length; i += 2) {
#ifdef CROSS
    if (i >= P - D && i < Q - D)
      continue;
#endif
    if (i >= P && i < Q)
      continue;
    int a = orderAt[i + 1];
    if (i <= 226)
      a = max(a, orderAt[i + 397]);
    else
      a = max(max(a, orderAt[i - 227]),
              max(orderAt[i - 226], orderAt[i + 170]));
    int j = max(a, orderAt[i]);
    if (j > a)
      add_test(a, i, true);
    add_test(j, i, false);
  }
}
static bool ok(int t) {
  for (int j = 0; j < counts[t]; j++)
    if (!pass(todo[t][j]))
      return false;
  return true;
}
// Work forwards through the repeated prefix and backwards from the
// two row ends. K[R-1] and K[R] enforce the wrap at B[1] and A[624].
static bool ends(void) {
  a[0] = z[0];
  b[0] = H;
  for (int j = N; j <= 2 * N; j += N) {
    a[j] = rnd();
    b[j] = rnd();
    b[j - 1] = back(b[j], j, a[j]);
  }
  b[1] = rnd();
  b[623] = rnd();
  U last = (b[1] + 1) ^ g(b[623]);
  if (!ok(0))
    return false;
  for (int i = 1; i < P; i++) {
    for (int t = 0;; t++) {
      if (!(t & 0x3ffff))
        poll_time();
      if (t == 1500000)
        return false;
      k[i] = rnd();
      int top = i == R - 2 ? R : i;
      for (int l = i; l <= top; l++) {
        if (l == R - 1)
          k[l] = ((b[623] + 623) ^ g(b[622])) - mix(a[622], 623);
        if (l == R)
          k[l] = last - (a[1] ^ f(a[623]));
        for (int j = l; j < 624; j += N) {
          a[j] = mix(a[j - 1], j) + k[l];
          if (j > 1)
            b[j] = step(j == 2 ? last : b[j - 1], j, a[j]);
        }
      }
      if (ok(i))
        break;
    }
    if (i == R - 2)
      i = R;
  }
  for (int i = N - 2; i >= Q - 1; i--) {
    for (int t = 0;; t++) {
      if (!(t & 0x3ffff))
        poll_time();
      if (t == 1500000)
        return false;
      U v = i == N - 2 ? N : rnd();
      k[i + 2] = v;
      for (int j = i; j <= i + N; j += N) {
        a[j + 1] = revA(a[j + 2], j + 2, v);
        b[j] = back(b[j + 1], j + 1, a[j + 1]);
      }
#ifdef CROSS
      if (i == Q - 1 &&
          !pass((Test){Q - 2 - D, symbol(src[(Q - 2 - D) / 2]), false}))
        continue;
#endif
      if (ok(2 * N - i) &&
          (i != Q - 1 || pass((Test){Q - 2, symbol(src[(Q - 2) / 2]), true})))
        break;
      if (i == N - 2)
        return false;
    }
  }
  return true;
}
#ifdef CROSS
/* In the shorter layout both tracks in the join contribute to output.
   Test the upper word against the previously computed lower pair. */
#define SHIFTED
static int want(int i) { return symbol(src[i / 2]); }
static bool lowcheck(int i, U x, U y) {
  return inside(twist(x, y) ^ b[i + 396], want(i));
}
static bool highcheck(int i, U y) {
  return inside(twist(b[i - D - 1], b[i - D]) ^ y, want(i - D));
}
enum { distanceAB = N, minMass = 65, axisBudget = 4000000 };
#else
static inline bool out(int j, U x, U y, U w) {
  (void)w;
  return inside(twist(x, y) ^ b[j + 396], symbol(src[j / 2]));
}

enum { distanceAB = N, minMass = 50, axisBudget = 300000 };
#endif
#include "join.h"

#ifdef CROSS
int cross(U stream) {
  const U budget = 1u << 22;
#else
int bridge(U stream) {
  const U budget = 1u << 23;
#endif
  reseed(stream);
  schedule();
  for (int t = 0; t < 2400; t++) {
    poll_time();
    if (!ends() || !center(budget))
      continue;
    for (U j = 0; j < solution_count; j++) {
      memcpy(k + P, solutions[j].key, sizeof solutions[j].key);
      if (check(N))
        return N;
    }
    release(solutions);
  }
  return 0;
}
