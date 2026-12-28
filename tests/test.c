/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* Offline tests. The known-answer strings came from CPython 2.7.18
   using chr(randint(32,127) % 127 or 10), at offsets 0,310,1024,5112. */
#include "siege.h"
#include <float.h>

#define REQUIRE(x)                                                             \
  do {                                                                         \
    if (!(x)) {                                                                \
      fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #x);                  \
      exit(EXIT_FAILURE);                                                      \
    }                                                                          \
  } while (0)

/* A gap permits only printable replacements. The other cells and
   the complete decoded file still have exact comparison semantics. */
static void window_checks(void) {
  Generator gen;
  U one = 73;
  unsigned char data[156];
  for (;;) {
    init_mt(&gen, &one, 1);
    bool usable = true;
    for (size_t i = 0; i < sizeof data; i++) {
      data[i] = (unsigned char)next_symbol(&gen);
      if (i >= 46 && i < 87 && data[i] == 10)
        usable = false;
    }
    if (usable)
      break;
    one++;
  }
  k[1] = one;
  set_source(data, sizeof data);
  REQUIRE(window_search(0) == 0);
  REQUIRE(check(1));
  data[46] ^= 1;
  data[86] ^= 1;
  REQUIRE(!check(1));
  gap_start = 46;
  gap_end = 87;
  REQUIRE(check(1));
  data[87] ^= 1;
  REQUIRE(!check(1));
  data[87] ^= 1;
  data[45] ^= 1;
  REQUIRE(!check(1));
  data[45] ^= 1;
  for (;;) {
    ++one;
    init_mt(&gen, &one, 1);
    bool contains_lf = false;
    for (size_t i = 0; i < sizeof data; i++) {
      data[i] = (unsigned char)next_symbol(&gen);
      if (i >= 46 && i < 87 && data[i] == 10)
        contains_lf = true;
    }
    if (contains_lf)
      break;
  }
  k[1] = one;
  REQUIRE(!check(1));
  gap_end = gap_start = 0;
  REQUIRE(check(1));
  set_source(NULL, 0);
}

static void vector(const U *words, size_t size, const char *known) {
  Generator gen;
  init_mt(&gen, words, size);
  for (int j = 0; j < 5120; j++) {
    int c = next_symbol(&gen);
    if (j < 20 || (j >= 310 && j < 318) || (j >= 1024 && j < 1032) || j >= 5112)
      REQUIRE(c == *known++);
  }
  REQUIRE(!*known);
}
static void known_answers(void) {
  U keys[809] = {0};
  vector(keys, 1, "qhH8QFk=MXwP;h[8w~mv EQKNXaHU\n2kkqh.\"S+nyU<v");
  keys[0] = 1;
  vector(keys, 1, ",qi8OK^k)\"pIi Je5zv\"=?>qu=@Tb]mu>O?,p5 y*H8-");
  keys[0] = 42;
  vector(keys, 1, "]\":5f\140u(H\"4P\"3^T5Xm v47)jtG[.v r-,80W=u>2:>J");
  keys[0] = UINT32_MAX;
  vector(keys, 1, "\\3Z;@Dbt:vG4{-mlCgc?jtOc5;6H)) K7V,a2.qiWoF\n");
  keys[0] = 0;
  keys[1] = 1;
  vector(keys, 2, "*H!Zm?TK-n{P@Dy/v+ud,gQbWYcmdk7HK&{=KR@X$KKv");
  keys[0] = 0x33334444;
  keys[1] = 0x11112222;
  keys[2] = 0xdeadbeef;
  vector(keys, 3, "fljXj|z[AlpEwe~h~m\"({+wKP/>Ixg[*8.<o]l]:@U.N");
  keys[0] = 113;
  keys[1] = keys[2] = 0;
  keys[623] = 1;
  vector(keys, 624, "}OT~|]jN5}P},=ffjoo{t,8m4^n:Vu]t*tLW,]?</}zz");
  keys[623] = 0;
  keys[624] = 1;
  vector(keys, 625, "}0!t+J|PFeXoG/Qj;D,]AW\1400S86m*iey!-K8QS*u>h|\n");
  keys[624] = 0;
  keys[808] = 1;
  vector(keys, 809, "#epwwn-K'}tn4P.zPaoSsr>+|^bG2EspL9kEa}3[z{=T");
}
/* Test the integer rounding rule on both sides of every boundary. */
static void rounding(void) {
#if FLT_RADIX == 2 && DBL_MANT_DIG == 53
  for (L d = 1; d < 96; d++)
    for (int t = -12; t <= 12; t++) {
      L sample = (d << 48) / 3 + t;
      volatile double value = (double)sample * (96. / 9007199254740992.);
      REQUIRE((int)value == bin96((U)(sample >> 26) << 5, (U)sample << 6));
    }
#endif
  REQUIRE(bin96(0, 0) == 0);
  REQUIRE(bin96(UINT32_MAX, UINT32_MAX) == 95);
}
/* Differential check of every source position, including the last
   vector lane, the final 32-bit key and escaped metacharacters. */
static void patterns(void) {
  k[1] = 0;
  set_source((const unsigned char *)"zhH", 3);
  REQUIRE(!check(1));
  first_choices = "aq";
  REQUIRE(check(1));
  set_source((const unsigned char *)"zHH", 3);
  REQUIRE(!check(1));
  set_source((const unsigned char *)"qhH", 3);
  first_choices = "a";
  REQUIRE(!check(1));
  first_choices = NULL;
  REQUIRE(check(1));
  const U keys[] = {0, 9, 10, 63, 64, 99, 100, 99999, UINT32_MAX};
  for (size_t t = 0; t < COUNT(keys); t++) {
    U num = keys[t];
    unsigned char pattern[2 * PATTERN_MAX], plain[PATTERN_MAX];
    Generator rng;
    init_mt(&rng, &num, 1);
    size_t n = 0;
    for (int j = 0; j < PATTERN_MAX; j++) {
      int c = next_symbol(&rng);
      plain[j] = (unsigned char)c;
      pattern[n++] = '\\';
      pattern[n++] = (unsigned char)c;
    }
    REQUIRE(parse_pattern(pattern, n, PATTERN_MAX, 14));
    Key answer;
    REQUIRE(
        attempt_search(pattern_search, num >= 63 ? num - 63 : 0, 0, &answer));
    REQUIRE(answer.size == 1 && answer.limb[0] == num);
    REQUIRE(length == PATTERN_MAX && !memcmp(src, plain, length));
  }
  Key answer;
  static const unsigned char mixed[] = "+&[A-Z]*@;.";
  REQUIRE(parse_pattern(mixed, sizeof mixed - 1, 99, 8));
  REQUIRE(attempt_search(pattern_search, 0, 0, &answer));
  REQUIRE(answer.limb[0] == 458785 && length == 9 &&
          !memcmp(src, "+&C5f]@;.", 9));
  REQUIRE(parse_pattern(mixed, sizeof mixed - 1, 99, 7));
  REQUIRE(!attempt_search(pattern_search, 0, 0, &answer));
  static const unsigned char range[] = "q[h-h]?8*Q";
  REQUIRE(parse_pattern(range, sizeof range - 1, 99, 3));
  REQUIRE(attempt_search(pattern_search, 0, 0, &answer));
  REQUIRE(answer.limb[0] == 0 && length == 5);
  /* A longer template matches first in the list. The cheapest source
     at this key is the single cell selected by the high mask bit. */
  unsigned char list[65 * 3];
  for (int i = 0; i < 65; i++)
    memcpy(list + 3 * i, "??\n", 3);
  list[63 * 3] = 'q';
  list[63 * 3 + 1] = '*';
  REQUIRE(parse_patterns(list, 64 * 3, 113, 3));
  REQUIRE(attempt_search(pattern_search, 0, 0, &answer));
  REQUIRE(answer.limb[0] == 0 && length == 1 && src[0] == 'q');
  REQUIRE(!parse_patterns(list, sizeof list, 113, 3));
  REQUIRE(!parse_patterns((const unsigned char *)"a\n\nb", 4, 99, 9));
  REQUIRE(!parse_patterns((const unsigned char *)"a\n[", 3, 99, 9));
  REQUIRE(!parse_patterns((const unsigned char *)"\n", 1, 99, 9));
  REQUIRE(!parse_patterns(list, 0, 99, 9));
  REQUIRE(parse_patterns((const unsigned char *)"qqqqqqqqqq\n?*", 13, 99, 3));
  REQUIRE(attempt_search(pattern_search, 0, 0, &answer));
  REQUIRE(answer.limb[0] == 0 && length == 1 && src[0] == 'q');
  /* Key 1043 has its first LF after a row longer than three MT blocks.
     The first template forces the second to reuse a long cached tail. */
  static const unsigned char long_list[] = "{BMau>*Txk~uf'x\n{BMau>*Txk~uf'";
  REQUIRE(parse_patterns(long_list, sizeof long_list - 1, INT_MAX, 9));
  REQUIRE(attempt_search(pattern_search, 1043, 0, &answer));
  REQUIRE(answer.limb[0] == 1043 && length == 1028 &&
          !memcmp(src + 1021, "Txk~uf'", 7));
  static const unsigned char after_lf[] = "{BMau>*Txk~uf'\nel+";
  REQUIRE(parse_pattern(after_lf, sizeof after_lf - 1, 1032, 9));
  REQUIRE(attempt_search(pattern_search, 1043, 0, &answer));
  REQUIRE(length == 1032 && answer.limb[0] == 1043 && src[1028] == '\n');
  static const unsigned char crosses[] = "{BMau>*el+\\*2A";
  REQUIRE(parse_pattern(crosses, sizeof crosses - 1, 2000, 9));
  REQUIRE(!attempt_search(pattern_search, 1043, 0, &answer));
  unsigned char too_long[PATTERN_MAX + 1];
  memset(too_long, '?', sizeof too_long);
  REQUIRE(!parse_pattern(too_long, sizeof too_long, INT_MAX, 9));
  const char *invalid[] = {"",    "[a", "[]", "[z-a]", "[a-\\",
                           "*a*", "\\", "\t", "\x7f"};
  for (size_t i = 0; i < COUNT(invalid); i++)
    REQUIRE(!parse_pattern((const unsigned char *)invalid[i],
                           strlen(invalid[i]), 99, 9));
}
static void conversion(void) {
  reseed(9128);
  Key key;
  char buf[MAX_DIGITS];
  for (int size = 1; size <= MT; size += size < 4 ? 1 : 31) {
    key.size = size;
    for (int j = 0; j < size; j++)
      key.limb[j] = rnd();
    key.limb[size - 1] |= 1;
    U *words;
    size_t count;
    size_t len = decimal(&key, buf);
    REQUIRE(parse_decimal(buf, len, &words, &count));
    REQUIRE(count == (size_t)size &&
            !memcmp(words, key.limb, count * sizeof *words));
    free(words);
  }
  key.size = MT;
  memset(key.limb, 255, sizeof key.limb);
  U *words;
  size_t count, len = decimal(&key, buf);
  REQUIRE(len < sizeof buf && parse_decimal(buf, len, &words, &count));
  REQUIRE(count == MT && !memcmp(words, key.limb, sizeof key.limb));
  free(words);
  REQUIRE(parse_decimal("-0000", 5, &words, &count) && count == 1 && !words[0]);
  free(words);
  REQUIRE(!parse_decimal("12x", 3, &words, &count));
  for (int i = 0; i < 100000; i++) {
    U t = rnd();
    REQUIRE(fi(f(t)) == t && gi(g(t)) == t);
  }
}
static void numeric(void) {
  for (int i = 0; i < 96; i++) {
    unsigned char data = (unsigned char)(i == 95 ? '\n' : i + 32);
    set_source(&data, 1);
    Key key;
    REQUIRE(attempt_search(quick, 0, 0, &key));
    REQUIRE(verdict == MINIMUM && key.size == 1);
    for (U value = 0; value < key.limb[0]; value++)
      REQUIRE(!matches(&value, 1, &data, 1));
  }
}
static void roundtrip(Search algorithm, size_t len, U stream) {
  unsigned char *data = malloc(len);
  REQUIRE(data);
  reseed((U)len + stream);
  for (size_t j = 0; j < len; j++) {
    U d = bounded(96);
    data[j] = d == 95 ? '\n' : (unsigned char)(32 + d);
  }
  set_source(data, len);
  Key key;
  REQUIRE(attempt_search(algorithm, stream, 0, &key));
  REQUIRE(matches(key.limb, key.size, data, len));
  free(data);
}
static void recovered(int size, size_t len, bool corrupt) {
  U raw[900];
  reseed(1501 + size);
  for (int i = 0; i < size; i++)
    raw[i] = rnd();
  raw[size - 1] |= 1;
  Generator gen;
  init_mt(&gen, raw, size);
  unsigned char *data = malloc(len);
  REQUIRE(data);
  for (size_t i = 0; i < len; i++)
    data[i] = (unsigned char)next_symbol(&gen);
  if (corrupt)
    data[len - 1] = data[len - 1] == 'x' ? 'y' : 'x';
  set_source(data, len);
  Key key;
  bool ok = attempt_search(linear, 0, 0, &key);
  if (corrupt)
    REQUIRE(!ok && verdict == UNREACHABLE);
  else {
    REQUIRE(ok && matches(key.limb, key.size, data, len));
    REQUIRE(verdict == MINIMUM);
    REQUIRE(key.size <= size && key.size <= 624);
    if (size <= 622 && (len >= 4361 || size <= 314))
      REQUIRE(key.size == size && !memcmp(key.limb, raw, size * sizeof(U)));
  }
  free(data);
}
static int abort_test(U stream) {
  (void)stream;
  void *pool[20];
  for (int i = 0; i < 20; i++)
    pool[i] = allocate(20, sizeof(U));
  for (int i = 0; i < 20; i += 2)
    pool[i] = grow(pool[i], 10000, sizeof(U));
  for (int i = 1; i < 20; i += 3)
    release(pool[i]);
  give_up();
  return 0;
}
static bool ranks_passed;
static int ranks(U stream) {
  (void)stream;
  REQUIRE(matrix_rank(2180, 8) == 17440);
  REQUIRE(matrix_rank(4361, 5) == 19936);
  REQUIRE(coverage(GUARANTEED) == 0);
  ranks_passed = true;
  return 0;
}
int main(int argc, char **argv) {
  init_tables();
  window_checks();
  known_answers();
  patterns();
  rounding();
  conversion();
  numeric();
  Key key;
  REQUIRE(!attempt_search(abort_test, 0, 0, &key));
  roundtrip(linear, 96, 0);
  roundtrip(linear, 313, 1);
  roundtrip(linear, 2180, 2);
  roundtrip(span, 200, 0);
  if (argc == 2 && !strcmp(argv[1], "full")) {
    REQUIRE(!attempt_search(ranks, 0, 0, &key) && ranks_passed);
    fprintf(stderr, "coverage through %d bytes certified\n", GUARANTEED);
    const int widths[] = {1, 2, 3, 92, 190, 314, 621, 622, 623, 624, 700, 899};
    for (size_t i = 0; i < COUNT(widths); i++) {
      recovered(widths[i], 1000000, false);
      fprintf(stderr, "recovered %d-word test\n", widths[i]);
    }
    recovered(97, 1000000, true);
    const int projected[] = {92,  190, 300, 310, 314, 320, 350, 400, 427, 500,
                             569, 597, 617, 619, 620, 621, 622, 623, 624, 748};
    for (size_t i = 0; i < COUNT(projected); i++) {
      recovered(projected[i], 3200, false);
      fprintf(stderr, "checked %d-word interval test\n", projected[i]);
    }
    roundtrip(linear, GUARANTEED, 1);
    roundtrip(span, 465, 0);
    roundtrip(span, 615, 0);
    roundtrip(span, 2080, 0);
    roundtrip(linear, GUARANTEED + 1, 2);
    roundtrip(linear, 2600, 0);
    for (size_t len = 1; len <= GUARANTEED; len += 31)
      roundtrip(linear, len, (U)len);
  }
  puts("C99 tests passed");
  return 0;
}
