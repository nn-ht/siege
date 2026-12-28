/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
/* siege - exact-source compiler for the original two-integer Seed format. */
#include "siege.h"
#include <ctype.h>
#include <errno.h>
#include <time.h>

enum { CHUNK = GUARANTEED };
enum Mode { ENCODE, DECODE, CHECK, PATTERN };
static enum Mode mode;
static bool fast, exact, bundle;
static U stream, rounds = 1;
static double seconds = 600.0;
static const char *output_path, *strategy;
typedef struct {
  unsigned char *data;
  size_t len, capacity;
} Buffer;
static void fail(const char *msg) {
  fprintf(stderr, "siege: %s\n", msg);
  exit(EXIT_FAILURE);
}
static void io_error(const char *file) {
  fprintf(stderr, "siege: %s: %s\n", file, strerror(errno));
  exit(EXIT_FAILURE);
}
static void usage(FILE *fout) {
  fputs(
      "Usage: siege [OPTIONS] [SOURCE]\n"
      "       siege --pattern [OPTIONS] [TEMPLATE]\n"
      "       siege --patterns [OPTIONS] [LIST]\n"
      "       siege --decode [--bundle] [-o FILE] [SEED]\n"
      "       siege --check [--bundle] SEED SOURCE\n"
      "\n"
      "  -o FILE           write to FILE (default stdout)\n"
      "  -v, --verbose     report methods, sizes and proofs to stderr\n"
      "  --fast            omit expensive golf searches\n"
      "  --golf            try the shortest layouts first (default)\n"
      "  --exact           require proof of minimum decimal length\n"
      "  --stream N        starting search stream (default 0)\n"
      "  --rounds N        number of streams to try (default 1)\n"
      "  --seconds S       CPU seconds per search, 0 unlimited (default 600)\n"
      "  --method NAME     run just one method (see README)\n"
      "  --first CHARS     allow any listed first cell with beam, nested, partial or partial128\n"
      "  --gap OFFSET LEN  allow printable replacements in a window search\n"
      "  --slice N         search one numbered part of a window stream\n"
      "  --pattern         match literals, ?, one * and [a-z] classes\n"
      "  --patterns        try up to 64 templates, one per line\n"
      "                    up to 113 cells outside the * in either mode\n"
      "  --max-length N    template output length cap (1..INT_MAX, default "
      "99)\n"
      "  --max-bytes N     template Seed byte cap (3..14, default 9)\n"
      "  --start N         first 32-bit template key (default 0)\n"
      "  --bundle          use a multi-record archive for arbitrary bytes\n"
      "  -d, --decode      recover the source without executing it\n"
      "  -c, --check       compare the decoded source with SOURCE\n"
      "  -h, --help        show this help\n"
      "  --version         print version\n"
      "Use - for standard input or output. Exact search can be impractical.\n",
      fout);
}
static void append(Buffer *p, const void *data, size_t len) {
  if (!len)
    return;
  if (len > SIZE_MAX - p->len)
    fail("input too large");
  size_t need = p->len + len;
  if (need > p->capacity) {
    size_t cap = p->capacity ? p->capacity : 4096;
    while (cap < need)
      cap = cap > SIZE_MAX / 2 ? need : cap * 2;
    unsigned char *ptr = realloc(p->data, cap);
    if (!ptr)
      fail("out of memory");
    p->data = ptr;
    p->capacity = cap;
  }
  memcpy(p->data + p->len, data, len);
  p->len = need;
}
static Buffer read_file(const char *path) {
  FILE *fp = !strcmp(path, "-") ? stdin : fopen(path, "rb");
  if (!fp)
    io_error(path);
  Buffer buf = {0};
  unsigned char bytes[16384];
  size_t n;
  while ((n = fread(bytes, 1, sizeof bytes, fp)))
    append(&buf, bytes, n);
  if (ferror(fp) || (fp != stdin && fclose(fp)))
    io_error(path);
  return buf;
}
static FILE *open_output(void) {
  FILE *fp = output_path ? fopen(output_path, "wb") : stdout;
  if (!fp)
    io_error(output_path);
  return fp;
}
static void write_file(Buffer buf) {
  FILE *fp = open_output();
  if ((buf.len && fwrite(buf.data, 1, buf.len, fp) != buf.len) || fclose(fp))
    io_error(output_path ? output_path : "stdout");
}
static bool number(const unsigned char *s, size_t len, size_t *out) {
  size_t x = 0;
  if (!len)
    return false;
  for (size_t i = 0; i < len; i++) {
    unsigned d = s[i] - '0';
    if (d > 9 || x > (SIZE_MAX - d) / 10)
      return false;
    x = x * 10 + d;
  }
  *out = x;
  return true;
}
static U arg_unsigned(const char *s) {
  size_t x;
  if (!number((const unsigned char *)s, strlen(s), &x) || x > UINT32_MAX)
    fail("expected an unsigned 32-bit integer");
  return (U)x;
}
static double arg_seconds(const char *s) {
  char *end;
  errno = 0;
  double v = strtod(s, &end);
  if (errno || s == end || *end || !isfinite(v) || v < 0)
    fail("invalid time budget");
  return v;
}

typedef struct {
  const char *name;
  Search run;
  size_t lo, hi;
} Method;
static const Method methods[] = {
    {"quick", quick, 1, SIZE_MAX},
    {"scan", tiny, 1, SIZE_MAX},
    {"beam", beam, 1, 20},
    {"nested", nested, 1, 40},
    {"partial", partial_row, 1, 45},
    {"partial128", partial128, 1, 45},
    {"ring", ring, 1, 46},
    {"ring132", ring132, 1, 48},
    {"window", window_search, 114, 156},
    {"sieve", sieve, 74, 114},
    {"indexed", indexed, 74, 114},
    {"cross", cross, 115, 122},
    {"dense", dense, 1, 87},
    {"compact", compact, 1, 73},
    {"triple", triple, 1, 73},
    {"direct", direct, 74, 114},
    {"slim", slim, 74, 114},
    {"shifted", shifted, 74, 114},
    {"aligned", aligned, 74, 114},
    {"bridge", bridge, 115, 184},
    {"pair", pair_search, 1, 197},
    {"span", span, 1, 2340},
    {"linear", linear, 1, SIZE_MAX},
    {"state", exact_state, GUARANTEED + 1, SIZE_MAX},
    {"exhaustive", exhaustive, 1, SIZE_MAX}};
static const Method *lookup(const char *name) {
  for (size_t i = 0; i < COUNT(methods); i++)
    if (!strcmp(name, methods[i].name))
      return methods + i;
  fail("unknown method (see README)");
  return NULL;
}
static bool run(const char *name, U seed, Key *best) {
  const Method *m = lookup(name);
  if (length < m->lo || length > m->hi)
    return false;
  Key key;
  if (verbose)
    fprintf(stderr, "%s stream %" PRIu32 " ... ", name, seed);
  clock_t t = clock();
  bool ok = attempt_search(m->run, seed, seconds, &key);
  if (verbose) {
    fprintf(stderr, "%.3fs", ((double)clock() - t) / CLOCKS_PER_SEC);
    if (ok) {
      char d[MAX_DIGITS];
      fprintf(stderr, ", %d words, %zu digits", key.size, decimal(&key, d));
    }
    fputc('\n', stderr);
  }
  if (ok) {
    bool better = !best->size || key.size < best->size;
    if (key.size == best->size) {
      int i = key.size - 1;
      while (i && key.limb[i] == best->limb[i])
        i--;
      better = key.limb[i] < best->limb[i];
    }
    if (better)
      *best = key;
  }
  return ok;
}
static void optimize(U id, Key *best) {
  if (!fast && length <= 20 && run("beam", id, best))
    return;
  if (best->size && best->size <= 92)
    return;
  if (!fast && length <= 46) {
    /* Keep explicit stream numbers reproducible. In the default golf
       pass, try the shorter of the two common layouts first. */
    if (rounds == 1 && id == 0 && run("ring", 1, best))
      return;
    if (run("ring", id, best))
      return;
  }
  if (!fast && length <= 73 && run("dense", id, best))
    return;
  if (length <= 73) {
    if (!fast && run("compact", id, best))
      return;
    if (run("triple", id, best))
      return;
  } else if (!fast && length <= 114) {
    if (run("direct", id, best))
      return;
    if (best->size && best->size < 190)
      return;
    if (run("slim", id, best))
      return;
    if (best->size && best->size < 192)
      return;
    if (run("shifted", id, best))
      return;
    if (best->size && best->size <= 192)
      return;
    if (length <= 87 && run("dense", id, best))
      return;
    if (run("aligned", id, best))
      return;
  } else if (!fast && length <= 184) {
    if (length <= 122 && run("cross", id, best))
      return;
    if (run("bridge", id, best))
      return;
  }
  if (best->size && best->size < 210)
    return;
  if (length <= 156 && run("pair", id, best))
    return;
  if (run("span", id, best))
    return;
  if (length > 156 && length <= 197)
    run("pair", id, best);
}
static void encode_record(Buffer *out, const unsigned char *data, size_t len) {
  set_source(data, len);
  Key best = {0};
  if (!length) {
    best.size = 1;
    verdict = MINIMUM;
  } else if (!strategy && run("quick", stream, &best)) {
    /* A short, complete prefix scan succeeded. */
  } else if (exact) {
    if (length > GUARANTEED)
      run("state", stream, &best);
    else
      run("exhaustive", stream, &best);
    if (verdict == UNKNOWN)
      fail("minimum not proved within search budget");
  } else if (strategy) {
    for (U i = 0; i < rounds && verdict == UNKNOWN; i++)
      run(strategy, stream + i, &best);
  } else {
    if (length <= 5 && (!fast || length <= 3))
      run("scan", stream, &best);
    if (length <= 2340)
      for (U i = 0; i < rounds && verdict == UNKNOWN; i++)
        optimize(stream + i, &best);
    if (!best.size) {
      U attempts = length > GUARANTEED && length < 4361 ? rounds : 1;
      for (U i = 0; i < attempts && verdict == UNKNOWN; i++)
        run("linear", stream + i, &best);
    }
  }
  if (verdict == UNREACHABLE)
    fail("source proved unreachable under Seed");
  if (!best.size)
    fail("no solution found with these search settings");
  char text[MAX_DIGITS + 3 * sizeof(size_t) + 2];
  size_t bytes = (size_t)sprintf(text, "%zu ", len);
  bytes += decimal(&best, text + bytes);
  if (verbose && first_choices) {
    Generator gen;
    init_mt(&gen, best.limb, (size_t)best.size);
    fprintf(stderr, "selected first byte 0x%02x\n",
            (unsigned)next_symbol(&gen));
  }
  if (verbose)
    fprintf(stderr, "%zu source bytes -> %zu Seed bytes (%s)\n", len, bytes,
            verdict == MINIMUM ? "proved minimum" : "verified candidate");
  append(out, text, bytes);
}
static bool supported(int c) { return c == '\n' || (c >= 32 && c <= 126); }
static Buffer encode(Buffer source) {
  Buffer out = {0};
  if (!bundle) {
    for (size_t i = 0; i < source.len; i++)
      if (!supported(source.data[i])) {
        fprintf(stderr,
                "siege: byte 0x%02x at offset %zu is outside Seed's alphabet\n",
                (unsigned)source.data[i], i);
        exit(EXIT_FAILURE);
      }
    if (gap_end && (source.len < 114 || source.len > 156))
      fail("window requires 114..156 source bytes");
    if (first_choices && !source.len)
      fail("--first requires nonempty source");
    encode_record(&out, source.data, source.len);
    return out;
  }
  /* An archive is explicitly framed so it cannot be confused with one
     Seed program. Each payload record is a normal, independent program. */
  append(&out, "SIEGE1\n", 7);
  unsigned char buf[CHUNK];
  size_t n = 0;
  for (size_t i = 0; i < source.len; i++) {
    unsigned char c = source.data[i];
    bool escape = !supported(c) || c == '~';
    if (n + (escape ? 3 : 1) > CHUNK) {
      encode_record(&out, buf, n);
      append(&out, "\n", 1);
      n = 0;
    }
    if (escape) {
      const char digits[] = "0123456789ABCDEF";
      buf[n++] = '~';
      buf[n++] = digits[c >> 4];
      buf[n++] = digits[c & 15];
    } else
      buf[n++] = c;
  }
  if (n) {
    encode_record(&out, buf, n);
    append(&out, "\n", 1);
  }
  return out;
}
static int hexval(int c) {
  if (c >= '0' && c <= '9')
    return c - '0';
  if (c >= 'A' && c <= 'F')
    return c - 'A' + 10;
  fail("invalid archive escape");
  return 0;
}
static void unpack(Buffer *p) {
  size_t w = 0;
  for (size_t j = 0; j < p->len; j++) {
    int c = p->data[j];
    if (c == '~') {
      if (p->len - j < 3)
        fail("truncated archive escape");
      c = hexval(p->data[j + 1]) * 16 + hexval(p->data[j + 2]);
      j += 2;
    }
    p->data[w++] = (unsigned char)c;
  }
  p->len = w;
}
static void decode_record(Buffer *out, const unsigned char *line, size_t len,
                          const Buffer *ref) {
  size_t i = 0, begin, n;
  while (i < len && isspace(line[i]))
    i++;
  begin = i;
  while (i < len && !isspace(line[i]))
    i++;
  if (!number(line + begin, i - begin, &n))
    fail("invalid Seed length");
  while (i < len && isspace(line[i]))
    i++;
  begin = i;
  while (i < len && !isspace(line[i]))
    i++;
  size_t end = i;
  while (i < len && isspace(line[i]))
    i++;
  if (i != len)
    fail("extra data after Seed program");
  if (bundle && (!n || n > CHUNK))
    fail("invalid archive record length");
  if (ref && ref->len != n)
    fail("length mismatch");
  U *words = NULL;
  size_t count;
  if (!parse_decimal((const char *)line + begin, end - begin, &words, &count))
    fail("invalid Seed integer");
  Generator rng;
  init_mt(&rng, words, count);
  free(words);
  /* A single length may be much larger than the seed file. Validate
     the entire record first, then stream it in bounded memory. */
  FILE *fp = !bundle && !ref ? open_output() : NULL;
  unsigned char bytes[16384];
  for (size_t pos = 0; pos < n;) {
    size_t take = n - pos < sizeof bytes ? n - pos : sizeof bytes;
    for (size_t j = 0; j < take; j++)
      bytes[j] = (unsigned char)next_symbol(&rng);
    if (ref) {
      if (memcmp(bytes, ref->data + pos, take))
        fail("source mismatch");
    } else if (fp) {
      if (fwrite(bytes, 1, take, fp) != take)
        io_error(output_path ? output_path : "stdout");
    } else
      append(out, bytes, take);
    pos += take;
  }
  if (fp && fclose(fp))
    io_error(output_path ? output_path : "stdout");
}
static Buffer decode(Buffer program, const Buffer *ref) {
  Buffer out = {0};
  if (!program.len)
    fail("empty Seed input");
  if (!bundle) {
    decode_record(&out, program.data, program.len, ref);
    return out;
  }
  if (program.len < 7 || memcmp(program.data, "SIEGE1\n", 7))
    fail("invalid bundle header");
  for (size_t i = 7; i < program.len;) {
    size_t j = i;
    while (j < program.len && program.data[j] != '\n')
      j++;
    if (j == program.len)
      fail("truncated archive record");
    decode_record(&out, program.data + i, j - i, NULL);
    i = j + 1;
  }
  unpack(&out);
  if (ref && (ref->len != out.len ||
              (out.len && memcmp(ref->data, out.data, out.len))))
    fail("source mismatch");
  return out;
}
int main(int argc, char **argv) {
  const char *paths[2] = {"-", NULL};
  int files = 0;
  bool positional = false, tuning = false, pattern_opts = false,
       compile_opts = false, list = false;
  U limit = 99, bytes = 9, first = 0;
  for (int i = 1; i < argc; i++) {
    const char *s = argv[i];
    if (positional || s[0] != '-' || !s[1]) {
      if (files >= 2)
        fail("too many input files");
      paths[files++] = s;
    } else if (!strcmp(s, "--"))
      positional = true;
    else if (!strcmp(s, "--help") || !strcmp(s, "-h")) {
      usage(stdout);
      return 0;
    } else if (!strcmp(s, "--version")) {
      puts("siege 1.6.0");
      return 0;
    } else if (!strcmp(s, "--verbose") || !strcmp(s, "-v"))
      verbose = 1;
    else if (!strcmp(s, "--bundle"))
      bundle = true;
    else if (!strcmp(s, "--pattern") || !strcmp(s, "--patterns")) {
      list = !strcmp(s, "--patterns");
      if (mode != ENCODE)
        fail("conflicting modes");
      mode = PATTERN;
    } else if (!strcmp(s, "--max-length") || !strcmp(s, "--max-bytes") ||
               !strcmp(s, "--start")) {
      if (++i == argc)
        fail("missing option value");
      pattern_opts = true;
      if (!strcmp(s, "--start"))
        first = arg_unsigned(argv[i]);
      else if (!strcmp(s, "--max-length"))
        limit = arg_unsigned(argv[i]);
      else
        bytes = arg_unsigned(argv[i]);
    } else if (!strcmp(s, "--decode") || !strcmp(s, "-d") ||
               !strcmp(s, "--check") || !strcmp(s, "-c")) {
      if (mode != ENCODE)
        fail("conflicting modes");
      mode = (!strcmp(s, "-c") || !strcmp(s, "--check")) ? CHECK : DECODE;
    } else if (!strcmp(s, "-o")) {
      if (++i == argc || output_path)
        fail("expected one output path");
      output_path = argv[i];
    } else {
      tuning = true;
      if (strcmp(s, "--seconds"))
        compile_opts = true;
      if (!strcmp(s, "--fast"))
        fast = true;
      else if (!strcmp(s, "--golf"))
        fast = false;
      else if (!strcmp(s, "--exact"))
        exact = true;
      else if (!strcmp(s, "--gap")) {
        if (gap_end || i + 2 >= argc)
          fail("expected one gap offset and length");
        U offset = arg_unsigned(argv[++i]);
        U count = arg_unsigned(argv[++i]);
        if (!offset || offset > 46 || count > 113 || offset + count < 87 ||
            offset + count > 113)
          fail("gap must start at 1..46 and end at 87..113 (exclusive)");
        gap_start = offset;
        gap_end = offset + count;
      } else if (!strcmp(s, "--slice")) {
        if (++i == argc || window_sliced)
          fail("expected one unsigned slice number");
        window_slice = arg_unsigned(argv[i]);
        window_sliced = true;
      } else if (!strcmp(s, "--first")) {
        if (++i == argc || first_choices || !*argv[i])
          fail("expected one nonempty list of first cells");
        first_choices = argv[i];
        for (const char *q = first_choices; *q; q++)
          if (!supported((unsigned char)*q))
            fail("unsupported first cell");
      } else if (!strcmp(s, "--stream") || !strcmp(s, "--rounds") ||
                 !strcmp(s, "--seconds") || !strcmp(s, "--method")) {
        if (++i == argc)
          fail("missing option value");
        if (!strcmp(s, "--stream"))
          stream = arg_unsigned(argv[i]);
        else if (!strcmp(s, "--rounds"))
          rounds = arg_unsigned(argv[i]);
        else if (!strcmp(s, "--seconds"))
          seconds = arg_seconds(argv[i]);
        else {
          strategy = argv[i];
          lookup(strategy);
        }
      } else {
        fprintf(stderr, "siege: unknown option %s\n", s);
        return EXIT_FAILURE;
      }
    }
  }
  if (strategy && !strcmp(strategy, "window")) {
    if (!gap_end || bundle || first_choices || mode != ENCODE)
      fail("window requires --gap OFFSET LEN and plain Seed output");
  } else if (gap_end || window_sliced) {
    fail("--gap and --slice require --method window");
  }
  if (first_choices &&
      (bundle || !strategy ||
       (strcmp(strategy, "beam") && strcmp(strategy, "nested") &&
        strcmp(strategy, "partial") && strcmp(strategy, "partial128"))))
    fail("--first requires --method beam, nested, partial or partial128 and plain Seed output");
  if (!rounds)
    fail("rounds must be positive");
  if ((strategy && fast) ||
      (exact && (fast || strategy || bundle || rounds != 1)))
    fail("conflicting search options");
  if (mode != PATTERN && pattern_opts)
    fail("template options require --pattern or --patterns");
  if (mode == PATTERN && (bundle || compile_opts))
    fail("conflicting template and compilation options");
  if (mode != ENCODE && mode != PATTERN && tuning)
    fail("search options require compilation");
  if (mode == CHECK ? (files != 2 || output_path != NULL) : files > 1) {
    usage(stderr);
    return EXIT_FAILURE;
  }
  if (files == 2 && !strcmp(paths[0], "-") && !strcmp(paths[1], "-"))
    fail("cannot read both inputs from stdin");
  if (output_path && !strcmp(output_path, "-"))
    output_path = NULL;
  if (output_path && !strcmp(output_path, paths[0]))
    fail("input and output must be different files");
  init_tables();
  Buffer in = read_file(paths[0]), out;
  if (mode == PATTERN) {
    if (limit > INT_MAX || bytes > 14 ||
        !(list ? parse_patterns : parse_pattern)(in.data, in.len, (int)limit,
                                                 (int)bytes))
      fail("invalid template or limits (see --help)");
    Key result;
    if (!attempt_search(pattern_search, first, seconds, &result))
      fail("no template result within search limits");
    char text[32];
    int written =
        snprintf(text, sizeof text, "%zu %" PRIu32, length, result.limb[0]);
    if (written < 0 || (size_t)written >= sizeof text)
      fail("cannot format key");
    out = (Buffer){0};
    append(&out, text, (size_t)written);
    if (verbose)
      fprintf(
          stderr,
          "%zu source bytes, %d Seed bytes, minimum in template search range\n",
          length, written);
  } else if (mode == ENCODE)
    out = encode(in);
  else if (mode == DECODE)
    out = decode(in, NULL);
  else {
    Buffer ref = read_file(paths[1]);
    out = decode(in, &ref);
    if (verbose)
      fprintf(stderr, "verified %zu source bytes\n", ref.len);
    free(ref.data);
  }
  if (mode == ENCODE || mode == PATTERN || (mode == DECODE && bundle))
    write_file(out);
  free(in.data);
  free(out.data);
  return 0;
}
