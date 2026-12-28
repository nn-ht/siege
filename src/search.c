/* Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only. */
#include "siege.h"
#include <setjmp.h>
#include <time.h>

U a[625], b[625], k[625];
const unsigned char *src;
const char *first_choices;
/* Only an explicit window search can relax these offsets. */
U gap_start, gap_end;
size_t length;
int verbose;
enum Verdict verdict;

void set_source(const unsigned char *data, size_t len) {
  src = data;
  length = len;
  verdict = UNKNOWN;
}
bool check(int n) {
  if (n < 1 || n > MT)
    return false;
  Key key;
  for (int i = 0; i < n; i++)
    key.limb[i] = k[i + 1] - i;
  if (n > 1 && !key.limb[n - 1])
    return false;
  if (gap_end) {
    Generator scan;
    init_mt(&scan, key.limb, (size_t)n);
    for (size_t i = 0; i < length; i++) {
      int c = next_symbol(&scan);
      if (i >= gap_start && i < gap_end ? c == '\n' : c != src[i])
        return false;
    }
    return true;
  }
  if (!first_choices)
    return matches(key.limb, (size_t)n, src, length);
  /* The first symbol depends on the final wrap. The beam searches can defer
     that constraint until a candidate survives the word-396 filter. */
  Generator gen;
  init_mt(&gen, key.limb, (size_t)n);
  if (!length || !strchr(first_choices, next_symbol(&gen)))
    return false;
  for (size_t i = 1; i < length; i++)
    if (next_symbol(&gen) != src[i])
      return false;
  return true;
}

/* All scratch allocations belong to one invocation. No search retains
   pointers across attempts, including the early return on a timeout. */
typedef union Allocation Allocation;
union Allocation {
  long double align_number;
  void *align_pointer;
  struct {
    Allocation *next, *prev;
  } link;
};
static Allocation *head;
static jmp_buf abort_search;
static clock_t started;
static double time_limit;
void give_up(void) { longjmp(abort_search, 1); }
void poll_time(void) {
  if (time_limit > 0) {
    clock_t now = clock();
    if (now != (clock_t)-1 &&
        ((double)now - (double)started) / CLOCKS_PER_SEC >= time_limit)
      longjmp(abort_search, 2);
  }
}
void *grow(void *old, size_t count, size_t size) {
  if (!size || count > (SIZE_MAX - sizeof(Allocation)) / size)
    longjmp(abort_search, 3);
  Allocation *base = old ? (Allocation *)old - 1 : NULL;
  Allocation *prev = base ? base->link.prev : NULL,
             *next = base ? base->link.next : head;
  Allocation *h = realloc(base, sizeof(*h) + count * size);
  if (!h)
    longjmp(abort_search, 3);
  h->link.prev = prev;
  h->link.next = next;
  if (prev)
    prev->link.next = h;
  else
    head = h;
  if (next)
    next->link.prev = h;
  return h + 1;
}
void *allocate(size_t count, size_t size) {
  void *p = grow(NULL, count, size);
  memset(p, 0, count * size);
  return p;
}
void release(void *ptr) {
  if (!ptr)
    return;
  Allocation *p = (Allocation *)ptr - 1;
  if (p->link.prev)
    p->link.prev->link.next = p->link.next;
  else
    head = p->link.next;
  if (p->link.next)
    p->link.next->link.prev = p->link.prev;
  free(p);
}
bool attempt_search(Search search, U stream, double seconds, Key *answer) {
  assert(!head);
  started = clock();
  time_limit = seconds;
  memset(a, 0, sizeof a);
  memset(b, 0, sizeof b);
  memset(k, 0, sizeof k);
  z[624] = 0;
  reseed(stream);
  int n = 0;
  switch (setjmp(abort_search)) {
  case 0:
    n = search(stream);
    break;
  case 2:
    if (verbose)
      fprintf(stderr, "time budget exhausted\n");
    break;
  case 3:
    fprintf(stderr, "siege: out of scratch memory\n");
    break;
  default:
    break;
  }
  while (head)
    release(head + 1);
  if (!n)
    return false;
  if (n < 1 || n > MT || !check(n)) {
    fprintf(stderr, "siege: search failed independent verification\n");
    exit(EXIT_FAILURE);
  }
  answer->size = n;
  for (int i = 0; i < n; i++)
    answer->limb[i] = k[i + 1] - i;
  return true;
}
