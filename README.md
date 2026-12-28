# siege

Compile a Befunge-98 source file to a [Seed](https://github.com/TryItOnline/seed) program. Siege writes two decimal integers separated by one space, with no trailing newline. The first is the source length in bytes. By default, the second makes the original CPython 2.7 generator produce the file byte for byte.

The compiler, decoder, search algorithms and offline test driver are written in C99. They use the standard C and math libraries. No interpreter, solver package or database of answers is required.

## Quick start

Build with a C99 compiler and GNU Make on a Unix-like system. A 64-bit machine is recommended. For a build tuned to the current machine, use `make -j CFLAGS="-O3 -march=native"` on a compiler that supports it.

```sh
make -j
make test
./siege --fast examples/limitlisp.b98 -o limitlisp.seed
./siege --check limitlisp.seed examples/limitlisp.b98
./siege --decode limitlisp.seed -o recovered.b98
cmp examples/limitlisp.b98 recovered.b98
```

For the shortest searches, omit `--fast`. Some methods need minutes of CPU time and hundreds of megabytes of memory. Use `-v` to watch the methods, word counts and proof status on stderr.

```sh
./siege --method span -v examples/limitlisp.b98 -o limitlisp.seed
printf '@' | ./siege --exact -v
```

Siege preserves line endings, spaces, comments, data cells and the last byte. An editor adding a newline changes the problem. It verifies the whole generated source before accepting a candidate. It never executes the instructions. Running Seed separately can execute arbitrary code, including shell commands. Review the source first.

## What fits in one Seed program?

Seed generates printable ASCII (`0x20` through `0x7e`) and LF. Its target is the two-dimensional concurrent filesystem Befunge-98 dialect in PyFunge. Siege treats the input as bytes, so it can also encode text and incomplete programs in that alphabet. It does not interpret, validate or rewrite the instructions.

| Source length | Coverage for the Seed alphabet |
| --- | --- |
| 0–2,292 bytes | Every source has a constructive solution. Use `--method linear` for that construction. |
| 2,293–4,360 bytes | The solver tests the actual constraints. Search can be expensive, and some inputs have no solution. |
| 4,361 bytes and longer | A prefix determines at most one initial state. Siege checks the entire suffix and can prove the shortest key length or rule the source out. |

There is no fixed input length limit in the compiler. The input file and any decoded bundle must fit in memory. A single record decodes to a stream. Lengths must fit in `size_t`. The original interpreter has its own resource limits. At any fixed length there are at most 2^19936 initial states, while there are 96^n possible source strings. Already at 3,028 bytes the latter count is larger. An arbitrarily long integer cannot make every file representable.

See [How it works](DESIGN.md) for the construction, rank tests and exact search.

## Command line

```text
siege [OPTIONS] [SOURCE]
siege --pattern [OPTIONS] [TEMPLATE]
siege --patterns [OPTIONS] [LIST]
siege --decode [--bundle] [-o FILE] [SEED]
siege --check [--bundle] SEED SOURCE
```

Omit the input filename or use `-` to read stdin. Output defaults to stdout. A check takes both filenames, prints nothing on success by default and returns nonzero on any failure. A failed search leaves an existing output file untouched.

| Option | Effect |
| --- | --- |
| `-o FILE` | Write the result to FILE. |
| `-v`, `--verbose` | Report the method, stream, CPU time and result on stderr. |
| `--golf` | Default. Try compact key layouts and fall back to a general solver. |
| `--fast` | Skip the most expensive short-source searches. Long inputs can still be difficult. |
| `--exact` | Emit only a proved minimum in decimal bytes. A timeout is inconclusive and emits nothing. |
| `--stream N` | Start randomized searches at unsigned 32-bit stream N. Default 0. |
| `--rounds N` | Try N consecutive streams and keep the least key found. Default 1. Deterministic methods do not benefit from repeats. |
| `--seconds S` | Soft CPU budget per method per attempt. Default 600. Use 0 for no timer. Internal heuristic work limits still apply. |
| `--first CHARS` | With `--method beam`, `--method nested`, `--method partial` or `--method partial128`, replace the first cell constraint with the characters listed. |
| `--gap OFFSET LEN` | Allow `window` to vary LEN printable cells starting at zero-based byte OFFSET. |
| `--slice N` | Restrict `window` to one part of a stream, numbered 0 through 4294967295. |
| `--method NAME` | Restrict the search to one method, with no fallback. |
| `-d`, `--decode` | Recover the byte stream. |
| `-c`, `--check` | Compare all recovered bytes against the original. |
| `--bundle` | Use the separate archive format described below. |

A **verified candidate** decodes correctly. A **proved minimum** additionally rules out every shorter decimal program for the same bytes. This objective fixes the source, including its length. It says nothing about shorter Befunge programs with equivalent behavior. `--exact` uses exhaustive numeric search for small inputs and state search above 2,292 bytes. Numeric search becomes impractical very quickly. Try it on one to four bytes or on a long known-reachable file. An unsuccessful heuristic search does not prove impossibility.

### Methods

| Name | Source bytes | Technique |
| --- | ---: | --- |
| `quick`, `scan` | any | Test the first 65,536 keys (2^22 for four bytes) or all 2^32 single-word keys in increasing order. |
| `beam` | 1–20 | Search six overlapping repetitions of a 92-word key. |
| `nested` | 1–40 | Five repetitions of a 124-word key. Opt in with an explicit method and search stream. |
| `partial` | 1–45 | Four full repetitions and 116 words of a fifth. Uses a 127-word key. Opt in with an explicit method and search stream. |
| `partial128` | 1–45 | Four full repetitions and 112 words of a fifth. Uses a 128-word key. Opt in with an explicit method and search stream. |
| `ring132` | 1–48 | Explore a 132-word key with a beam of four-row prefixes. Opt in with an explicit method. |
| `ring` | 1–46 | Join two groups across four rows. Streams 0, 1 and 2 use 134, 133 and 136 words. The default golf pass tries 133 first, then 134. |
| `dense`, `compact`, `triple` | 1–87, 1–73, 1–73 | Join blocks of changes that cancel across three or four repetitions. |
| `direct`, `slim`, `shifted`, `aligned` | 74–114 | Solve three overlapping rows with 186, 190, 192 or 198 words. |
| `sieve` | 74–114 | Search 184 words using high-byte displacement masks. Opt in with an explicit method and a long time budget. |
| `indexed` | 74–114 | Search 184 words with a longer inner interval and one retry at a preceding pair. Use `--seconds 0` for a complete stream. |
| `window` | 114–156 | Search 176 words with an explicitly declared unused interval. Requires `--gap`. |
| `cross` | 115–122 | Check both output contributions while joining two rows at 214 words. |
| `bridge` | 115–184 | Join two rows and a partial third at 242 words. |
| `pair` | 1–197 | Solve pairs of repeated key columns. |
| `span` | 1–2,340 | Eliminate free middle words, then satisfy the repeated ends. |
| `linear` | any | Solve in state space and recover an integer key. |
| `state` | 2,293 and up | Search the complete compatible state space for a minimum. |
| `exhaustive` | any | Enumerate nonnegative integers by magnitude through 624 words. |

The ranges indicate eligibility. A heuristic can miss even inside its range. `--seconds 0` with an exhaustive search can run for an impractical length of time. The compiler runs one search at a time. For parallel experiments, use different `--stream` and `-o` values in separate processes.

### Splitting a long search

The optional `nested` method divides each final search into 4,096 parts. The quotient of the stream number by 4,096 selects a starting configuration and the remainder selects the part to scan. Use distinct streams to divide work between processes. Some configurations yield no usable join. A miss in one part says little about the other parts.

The `partial` method divides the final search into 128 parts. For example, stream 979 selects configuration 7 and part 83, counting from zero. It reproduces the tab-separated decimal adder in [siege-golf](https://github.com/nn-ht/siege-golf/tree/main/84260). The last 11 words of this key appear only four times. Changes there can be cheaper to combine because they leave the shorter fifth row untouched.

The `partial128` variant also uses 128 parts. Stream 2484 selects configuration 19 and part 52. It reproduces a 1,227-byte adder that accepts space-separated signed decimal integers. Run `make test-partial` to rebuild both adders and check their decoded sources.

Run `make test-nested` to reproduce a 1,189-byte result using stream 1970. Its input is the first 31 bytes of the display example, a compiler test fragment. The full display program has its own separate example and score. This target replays the successful part of a much longer search.

### Searching across an unused interval

For a program that jumps over unused cells, `--method window --gap 46 41` allows Siege to fill offsets 46 through 86 with printable ASCII. All other bytes must match. The source must have 114 to 156 bytes. The gap must start at an offset from 1 to 46, and its exclusive end must be from 87 to 113. A gap cannot contain a newline in the generated program.

Confirm that your program can neither execute the replaced cells nor depend on their contents. Siege only checks the specified bytes. Use `--decode` to save the complete generated source and `--check` to verify that file.

The full search can use about 3 GiB. With `-v` it reports a slice number for a successful path. Add `--slice N` with the same stream to revisit that region using a smaller table. Both searches are heuristic. Hash collisions and work limits can change which candidates survive. The [SKI example](https://github.com/nn-ht/siege-golf/tree/main/205809) includes a tested recipe.

## Searching for a playfield

For a fixed playfield with several valid first instructions, use `--first CHARS` with `--method beam`, `--method nested`, `--method partial` or `--method partial128`. All four can postpone the first cell until the final check. The list consists of literal Seed characters. The first source byte occupies one position and is replaced by a member of the list. All remaining bytes must match exactly. For example, `--first 'z> '` allows a no-op, an eastward turn or a space. Verify that every alternative is safe for the actual control flow. This option needs a nonempty plain source. Use `-v` to see the selected byte or `-d` to save the resulting source. Use that decoded file for `-c`.

Use `--pattern` when you can choose some cells freely. A match covers the entire generated source. For example, an unassigned uppercase instruction reflects the instruction pointer. A program can step backwards across the left edge and use the end of the row while leaving a gap in the middle.

```sh
printf '%s' '+&[A-Z]*@;.' | ./siege --pattern --max-bytes 8 -o sum.seed
cat sum.seed
./siege -d sum.seed
```

The result is `9 458785`. It expands to `+&C5f]@;.`. The initial addition produces zero. The first `&` reads a natural number, `C` reflects, and the same `&` reads a second number. The backward pass adds the two, wraps to the dot and prints the sum. The comment skips around to the halt. Test the decoded program before relying on its behavior. Template matching only checks cells, and a different reflection or wrap can change the path.

| Syntax | Meaning |
| --- | --- |
| `?` | One printable ASCII cell |
| `*` | Zero or more printable ASCII cells, at most one star per template |
| `[abc]`, `[0-9A-F]` | One listed cell or a member of an inclusive range |
| Backslash | Quote the next byte literally, including inside a class |
| Literal LF | Start a new row. The two wildcards never consume LF. |

The template alphabet is printable ASCII and LF. Include literal line breaks intentionally. A hyphen at the beginning or end of a class is literal. Quote special characters to remove ambiguity. Empty classes, reversed ranges and empty templates are errors.

Use `--patterns` to minimize over a list of up to 64 alternatives in one pass. Each line is a separate template. The final LF is optional. Empty lines are errors. Use the single-template option for a playfield that contains LF.

~~~sh
printf '%s\n' '12+.@' '21+.@' '3.@' | ./siege --patterns --max-bytes 9
~~~

Both modes select one result. A list shares key generation across alternatives. It is often much faster than launching the same search once per template.

The search tests nonnegative 32-bit keys from `--start N` (default 0) through 4294967295. `--max-length N` caps the generated source including LF. The default is 99. The largest limit is `INT_MAX`, normally 2,147,483,647. Each template has room for 113 cells outside the variable gap. The gap can extend through a longer row, up to the first LF or the requested length limit. `--max-bytes N` caps the complete decimal Seed file at 3 to 14 bytes (default 9). Only positive lengths are considered. A successful search minimizes the total byte count in those bounds, then the integer key, then the generated length. A timeout emits nothing. Combine this mode with `--seconds`, `-o` and `-v`. The usual compiler treats every template character literally.


A long gap only incurs work for keys that match the prefix. This example finds a 1,028-cell playfield. Its first LF comes immediately after the final apostrophe.

~~~sh
printf "%s" "{BMau>*Txk~uf'" | ./siege --pattern --max-length 2000 --max-bytes 9
~~~

## Examples

The [example guide](examples/README.md) includes two versions of Hello, World!, three numeric programs, a two-dimensional turn and LimitLISP. Run `make test-examples` to reproduce them all.

### LimitLISP

The [native Befunge interpreter](examples/limitlisp.b98) takes a pair containing a program and its argument. It runs the [445-byte evaluator](examples/limitlisp.lisp) used by [chasm](https://github.com/nn-ht/chasm). See [the example notes](examples/README.md) for the encoding and how to run it. The 564-byte interpreter compiles to a 3,038-byte [Seed program](examples/limitlisp.seed) using 315 words.

Run `make test-full` to recompute the coverage checks. Run `make test-golf` to reproduce LimitLISP byte for byte. With the original interpreter installed, run `make test-runtime SEED=/path/to/seed` for native and self-interpretation tests.

The [siege-golf](https://github.com/nn-ht/siege-golf) repository holds the golf programs and their individual build recipes.

## Lossless archives

For a file outside the alphabet or one that cannot fit a single record, `--bundle` stores multiple records. A bundle **requires unpacking**. The Seed interpreter cannot execute it directly.

```sh
./siege --bundle --method linear input.bin -o input.sgb
./siege --bundle --check input.sgb input.bin
./siege --bundle --decode input.sgb -o copy.bin
```

The header is `SIEGE1` followed by LF. Each subsequent line is a separate Seed record followed by LF. Payloads contain at most 2,292 generated bytes each. A tilde or unsupported byte becomes `~HH` in uppercase hexadecimal. Concatenate decoded payloads and unescape once. An empty bundle consists only of the header.

## License

Siege is licensed under [GNU GPL version 3 only](COPYING).
