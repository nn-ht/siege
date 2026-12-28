# Examples

Each `.b98` is the input to Siege. The matching `.seed` is the complete program for the original interpreter. Run `make test` to check all seven pairs or `make test-examples` to repeat the searches, which can take several minutes.

| File | Input and output |
| --- | --- |
| [hello](hello.b98) | Prints `Hello, World!` without a newline. The 887-byte result uses a 92-word key. |
| [hello-888](hello-888.b98) | Earlier 888-byte version of the same greeting. |
| [turn](turn.b98) | Turns through three rows and prints `7` followed by a space. |
| [zero](zero.b98) | Reads a nonnegative decimal integer and prints 1 for zero or 0 otherwise. |
| [add](add.b98) | Adds two nonnegative decimal integers. |
| [display](display.b98) | Displays the digit 0 through 9 selected by the input in a five-by-five grid. |
| [limitlisp](limitlisp.b98) | Evaluates a program and argument represented by binary trees. |

For the numeric examples, terminate each input number with a newline. The Funge decimal reader skips signs.

## LimitLISP

[limitlisp.b98](limitlisp.b98) is a native Befunge-98 interpreter for the tree language used in [chasm](https://github.com/nn-ht/chasm/tree/main/examples). It reads one well-formed pair from standard input and writes a single result tree without a newline. No shell command, external language or Funge extension is needed.

An empty tree is `)`. A pair is `(` followed by its left tree and its right tree. The left subtree of the input is the program, and the right subtree is its argument. Supply the encoding without whitespace.

### Try it

From the repository root, with the original Seed executable on your path, run

```sh
make test-golf
printf '())' | seed examples/limitlisp.seed
```

This applies the identity program to the empty tree and prints `)`. The following three runs each print `(())())`. They apply a program that pairs its argument with itself, then do it through one and two copies of the [LimitLISP evaluator](limitlisp.lisp).

```sh
p=$(cat examples/limitlisp.lisp)
t='(((()))())())'
printf '%s' "$t" | seed examples/limitlisp.seed
printf '(%s%s' "$p" "$t" | seed examples/limitlisp.seed
printf '(%s(%s%s' "$p" "$p" "$t" | seed examples/limitlisp.seed
```

### Instructions

Write `0` for the empty tree, `(a.b)` for a pair, and `Y` for `(0.0)` in this table.

| Tree | Result |
| --- | --- |
| `0` | Current argument |
| `(0.e)` | Left child of the value of e |
| `(Y.e)` | Right child of the value of e |
| `((0.Y).t)` | Literal tree t, or the initial argument when t is empty |
| `((Y.0).(a.b))` | Pair of the values of a and b |
| `((Y.Y).(p.(a.b)))` | Value of a if p evaluates to a pair, otherwise value of b |
| `(((Y.0).Y).e)` | Run this program with the value of e as the new argument |

Both projections of the empty tree are empty. Conditional evaluation visits only the selected branch. A tail call reuses the pending continuation.

### Reading the playfield

The first line initializes the allocator and the empty tree. The second dispatches by setting the direction vector with `x`. Number the instruction rows that follow from 1. Rows 1–5 read the input and initialize the evaluator. Rows 6–13 dispatch expressions. Row 14 prints a tree token. Rows 15–20 resume pending operations, and rows 21–24 walk the result and stop.

Each pair gets a negative x coordinate. The two children occupy rows 13 and 14 in that column. Zero denotes the empty tree. Cells 0–4 on the initialization line hold the allocator, program, initial argument, current argument and one temporary value. The ordinary Funge stack stores partial parses and pending evaluations. Pair storage grows until the interpreter exits. Malformed input and resource exhaustion are outside the example's contract.
