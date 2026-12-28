# How Siege works

## The target

The original Seed interpreter in [Try It Online](https://github.com/TryItOnline/seed) initializes CPython 2.7's random number generator with an integer. It calls `randint(32, 127)` once per byte and changes 127 to LF. The output is loaded into a two-dimensional Funge space. Modern Python versions can use a different procedure for drawing bounded integers.

For a pair of successive tempered words `hi` and `lo`, let

```text
u = (hi >> 5) * 2^26 + (lo >> 6)
x = 3 * u
d = floor(x / 2^48)
```

Multiplication by 96 in binary64 rounds before truncation. Just below an integer boundary in the scaled product, the half-ulp expressed in units of `x` is below one for `d < 32`, one for `32 <= d < 64` and two above that. At a tie, the integer boundary is the even choice. Increment `d` when `(d+1)*2^48 - x <= floor(d/32)`. The resulting index selects an ASCII byte or LF. `bin96` implements this using integers. The test driver checks both sides of all 95 internal boundaries.

The first five bits of `hi` determine `floor(d/3)`. Rounding cannot cross a multiple-of-three boundary because the smallest positive gap there is three. Each remaining third also gives one necessary linear constraint on the next two bits. In the outer thirds the sixth bit is fixed. In the central third the sixth and seventh bits differ.

## From a state to a decimal integer

The magnitude of a Seed integer is split into little-endian 32-bit words. Write `K[i]` for word `i` plus `i-1`, using one-based indices. The adjusted words repeat in the first initialization pass. Let `Z` be the fixed initial array, `A` the values written by that pass and `B` the final array. The internal arithmetic wraps modulo 2^32.

```text
f(x) = 1664525 * (x XOR (x >> 30))
g(x) = 1566083941 * (x XOR (x >> 30))
A[0] = Z[0]
A[i] = (Z[i] XOR f(A[i-1])) + K[1 + (i-1) mod p]      for 1 <= i <= 623
A[624] = (A[1] XOR f(A[623])) + K[1 + 623 mod p]
B[2] = (A[2] XOR g(A[624])) - 2
B[i] = (A[i] XOR g(B[i-1])) - i                         for 3 <= i <= 623
B[1] = (A[624] XOR g(B[623])) - 1
B[0] = 0x80000000
```

Here `p` is at most 624. With `B` fixed, the equations determine `A[624]` and `A[2..623]`, hence all columns `K[3..623]`. For each candidate period up to 622, check for repetition, recover the first two columns and test the wrap. Reject a zero most significant word on a multiword key.

For period 623, write `c = Z[1] XOR f(Z[0])`, `v = f(A[623])` and `y = A[1]`. The remaining equation is

```text
A[624] + c = y + (y XOR v) = v + 2 * (y AND ~v).
```

The program tests the forced bits directly. Only the lowest two limbs can still vary. When their range crosses a power of ten it checks the remaining choices for a shorter decimal spelling.

Period 624 always works. Set `K[624] = 624` so the highest integer limb is 1. This determines `A[1]` by the wrap equation and fixes the other two columns. Keys longer than 624 words use a different initialization schedule, but they reach a state of the same form. Every such state already has the shorter representative above. The decoder accepts those longer keys too.

## Short keys

The compact searches work directly with the periodic columns. They build several rows of `A` in parallel. Adding an offset to one key word and applying a common correction in the next column can leave every later value of `A` unchanged. Siege finds such offsets by lifting constraints one bit at a time. Both multipliers are odd and the fold is its own inverse, so it can also walk either recurrence backwards.

- `beam.c` ranks groups of compatible changes across six repetitions, joins the rows from opposite ends and replays the second pass in independent lanes.
- `triple.c` divides the changes into blocks and balances the number of choices on the two sides of a join. `four.c` closes four simultaneous first-pass paths.
- `rows.c` uses the separation of 396 between contributions to a high output word. For 198 words the contributions align. For 186 words they are displaced by 24 columns. The forward and backward searches schedule each test when its two contributions become available. `join.h` provides the shared middle join, also used in `bridge.c`.
- `linear.c` implements `span` for a larger key. Eliminate unrepeated middle words first, reduce the constraints on the two overlapping ends, then recover the middle by substitution.

The last repeated column of a `span` search can face more constraints than fit comfortably in a direct scan. Its two state words have the forms `((lo + key) XOR g0) - i` and `((hi + key) XOR g1) - j`. Split the key at bit 16. The low half affects the high halves only through two carries and two borrows. For each of these 16 classes, tabulate the low half’s contribution to the parity equations. The high half gives the complementary parity vector. Only matching pairs need a full wrap check.

The score and work limits are heuristics. The final acceptance test reinitializes the generator from the proposed integer words and compares every byte, including the first character and the suffix.

## A constructive coverage test

There are 623 free words of `B`. Twisting and tempering are linear over GF(2). Each output bit is therefore an affine form in 19,936 variables. The implementation traces a bit mask backwards through the recurrence, combining dependencies before expanding them. The fixed high bit of `B[0]` contributes a constant.

The first eight high bits in each of 2,180 samples give a matrix of rank 17,440. Every assignment of those high bytes is possible. Within each group of three symbols choose the next three bits as `00x`, `011` or `100`, or `11x` for the low, central or high third respectively. These subintervals stay inside the intended bin for every suffix. Each choice needs only two further linear equations. Solving this smaller system and applying the 624-word construction covers all alphabet strings of this length and every shorter prefix.

The high-byte test is stronger than necessary. We can guarantee **2,292 bytes** by proving that the seven equations chosen per symbol are independent for every possible sequence of low, central and high thirds.

Number the bits of the high byte 0 through 7 from most significant to least. Let `e[j]` select bit j. In addition to bits 0 through 4, the outer thirds use `e[5]` and `e[6]`. The central third uses `e[5] XOR e[6]` and `e[6] XOR e[7]`. For any dependence, let `x` be the coefficient at bit 7 and `y` the XOR of the coefficients at bits 5 and 6. At each position, the outer choice forces `x = 0` and the central choice forces `x = y`. Thus every possible dependence must satisfy `x => y` at each position.

[tests/coverage.h](tests/coverage.h) eliminates all 18,336 high-byte rows while tracking these two coefficients per position. It obtains a basis of 334 dependencies. Any linear combination is described by 334 unknown bits, and each implication now involves two linear forms in those bits. The test propagates forced equations when a form is constant or the two forms differ by a constant. It also tries setting an antecedent to one. A contradiction forces it to zero. This yields 334 independent homogeneous constraints, so only the zero combination survives. Consequently every allowed selection of seven rows per symbol has full row rank, for any right-hand side. Every shorter source extends to a source of length 2,292 by adding arbitrary alphabet bytes.

At 4,361 samples the five compulsory high bits alone give rank 19,936. Thus at most one state can match. Additional compulsory constraints often determine it earlier. The solver tests the whole file even when the state is known from a shorter prefix. Run `make test-full` to recompute the certificate and both ranks from the recurrence.

## Between the rank bounds

After compulsory elimination, `interval.h` expresses the state in the remaining variables. Each symbol is an inclusive bound on a binary suffix, with an orientation bit in the middle third. Endpoint calculations use the exact rounding rule. Propagation binds forced bits. At a free bit below a 1 in the bound, the strict branch satisfies the comparison and the equal branch continues. Reversible elimination lets the solver backtrack without copying a matrix at each branch.

A second reduction works on local windows. Three neighboring final words determine one interior key column. `period.c` projects each window onto its independent variables, enumerates its small image in Gray code order and intersects candidate values at equal column positions. A forward walk tests consistency between overlapping windows. A cap on this optimization can leave the result unproved.

For a period `p >= 312`, only the first `624-p` and final `626-p` state words are needed to check all repeats, the wrap and the leading key word. The solver first checks windows of three state words against their repeated column partners. Bits shared by all surviving window values are forced at that period. If all smaller periods were excluded, enumerate independent boundary bits and ask for one feasible middle completion per competitive choice. The smallest possible number with that leading word gives a lower bound on decimal length. If the bound and the candidate have different digit counts, exact mode continues.

When these reductions cannot settle a minimum, exact mode traverses all compatible interval branches and free assignments, subject to the time budget. That cost can be exponential. Ordinary golf mode can stop at a verified candidate. A timeout does not establish unsatisfiability.
## Additional searches

The `ring` method places the high output window across a key boundary. It solves the beginning of that window backwards. After choosing a final B word that produces the first character, it partitions the adjustable columns into two blocks. Independent forward and backward joins preserve each block's exit in the fourth repetition. In the remaining three repetitions, the first block can be evaluated once per left candidate and the last block once per right candidate. Only the two intervening periods have to be evaluated over their Cartesian product.

At a period of 132 words the fourth row starts exactly at output offset 396. The `ring132` search uses this alignment to choose B[396] directly. Fewer free columns remain before the row ends. A locally favorable column can reduce the choices available in its neighbors, so each layer retains 32 prefixes ranked by the sum of the logarithms of their correction counts. Batches of 16 proposals each nominate one child. Once a path is selected, the search recomputes its exact corrections and joins the same two blocks as `ring`. This is a heuristic for finding a smaller key. Every successful key is replayed with the ordinary generator.

The `sieve` method varies the top byte of a word. When that change keeps the top two bits of the word fixed, it leaves the fold correction and the low 24 product bits unchanged. A table indexed by the six variable bits in each high byte filters displacements that preserve the fold bits for both tracks. Full recurrence checks decide which surviving changes can be combined. Restricting the displacements this way can discard valid programs.

The `indexed` search moves the suffix boundary from column 174 to 182. This gives four more pairs freedom to change the middle row before the final join. It tries a shorter sequence of distinct first words per pair. If a pair has too few alternatives, it can revisit the preceding pair once.

Both 184-word methods index the choices at column 133 by three bits from each of the two tempered prefixes. For a candidate that passes the full symbol test, the top five bits of the tempered word equal the symbol index divided by three, rounded down. Tempering and the twist are linear over XOR. For the selected bits, subtracting 133 only flips the parity contribution unless it borrows into the upper half of the word. Subtracting 501 on the other track can matter when it borrows into bit 15. Two extra bit sets cover every possible borrow by matching bits 8–14 and 9–14 respectively. The union is scanned in the original order and each survivor still has to pass both complete symbol tests.

The `cross` method for 115–122 bytes uses two complete 214-word rows and a 196-word tail. In the internal join the upper row also controls a previously started sample. The search schedules both sample checks when the missing contributions become available.

## An unused interval and a 176-word key

In `triple.c`, the `window` method uses a 176-word key that repeats three times with a final 96-word prefix. The two contributions to an output are 396 columns apart, or 44 modulo 176. If source offsets 46 through 86 can vary, columns 136 through 171 can change in all three full rows. For sources up to 156 bytes the other constrained contributions fall outside those columns. At twist index 227, the generator begins reusing already twisted words. Counting samples from zero, the high bits of sample 113 still use the original word 623. Those of sample 114 use the updated word 1. The search checks both cases when the final prefix column fixes the wrap.

The first pass uses the three-row changes from the same file. Each choice changes one column and cancels its effect on the next column. A dynamic program divides the free interval into four blocks. Each block has two halves whose choice indices must fit in 32 bits. The score discounts excess choices on the side stored in the hash table.

The second pass first joins the two halves of each block to preserve four boundary states in row zero. Pairs of blocks then meet on row one. Finally the two remaining groups meet on row two. These seven 32-bit matches motivate the search for about 224 bits of choices. The estimate assumes roughly uniform states and does not guarantee a solution. Siege replays the complete key and checks every constrained byte plus the printable range in the gap.

Each half-block has a mixed-radix path index. A slice divides each half into 16 consecutive ranges. The eight four-bit range numbers occupy one 32-bit unsigned integer, starting with the low bits for the first half of the first block. The slice narrows the search and uses a smaller hash table.

## Choosing a length and key together

For an anchored template, the literal prefix is independent of the source length. A single variable gap shifts every suffix constraint by the same amount. Checking each candidate alignment from left to right finds the shortest matching length for a given key. The first newline ending the gap rules out every longer alignment. A shorter length never increases the decimal cost for a fixed key.

The scanner initializes 64 consecutive keys in transposed order. The first 113 symbols use the first 226 twisted output words. All of their operands come from the original state, so the scanner computes only the output words it actually needs. If a surviving template needs a later symbol, the scanner starts a scalar generator at that key and advances it past those 113 positions. Each further symbol is generated once and cached until the key changes. Shortening a candidate discards no alignments that could improve the ordering. An exact-source comparison through a separate scalar replay checks the selected result.

In list mode, compilation builds a 64-bit membership mask for each possible first symbol. Every template that starts with a star belongs to every mask because the gap may be empty. The search generates the initial state once per key and visits only templates selected by the first symbol. Each match reduces the length cap for the rest of that key. The next key starts with a fresh cap computed from the best file size. This preserves the ordering by size, key and length independently of template order.

If the best cost is B and the key has d decimal digits, a strict improvement has at most B − d − 2 digits for the length. One byte is needed for the space and one for the strict inequality. Key widths can only increase. Once the smallest admissible length fails that test, the search is complete. Equal costs favor the first key encountered. The proof covers the stated template and bounds only.

## A five-row join

A 124-word period covers five complete rows and four leftover words. Fixing the highest limb to one keeps the decimal file small. The prefix fixes the requested symbols starting at the second one. The second pass through state word 396 and the final wrap into state word 1 remain to be checked.

The nested method selects columns that admit many changes to two adjacent words. Each change must cancel its effect on the following first-pass state in the rows already fixed. A four-row join closes the first four repetitions. Two searches then walk the fifth row from opposite ends. Equal states meet at the middle, and the algorithm keeps a matching pair with high multiplicity.

After replaying that key, the search enumerates changes that cancel in all five rows. It evaluates word 396 in 128 independent lanes and replays each survivor through the ordinary decoder. The outer enumeration is partitioned into 4,096 contiguous ranges. Each part uses the same deterministic preparation for its group of streams. The finite frontiers and selection of just one join make this method heuristic.

## A partial fifth row

The `partial` variant in `nested.c` uses a 127-word period. The fourth repetition ends at 508 and the fifth stops at 624, in column 116. The corresponding output offset is 396 − 3 × 127 = 15. For a playfield of length L, free columns start at 15 + 2L. This puts the span used to close four full rows beyond the part of the key needed to reach the final state of the fifth.

The search chooses the state at 508 independently and lifts four consecutive key words to reach the four row endpoints. It then builds the partial row forward from 508 and backward from the target at 624. A match in the middle preserves each complete row. In the last search, a change starting before column 116 must cancel in five rows, while one starting after 116 must cancel in only four. A change at column 116 has no following column in the short row, so the search excludes it. The final enumeration uses at most 35 bits of choices split into 128 parts. An ordinary decode verifies the resulting key.

With `partial128` the fourth row ends at 512, the output offset is 12 and the fifth row ends in column 112. For a 44-cell source this leaves 12 columns before the fifth-row endpoint for the join, against 13 at period 127. In exchange, the number of columns appearing in only four rows rises from 11 to 16. More corrections can survive the last step. As with `partial`, the search checks every candidate against the ordinary decoder.
