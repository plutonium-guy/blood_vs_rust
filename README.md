# Does the language matter once the code is optimized?

Eleven kernels in C, C++, Rust and Blood, each in a naive and an optimized version.
All code was written by one AI agent.

![Median run times](results/chart.svg)

## Answer

**Mostly no, provided the builds use the same safety settings.**

- **Optimized, overflow checks off:** the slowest language is within 10% of the fastest on 6 of 11
  kernels. The others: k-mer 1.16x, BFS 1.19x, binary trees 1.31x, JSON 1.52x, LCS 1.53x.
- **Optimized, overflow checks on (Rust vs. Blood):** within 11% on all 11.
- **Optimizing usually gave 1.3x to 21x** (C++ LCS is the exception, see below). A 20x speedup needs no
  language change: Blood naive to Blood optimized word count is 21x.

**Do not read much into a gap under about 1.5x on one kernel.** Optimized C++ LCS took 9.4 ms in one
build and 14.3 ms in the next, after an edit to a different function. The machine code of the LCS loop was
identical; only its position in the binary changed. That alone produces the 1.53x LCS gap. The k-mer, BFS
and binary tree gaps are smaller than that and were not investigated.

Where the claim fails:

- **Default settings matter.** Blood traps on integer overflow by default; C, C++ and release Rust do
  not. In optimized LCS that costs 2.3x (21.6 vs. 9.4 ms). Checks cost Rust about the same (23.0 vs. 9.5), and
  Blood without them matches C (9.4), so it is the check, not the language.
- **JSON depends on one generated instruction.** Clang compiled the C and C++ escape check to a
  conditional select, which makes each byte wait for the previous one. Forcing a branch in C
  (`tuned`) takes it from 36.4 to 23.9 ms, level with Rust. The same C source stayed slow with LLVM 22 and
  23. "Already optimized" has to include checking the machine code.
- **Naive code differs up to 2.6x**, for different reasons:
  - *JSON and k-mer:* the same source-level step does different work. Blood and C++ store short strings
    inside the string object (up to 23 and 22 bytes), and every string here is that short. C and Rust
    allocate each one on the heap.
  - *Word count:* Blood took about 2x as long as C to build and sort the word list. The likely cause is its
    standard sort, but this was not profiled.
  - *LCS:* no library calls or allocation in the loop, yet Rust and Blood take over 2x as long as C. Removing
    bounds checks in Rust recovered about 6 of the 17 ms; the rest is unexplained.

## Kernels

| Kernel | Origin | Naive | Optimized |
|---|---|---|---|
| matmul | plb2 | triple loop | cache-blocked |
| nqueen | plb2 | checks every earlier row | bitmasks |
| nbody | Benchmarks Game | array of structs | struct of arrays |
| bintree | Benchmarks Game | one allocation per node | index arena |
| kmer | Benchmarks Game (k-nucleotide) | hash map with string keys | packed 2-bit codes, flat table |
| json | own | builds a list of string tokens | single-pass scan |
| wordcount | own | sorts all words | hash map, zero-copy |
| sieve | classic | full byte array | odd-only, segmented |
| sort | classic | allocating merge sort | radix sort |
| lcs | classic | full table | one row |
| bfs | classic | list per node | packed edge array |

Kernels taken from a suite are adaptations, not its reference programs, so results are not comparable
with that suite's published numbers. C has no standard hash map, so naive C k-mer uses a hand-written one.

Median ms (interquartile range as % of median).

| workload | version | c | cpp | rust | blood-wrap | rust-checked | blood | gap, checks off | gap, checks on |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| matmul | naive | 133.1 (3.9%) | 126.7 (1.4%) | 132.0 (1.6%) | 131.0 (0.8%) | 131.5 (1.6%) | 131.1 (1.2%) | 1.05x | 1.00x |
| matmul | opt | 24.6 (0.4%) | 24.4 (1.3%) | 24.3 (0.7%) | 24.5 (0.8%) | 24.5 (1.0%) | 24.5 (1.1%) | 1.01x | 1.00x |
| wordcount | naive | 290.6 (3.8%) | 234.0 (0.4%) | 321.5 (5.2%) | 612.6 (2.6%) | 313.8 (0.6%) | 616.1 (1.3%) | 2.62x | 1.96x |
| wordcount | opt | 30.6 (0.4%) | 30.5 (3.4%) | 31.3 (3.0%) | 29.1 (4.1%) | 31.9 (0.8%) | 29.7 (1.6%) | 1.07x | 1.08x |
| json | naive | 100.1 (0.7%) | 75.1 (3.0%) | 112.7 (5.2%) | 49.8 (1.0%) | 116.3 (1.8%) | 49.8 (1.7%) | 2.26x | 2.33x |
| json | opt | 36.4 (1.0%) | 36.4 (0.3%) | 23.9 (0.8%) | 25.0 (1.2%) | 25.3 (1.5%) | 26.8 (0.9%) | 1.52x | 1.06x |
| nbody | naive | 22.1 (0.9%) | 22.3 (1.8%) | 21.5 (0.9%) | 21.6 (0.9%) | 21.5 (1.9%) | 21.5 (2.8%) | 1.03x | 1.00x |
| nbody | opt | 14.9 (1.6%) | 14.8 (2.4%) | 15.0 (3.9%) | 14.7 (1.4%) | 14.8 (1.9%) | 14.7 (1.3%) | 1.03x | 1.00x |
| nqueen | naive | 81.8 (0.5%) | 83.2 (1.0%) | 68.5 (0.9%) | 68.6 (0.7%) | 69.9 (1.1%) | 68.3 (0.7%) | 1.21x | 1.02x |
| nqueen | opt | 4.8 (2.6%) | 4.5 (1.2%) | 4.4 (2.6%) | 4.4 (4.0%) | 4.5 (5.6%) | 4.5 (2.6%) | 1.09x | 1.01x |
| bintree | naive | 33.9 (0.6%) | 42.1 (0.9%) | 39.8 (0.5%) | 61.1 (4.4%) | 39.9 (1.1%) | 60.7 (2.1%) | 1.80x | 1.52x |
| bintree | opt | 5.8 (1.7%) | 7.3 (2.2%) | 7.6 (1.7%) | 7.7 (3.6%) | 7.7 (1.5%) | 7.8 (1.8%) | 1.31x | 1.01x |
| kmer | naive | 88.4 (1.1%) | 99.2 (1.3%) | 95.2 (3.3%) | 59.5 (11.3%) | 93.2 (4.9%) | 60.8 (3.7%) | 1.67x | 1.53x |
| kmer | opt | 4.8 (2.7%) | 4.8 (3.1%) | 5.0 (3.3%) | 5.6 (3.3%) | 5.1 (2.5%) | 5.6 (1.1%) | 1.16x | 1.10x |
| sieve | naive | 40.0 (1.1%) | 39.5 (2.7%) | 44.9 (1.4%) | 38.1 (3.4%) | 45.1 (2.6%) | 58.6 (2.0%) | 1.18x | 1.30x |
| sieve | opt | 14.4 (1.0%) | 14.4 (0.8%) | 14.5 (1.9%) | 14.5 (1.1%) | 19.3 (1.8%) | 17.4 (0.4%) | 1.01x | 1.11x |
| sort | naive | 67.0 (0.6%) | 81.9 (1.1%) | 92.8 (0.9%) | 89.1 (0.4%) | 92.1 (0.6%) | 88.9 (1.8%) | 1.38x | 1.04x |
| sort | opt | 5.8 (1.1%) | 5.8 (3.8%) | 6.2 (2.8%) | 5.9 (3.3%) | 6.6 (5.1%) | 6.1 (2.9%) | 1.07x | 1.09x |
| lcs | naive | 13.1 (3.8%) | 12.2 (3.0%) | 30.1 (1.8%) | 27.9 (2.0%) | 30.7 (0.8%) | 28.0 (1.0%) | 2.48x | 1.09x |
| lcs | opt | 9.4 (2.5%) | 14.3 (1.5%) | 9.5 (3.0%) | 9.4 (1.5%) | 23.0 (2.5%) | 21.6 (6.6%) | 1.53x | 1.07x |
| bfs | naive | 29.2 (1.0%) | 49.0 (5.0%) | 32.7 (8.3%) | 26.6 (6.4%) | 31.8 (3.4%) | 26.7 (3.3%) | 1.84x | 1.19x |
| bfs | opt | 10.3 (3.2%) | 10.1 (2.0%) | 10.9 (3.4%) | 12.0 (6.8%) | 11.4 (4.4%) | 11.7 (2.9%) | 1.19x | 1.03x |

C json `tuned`: 23.9 ms.

Speedup from optimizing, within each language (naive / opt):

| workload | c | cpp | rust | blood-wrap | rust-checked | blood |
|---|---:|---:|---:|---:|---:|---:|
| matmul | 5.4x | 5.2x | 5.4x | 5.4x | 5.4x | 5.4x |
| wordcount | 9.5x | 7.7x | 10.3x | 21.0x | 9.8x | 20.8x |
| json | 2.8x | 2.1x | 4.7x | 2.0x | 4.6x | 1.9x |
| nbody | 1.5x | 1.5x | 1.4x | 1.5x | 1.5x | 1.5x |
| nqueen | 17.0x | 18.6x | 15.5x | 15.5x | 15.5x | 15.3x |
| bintree | 5.8x | 5.8x | 5.2x | 8.0x | 5.2x | 7.8x |
| kmer | 18.2x | 20.6x | 19.2x | 10.7x | 18.3x | 10.8x |
| sieve | 2.8x | 2.7x | 3.1x | 2.6x | 2.3x | 3.4x |
| sort | 11.6x | 14.2x | 15.0x | 15.1x | 13.9x | 14.6x |
| lcs | 1.4x | 0.9x | 3.2x | 3.0x | 1.3x | 1.3x |
| bfs | 2.8x | 4.9x | 3.0x | 2.2x | 2.8x | 2.3x |

`gap` is slowest / fastest median. Checks off: C, C++, Rust, `blood-wrap`. Checks on: `rust-checked`,
`blood`. Default builds are `rust` and `blood`.

## N-body: buffer offsets

An earlier version of optimized n-body ran 3.6x slower in 17 of 100 Rust processes (~53 instead of 14.7 ms),
depending on where the heap placed the buffers. Every language now starts each buffer at a different
offset, and none of 600 processes (100 per build) showed the slow mode. The exact CPU mechanism was not
identified.

## Run it

```sh
./gen_inputs.py            # seeded inputs
./build.sh                 # needs clang, cargo, and Blood in ~/.blood/bin
./run.py                   # about two minutes; stops if any output differs
./chart.py
```

`./run.py --workloads lcs bfs` times a subset and writes to `results/subset/`, leaving the full results alone.

## Method

- Same algorithm and data layout per version; one thread; every compiler targets `apple-m1` at -O3.
- C and C++ use `-ffp-contract=off`, since Rust and Blood never fuse `a*b+c`. Outputs are
  bit-identical across all languages and versions.
- Rust and Blood optimized code is safe code with bounds checks.
- One process at a time in shuffled order; one untimed warm-up per process; time excludes file reading.

## Limits

- Small CPU kernels on one Apple M2 Max with other apps open. Nothing here covers I/O,
  concurrency, large programs, compile time or memory use.
- Naive versions use each language's usual containers, so they compare standard libraries too.
- The optimized versions share one design, ported from C. That tests whether compilers reach the same
  speed, not whether an agent would find the same optimizations unaided in each language.
- The first Blood word count used `Vec<Vec<u8>>` and took ~1280 ms; it was changed to `Vec<str>`,
  the usual type for text.
- Blood is pre-alpha (0.0.28); results may change.
