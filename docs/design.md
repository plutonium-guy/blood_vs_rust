# Language vs. optimization benchmark: design

Approved 2026-12-31.

## Intent
Test the claim: once an AI agent has written optimized code, the choice between
C, C++, Rust and Blood matters little; most rewrite speedup comes from the redesign.
The result is reported whichever way it falls.

## Approaches considered
1. **Naive + optimized version of each kernel in each language (chosen).** Separates
   the gain from optimization from the gain from language.
2. Blood's own bench suite. Rejected: compares different programs, vendor-written.
3. One large application rewrite. Rejected: cannot separate language from redesign.

## Workloads
| Workload | Naive | Optimized |
|---|---|---|
| matmul | ijk loop | cache-blocked |
| wordcount | sort all words | hash map, zero-copy |
| json | builds a list of string tokens | byte scanner, no allocations |
| nbody | array of structs | struct of arrays |

## Fairness rules
- Same algorithm, data layout and input in every language; single thread.
- Same CPU target. Rust measured with overflow checks on and off, because Blood
  release builds keep them on.
- Outputs must match across all variants or no timing is recorded.
- Interleaved runs; median plus spread.

## Non-goals and limits
Not a test of production systems, compile time, or safety. One agent wrote all code.

## Extension (2026-12-31)
Seven kernels added for broader coverage: nqueen, bintree, kmer, sieve, sort, lcs, bfs. They add recursion,
heap allocation, standard hash maps, random memory access and data-dependent loops. `blood-wrap` (Blood
with overflow checks off) was added so Rust and Blood can both be compared in both modes.
