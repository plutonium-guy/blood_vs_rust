# Implementation plan

Languages: C, C++, Rust, Blood. Every program is `<bin> <workload> <naive|opt> <input> <reps>`.
It loads input untimed, runs one untimed warm-up, times `reps` runs with a
monotonic clock, and prints `ns=<n>` per run plus one `out=<checksum>` line.

1. `gen_inputs.py`: seeded inputs (words.txt, data.json).
2. `c/bench.c`: 8 kernels; this is the reference for the algorithms.
3. `cpp/bench.cpp`, `rust/src/main.rs`, `blood/`: same algorithms, idiomatic containers in naive,
   the same hand-written data structures in opt.
4. `build.sh`: every binary targets apple-m1 (Blood's default) at -O3; Rust built twice
   (overflow checks on/off).
5. `run.py`: parity gate first (all `out=` equal per workload), then interleaved
   processes in shuffled order; medians, spread, JSON, table, chart.
6. README with measured results and limits.
