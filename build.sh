#!/bin/sh
# Builds six binaries into bin/. Every compiler targets apple-m1, Blood's default CPU.
set -eu
cd "$(dirname "$0")"
PATH="$HOME/.blood/bin:$PATH"
CPU=apple-m1
mkdir -p bin
# -ffp-contract=off: Rust and Blood never fuse a*b+c, so C and C++ must not either.
clang -std=c17 -O3 -mcpu=$CPU -ffp-contract=off -Wall -Wextra c/bench.c -o bin/c
clang++ -std=c++20 -O3 -mcpu=$CPU -ffp-contract=off -Wall -Wextra cpp/bench.cpp -o bin/cpp
export RUSTFLAGS="-C target-cpu=$CPU"
(cd rust && cargo build -q --release && cargo build -q --profile checked)
cp rust/target/release/bench bin/rust
cp rust/target/checked/bench bin/rust-checked
(cd blood && BLOOD_CPU=$CPU blood build --opt 3 -o ../bin/blood)
# blood-wrap: same source with overflow checks off in every function, like plain Rust, C and C++.
mkdir -p bin/wrap-src
cp blood/package.blood bin/wrap-src/
for f in main extra; do
    sed -E 's/^(pub )?fn /@overflow(wrap) &/' blood/$f.blood > bin/wrap-src/$f.blood
done
(cd bin/wrap-src && BLOOD_CPU=$CPU blood build --opt 3 -o ../blood-wrap)
