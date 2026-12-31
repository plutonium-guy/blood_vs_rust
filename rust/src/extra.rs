//! Second set of kernels (safe code only). Input is a size n.
use crate::{mix, Input};
use std::collections::HashMap;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u32 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 33) as u32
    }
}
const NIL: u32 = u32::MAX;

// ---- nqueen ----
fn queens(cols: &mut [u64], row: usize, n: usize) -> u64 {
    if row == n {
        return 1;
    }
    let mut found = 0;
    for c in 0..n as u64 {
        let ok = (0..row).all(|r| {
            let d = cols[r].abs_diff(c);
            d != 0 && d != (row - r) as u64
        });
        if ok {
            cols[row] = c;
            found += queens(cols, row + 1, n);
        }
    }
    found
}
pub fn nqueen_naive(input: &Input) -> u64 {
    queens(&mut vec![0; input.n], 0, input.n)
}
fn queen_bits(full: u32, cols: u32, l: u32, r: u32) -> u64 {
    if cols == full {
        return 1;
    }
    let mut found = 0;
    let mut open = full & !(cols | l | r);
    while open != 0 {
        let b = open & open.wrapping_neg();
        open ^= b;
        found += queen_bits(full, cols | b, (l | b) << 1, (r | b) >> 1);
    }
    found
}
pub fn nqueen_opt(input: &Input) -> u64 {
    queen_bits((1 << input.n) - 1, 0, 0, 0)
}

// ---- bintree ----
const TREES: u64 = 4;
struct Node {
    l: Option<Box<Node>>,
    r: Option<Box<Node>>,
    v: u64,
}
fn grow(depth: usize, v: u64) -> Box<Node> {
    let kid = |v| (depth > 0).then(|| grow(depth - 1, v));
    Box::new(Node { l: kid(2 * v), r: kid(2 * v + 1), v })
}
fn check(t: &Node) -> u64 {
    mix(t.l.as_ref().map_or(0, |x| check(x)), t.v).wrapping_add(t.r.as_ref().map_or(0, |x| check(x)))
}
pub fn bintree_naive(input: &Input) -> u64 {
    (1..=TREES).fold(0, |h, i| mix(h, check(&grow(input.n, i))))
}
#[derive(Clone, Copy)]
struct Cell {
    v: u64,
    l: u32,
    r: u32,
}
fn grow_at(a: &mut Vec<Cell>, depth: usize, v: u64) -> u32 {
    let at = a.len();
    a.push(Cell { v, l: NIL, r: NIL });
    if depth > 0 {
        a[at].l = grow_at(a, depth - 1, 2 * v);
        a[at].r = grow_at(a, depth - 1, 2 * v + 1);
    }
    at as u32
}
fn check_at(a: &[Cell], at: u32) -> u64 {
    let c = a[at as usize];
    let l = if c.l != NIL { check_at(a, c.l) } else { 0 };
    let r = if c.r != NIL { check_at(a, c.r) } else { 0 };
    mix(l, c.v).wrapping_add(r)
}
pub fn bintree_opt(input: &Input) -> u64 {
    let mut a = Vec::with_capacity(2 << input.n);
    let mut h = 0;
    for i in 1..=TREES {
        a.clear();
        let root = grow_at(&mut a, input.n, i);
        h = mix(h, check_at(&a, root));
    }
    h
}

// ---- kmer ----
const K: usize = 8;
fn bases(n: usize) -> Vec<u8> {
    let mut rng = Rng(7);
    (0..n).map(|_| b"ACGT"[(rng.next() & 3) as usize]).collect()
}
pub fn kmer_naive(input: &Input) -> u64 {
    let s = String::from_utf8(bases(input.n)).expect("ASCII");
    let mut tab: HashMap<String, u64> = HashMap::new();
    for i in 0..(input.n + 1).saturating_sub(K) {
        *tab.entry(s[i..i + K].to_string()).or_insert(0) += 1;
    }
    let mut sum = 0u64;
    for (key, &count) in &tab {
        let code = key.bytes().fold(0, |c, x| {
            c * 4 + match x {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                _ => 3,
            }
        });
        sum = sum.wrapping_add(mix(code, count));
    }
    sum
}
pub fn kmer_opt(input: &Input) -> u64 {
    let s = bases(input.n);
    let mut tab = vec![0u32; 1 << (2 * K)];
    let mut c = 0usize;
    for (i, &x) in s.iter().enumerate() {
        c = (c * 4 + ((x >> 1 ^ x >> 2) & 3) as usize) & 0xffff; // A C G T -> 0 1 2 3
        if i + 1 >= K {
            tab[c] += 1;
        }
    }
    let mut sum = 0u64;
    for (k, &count) in tab.iter().enumerate() {
        if count != 0 {
            sum = sum.wrapping_add(mix(k as u64, count as u64));
        }
    }
    sum
}

// ---- sieve ----
pub fn sieve_naive(input: &Input) -> u64 {
    let n = input.n;
    let mut comp = vec![0u8; n + 1];
    let (mut count, mut sum) = (0u64, 0u64);
    for i in 2..=n {
        if comp[i] != 0 {
            continue;
        }
        count += 1;
        sum += i as u64;
        let mut j = i * i;
        while j <= n {
            comp[j] = 1;
            j += i;
        }
    }
    mix(count, sum)
}
/// Odd numbers only, one cache-sized segment at a time. Byte k of a segment is 2*(lo+k)+1.
pub fn sieve_opt(input: &Input) -> u64 {
    const SEG: usize = 65536;
    let n = input.n;
    let half = n.div_ceil(2);
    let mut r = 1;
    while r * r <= n {
        r += 1;
    }
    let mut small = vec![0u8; r + 1];
    let mut seg = vec![0u8; SEG];
    let (mut ps, mut at) = (Vec::new(), Vec::new());
    for i in (3..=r).step_by(2) {
        if small[i] != 0 {
            continue;
        }
        ps.push(i);
        at.push(i * i / 2);
        let mut j = i * i;
        while j <= r {
            small[j] = 1;
            j += i;
        }
    }
    let (mut count, mut sum) = (1u64, 2u64);
    let mut lo = 0;
    while lo < half {
        let w = SEG.min(half - lo);
        seg.fill(0);
        if lo == 0 {
            seg[0] = 1; // 1 is not prime
        }
        let live = &mut seg[..w];
        for p in 0..ps.len() {
            let (mut j, step) = (at[p], ps[p]);
            while j < w {
                live[j] = 1;
                j += step;
            }
            at[p] = j - w;
        }
        for (k, &x) in live.iter().enumerate() {
            if x == 0 {
                count += 1;
                sum += (2 * (lo + k) + 1) as u64;
            }
        }
        lo += SEG;
    }
    mix(count, sum)
}

// ---- sort ----
fn keys(n: usize) -> Vec<u32> {
    let mut rng = Rng(3);
    (0..n).map(|_| rng.next()).collect()
}
fn hash_all(v: &[u32]) -> u64 {
    v.iter().fold(0, |h, &x| mix(h, x as u64))
}
fn merge_sort(v: &[u32]) -> Vec<u32> {
    if v.len() < 2 {
        return v.to_vec();
    }
    let (a, b) = v.split_at(v.len() / 2);
    let (a, b) = (merge_sort(a), merge_sort(b));
    let mut out = Vec::with_capacity(v.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if b[j] < a[i] {
            out.push(b[j]);
            j += 1;
        } else {
            out.push(a[i]);
            i += 1;
        }
    }
    while i < a.len() {
        out.push(a[i]);
        i += 1;
    }
    while j < b.len() {
        out.push(b[j]);
        j += 1;
    }
    out
}
pub fn sort_naive(input: &Input) -> u64 {
    hash_all(&merge_sort(&keys(input.n)))
}
fn radix_pass(a: &[u32], b: &mut [u32], shift: u32) {
    let mut at = [0usize; 256];
    for &x in a {
        at[(x >> shift & 255) as usize] += 1;
    }
    let mut sum = 0;
    for d in &mut at {
        let c = *d;
        *d = sum;
        sum += c;
    }
    for &x in a {
        let d = &mut at[(x >> shift & 255) as usize];
        b[*d] = x;
        *d += 1;
    }
}
pub fn sort_opt(input: &Input) -> u64 {
    let mut a = keys(input.n);
    let mut b = vec![0u32; input.n];
    for s in [0, 16] {
        radix_pass(&a, &mut b, s);
        radix_pass(&b, &mut a, s + 8);
    }
    hash_all(&a)
}

// ---- lcs ----
fn dna(n: usize, seed: u64) -> Vec<u8> {
    let mut rng = Rng(seed);
    (0..n).map(|_| (rng.next() & 3) as u8).collect()
}
pub fn lcs_naive(input: &Input) -> u64 {
    let n = input.n;
    let (a, b) = (dna(n, 1), dna(n, 2));
    let mut t = vec![vec![0u32; n + 1]; n + 1];
    for i in 1..=n {
        for j in 1..=n {
            t[i][j] = if a[i - 1] == b[j - 1] {
                t[i - 1][j - 1] + 1
            } else {
                t[i - 1][j].max(t[i][j - 1])
            };
        }
    }
    t[n][n] as u64
}
/// One row.
pub fn lcs_opt(input: &Input) -> u64 {
    let n = input.n;
    let (a, b) = (dna(n, 1), dna(n, 2));
    let mut row = vec![0u32; n];
    let b = &b[..n];
    for &c in &a {
        let (mut diag, mut left) = (0, 0);
        let row = &mut row[..n];
        for j in 0..n {
            let up = row[j];
            let best = if up > left { up } else { left };
            left = if c == b[j] { diag + 1 } else { best };
            diag = up;
            row[j] = left;
        }
    }
    row[n - 1] as u64
}

// ---- bfs ----
const DEG: usize = 8;
pub fn bfs_naive(input: &Input) -> u64 {
    let n = input.n;
    let mut adj: Vec<Vec<u32>> = vec![Vec::new(); n];
    let mut rng = Rng(5);
    for _ in 0..n * DEG {
        let u = rng.next() as usize % n;
        let v = rng.next() as usize % n;
        adj[u].push(v as u32);
    }
    let mut dist = vec![NIL; n];
    let mut q = vec![0u32];
    dist[0] = 0;
    let mut head = 0;
    while head < q.len() {
        let u = q[head] as usize;
        head += 1;
        for &v in &adj[u] {
            if dist[v as usize] == NIL {
                dist[v as usize] = dist[u] + 1;
                q.push(v);
            }
        }
    }
    hash_all(&dist)
}
/// Edges packed into one array, grouped by source.
pub fn bfs_opt(input: &Input) -> u64 {
    let n = input.n;
    let m = n * DEG;
    let (mut us, mut vs, mut to) = (vec![0u32; m], vec![0u32; m], vec![0u32; m]);
    let (mut off, mut dist, mut q) = (vec![0u32; n + 2], vec![NIL; n], vec![0u32; n]);
    let mut rng = Rng(5);
    for e in 0..m {
        us[e] = (rng.next() as usize % n) as u32;
        vs[e] = (rng.next() as usize % n) as u32;
        off[us[e] as usize + 2] += 1;
    }
    for i in 2..n + 2 {
        off[i] += off[i - 1];
    }
    for e in 0..m {
        let at = &mut off[us[e] as usize + 1];
        to[*at as usize] = vs[e];
        *at += 1;
    }
    dist[0] = 0;
    let (mut head, mut tail) = (0, 1);
    while head < tail {
        let u = q[head] as usize;
        head += 1;
        let d = dist[u] + 1;
        for i in off[u]..off[u + 1] {
            let v = to[i as usize];
            if dist[v as usize] == NIL {
                dist[v as usize] = d;
                q[tail] = v;
                tail += 1;
            }
        }
    }
    hash_all(&dist)
}
