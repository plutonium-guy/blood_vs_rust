//! Rust port of c/bench.c (safe code only). Usage: bench <workload> <naive|opt> <input> <reps>
mod extra;
use std::time::Instant;

struct Input {
    data: Vec<u8>,
    n: usize,
}

const FNV_SEED: u64 = 0xcbf29ce484222325;
const FNV_PRIME: u64 = 0x100000001b3;

fn mix(h: u64, x: u64) -> u64 {
    let h = (h ^ x).wrapping_mul(FNV_PRIME);
    h ^ (h >> 32)
}
fn fnv(s: &[u8]) -> u64 {
    s.iter().fold(FNV_SEED, |h, &c| (h ^ c as u64).wrapping_mul(FNV_PRIME))
}
fn is_space(c: u8) -> bool {
    c == b' ' || c == b'\n'
}

// ---- matmul ----
fn elem_a(i: usize, j: usize) -> f64 {
    ((i * 31 + j * 17) % 97) as f64 / 97.0
}
fn elem_b(i: usize, j: usize) -> f64 {
    ((i * 13 + j * 29) % 89) as f64 / 89.0
}

fn matmul_naive(input: &Input) -> u64 {
    let n = input.n;
    let mut a = vec![vec![0.0f64; n]; n];
    let mut b = vec![vec![0.0f64; n]; n];
    let mut c = vec![vec![0.0f64; n]; n];
    for i in 0..n {
        for j in 0..n {
            a[i][j] = elem_a(i, j);
            b[i][j] = elem_b(i, j);
        }
    }
    for i in 0..n {
        for j in 0..n {
            let mut s = 0.0;
            for k in 0..n {
                s += a[i][k] * b[k][j];
            }
            c[i][j] = s;
        }
    }
    c.iter().flatten().fold(0, |h, x| mix(h, x.to_bits()))
}

fn matmul_opt(input: &Input) -> u64 {
    const BK: usize = 64;
    const BJ: usize = 256;
    let n = input.n;
    let mut a = vec![0.0f64; n * n];
    let mut b = vec![0.0f64; n * n];
    let mut c = vec![0.0f64; n * n];
    for i in 0..n {
        for j in 0..n {
            a[i * n + j] = elem_a(i, j);
            b[i * n + j] = elem_b(i, j);
        }
    }
    for kk in (0..n).step_by(BK) {
        let ke = (kk + BK).min(n);
        for jj in (0..n).step_by(BJ) {
            let w = (jj + BJ).min(n) - jj;
            for i in 0..n {
                let cr = &mut c[i * n + jj..][..w];
                for k in kk..ke {
                    let f = a[i * n + k];
                    let br = &b[k * n + jj..][..w];
                    for j in 0..w {
                        cr[j] += f * br[j];
                    }
                }
            }
        }
    }
    c.iter().fold(0, |h, x| mix(h, x.to_bits()))
}

// ---- wordcount ----
fn wordcount_naive(input: &Input) -> u64 {
    let mut ws: Vec<Vec<u8>> = Vec::new();
    for w in input.data.split(|&c| is_space(c)) {
        if !w.is_empty() {
            ws.push(w.to_vec());
        }
    }
    ws.sort();
    let (mut sum, mut uniq, mut a) = (0u64, 0u64, 0);
    while a < ws.len() {
        let mut b = a + 1;
        while b < ws.len() && ws[a] == ws[b] {
            b += 1;
        }
        sum = sum.wrapping_add(mix(fnv(&ws[a]), (b - a) as u64));
        uniq += 1;
        a = b;
    }
    sum ^ uniq
}

#[derive(Clone, Copy, Default)]
struct Slot {
    hash: u64,
    off: usize,
    len: usize,
    count: u64,
}

fn wordcount_opt(input: &Input) -> u64 {
    const SLOTS: usize = 1 << 17;
    let t = &input.data[..];
    let mut tab = vec![Slot::default(); SLOTS];
    let (mut i, mut uniq) = (0, 0u64);
    while i < t.len() {
        if is_space(t[i]) {
            i += 1;
            continue;
        }
        let s = i;
        let mut h = FNV_SEED;
        while i < t.len() && !is_space(t[i]) {
            h = (h ^ t[i] as u64).wrapping_mul(FNV_PRIME);
            i += 1;
        }
        let w = i - s;
        let mut at = (h ^ (h >> 32)) as usize & (SLOTS - 1);
        loop {
            let e = &mut tab[at];
            if e.count == 0 {
                uniq += 1;
                assert!(uniq <= SLOTS as u64 / 4 * 3, "table full");
                *e = Slot { hash: h, off: s, len: w, count: 1 };
                break;
            }
            if e.hash == h && e.len == w && t[e.off..e.off + w] == t[s..s + w] {
                e.count += 1;
                break;
            }
            at = (at + 1) & (SLOTS - 1);
        }
    }
    let mut sum = 0u64;
    for e in &tab {
        if e.count != 0 {
            sum = sum.wrapping_add(mix(e.hash, e.count));
        }
    }
    sum ^ uniq
}

// ---- json ----
#[derive(Default)]
struct Stats {
    ints: u64,
    strs: u64,
    str_sum: u64,
    objs: u64,
    arrs: u64,
    lits: u64,
}
impl Stats {
    fn hash(&self) -> u64 {
        [self.ints, self.strs, self.str_sum, self.objs, self.arrs, self.lits]
            .iter()
            .fold(0, |h, &x| mix(h, x))
    }
}
enum Tok {
    Obj,
    Arr,
    Str(String),
    Num(String),
    Lit(#[allow(dead_code)] String),
}

fn json_naive(input: &Input) -> u64 {
    let t = &input.data[..];
    let own = |s: usize, e: usize| String::from_utf8(t[s..e].to_vec()).expect("input is UTF-8");
    let mut ts = Vec::new();
    let mut i = 0;
    while i < t.len() {
        let s = i;
        match t[i] {
            b'"' => {
                i += 1;
                while t[i] != b'"' {
                    i += if t[i] == b'\\' { 2 } else { 1 };
                }
                ts.push(Tok::Str(own(s + 1, i)));
                i += 1;
            }
            b'-' | b'0'..=b'9' => {
                i += 1;
                while i < t.len() && t[i].is_ascii_digit() {
                    i += 1;
                }
                ts.push(Tok::Num(own(s, i)));
            }
            b'a'..=b'z' => {
                while i < t.len() && t[i].is_ascii_lowercase() {
                    i += 1;
                }
                ts.push(Tok::Lit(own(s, i)));
            }
            c => {
                i += 1;
                match c {
                    b'{' => ts.push(Tok::Obj),
                    b'[' => ts.push(Tok::Arr),
                    _ => {}
                }
            }
        }
    }
    let mut st = Stats::default();
    for tok in &ts {
        match tok {
            Tok::Obj => st.objs += 1,
            Tok::Arr => st.arrs += 1,
            Tok::Lit(_) => st.lits += 1,
            Tok::Num(x) => {
                st.ints = st.ints.wrapping_add(x.parse::<i64>().expect("integer") as u64)
            }
            Tok::Str(x) => {
                st.strs += 1;
                st.str_sum += x.len() as u64 + x.as_bytes().first().map_or(0, |&b| b as u64);
            }
        }
    }
    st.hash()
}

fn json_opt(input: &Input) -> u64 {
    let t = &input.data[..];
    let mut st = Stats::default();
    let mut i = 0;
    while i < t.len() {
        let c = t[i];
        i += 1;
        match c {
            b'"' => {
                let s = i;
                while t[i] != b'"' {
                    i += if t[i] == b'\\' { 2 } else { 1 };
                }
                st.strs += 1;
                st.str_sum += (i - s) as u64 + if i > s { t[s] as u64 } else { 0 };
                i += 1;
            }
            b'-' | b'0'..=b'9' => {
                let mut v = if c == b'-' { 0 } else { (c - b'0') as u64 };
                while i < t.len() && t[i].is_ascii_digit() {
                    v = v * 10 + (t[i] - b'0') as u64;
                    i += 1;
                }
                st.ints = st.ints.wrapping_add(if c == b'-' { v.wrapping_neg() } else { v });
            }
            b'a'..=b'z' => {
                while i < t.len() && t[i].is_ascii_lowercase() {
                    i += 1;
                }
                st.lits += 1;
            }
            b'{' => st.objs += 1,
            b'[' => st.arrs += 1,
            _ => {}
        }
    }
    st.hash()
}

// ---- nbody ----
const STEPS: usize = 4;
const DT: f64 = 0.01;
const EPS: f64 = 0.01;

#[derive(Clone, Copy, Default)]
struct Vec3 {
    x: f64,
    y: f64,
    z: f64,
}
struct Body {
    p: Vec3,
    v: Vec3,
    m: f64,
}
fn init(i: usize, k: usize) -> f64 {
    ((i * k) % 1009) as f64 / 1009.0
}

fn nbody_naive(input: &Input) -> u64 {
    let n = input.n;
    let mut b: Vec<Body> = (0..n)
        .map(|i| Body {
            p: Vec3 { x: init(i, 7), y: init(i, 11), z: init(i, 13) },
            v: Vec3::default(),
            m: init(i, 17) + 0.5,
        })
        .collect();
    let mut acc = vec![Vec3::default(); n];
    for _ in 0..STEPS {
        for i in 0..n {
            let mut a = Vec3::default();
            for j in 0..n {
                let dx = b[j].p.x - b[i].p.x;
                let dy = b[j].p.y - b[i].p.y;
                let dz = b[j].p.z - b[i].p.z;
                let d2 = dx * dx + dy * dy + dz * dz + EPS;
                let f = b[j].m / (d2 * d2.sqrt());
                a.x += dx * f;
                a.y += dy * f;
                a.z += dz * f;
            }
            acc[i] = a;
        }
        for i in 0..n {
            let q = &mut b[i];
            q.v.x += acc[i].x * DT;
            q.v.y += acc[i].y * DT;
            q.v.z += acc[i].z * DT;
            q.p.x += q.v.x * DT;
            q.p.y += q.v.y * DT;
            q.p.z += q.v.z * DT;
        }
    }
    b.iter().fold(0, |h, q| mix(mix(mix(h, q.p.x.to_bits()), q.p.y.to_bits()), q.p.z.to_bits()))
}

#[allow(clippy::too_many_arguments)]
fn pull(p: [f64; 3], m: f64, x: &[f64], y: &[f64], z: &[f64], ax: &mut [f64], ay: &mut [f64], az: &mut [f64]) {
    let n = x.len();
    let (y, z) = (&y[..n], &z[..n]);
    let (ax, ay, az) = (&mut ax[..n], &mut ay[..n], &mut az[..n]);
    for j in 0..n {
        let dx = p[0] - x[j];
        let dy = p[1] - y[j];
        let dz = p[2] - z[j];
        let d2 = dx * dx + dy * dy + dz * dz + EPS;
        let f = m / (d2 * d2.sqrt());
        ax[j] += dx * f;
        ay[j] += dy * f;
        az[j] += dz * f;
    }
}
fn step(p: &mut [f64], v: &mut [f64], a: &[f64]) {
    let n = p.len();
    let (v, a) = (&mut v[..n], &a[..n]);
    for i in 0..n {
        v[i] += a[i] * DT;
        p[i] += v[i] * DT;
    }
}
fn nbody_opt(input: &Input) -> u64 {
    let n = input.n;
    // Each buffer starts at its own offset: with equal page offsets, some heap layouts make
    // a whole process run 3.6x slower (see README).
    const PAD: usize = 17;
    let buf = |k: usize| vec![0.0; n + k * PAD];
    let (mut xb, mut yb, mut zb) = (buf(1), buf(2), buf(3));
    let (mut axb, mut ayb, mut azb) = (buf(4), buf(5), buf(6));
    let (x, y, z) = (&mut xb[PAD..], &mut yb[2 * PAD..], &mut zb[3 * PAD..]);
    let (ax, ay, az) = (&mut axb[4 * PAD..], &mut ayb[5 * PAD..], &mut azb[6 * PAD..]);
    for i in 0..n {
        x[i] = init(i, 7);
        y[i] = init(i, 11);
        z[i] = init(i, 13);
    }
    let m: Vec<f64> = (0..n).map(|i| init(i, 17) + 0.5).collect();
    let (mut vx, mut vy, mut vz) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    for _ in 0..STEPS {
        ax.fill(0.0);
        ay.fill(0.0);
        az.fill(0.0);
        for i in 0..n {
            pull([x[i], y[i], z[i]], m[i], x, y, z, ax, ay, az);
        }
        step(x, &mut vx, ax);
        step(y, &mut vy, ay);
        step(z, &mut vz, az);
    }
    (0..n).fold(0, |h, i| mix(mix(mix(h, x[i].to_bits()), y[i].to_bits()), z[i].to_bits()))
}

// ---- driver ----
fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 5 {
        eprintln!("usage: bench <workload> <naive|opt> <input> <reps>");
        std::process::exit(2);
    }
    let opt = args[2] == "opt";
    let (kernel, file): (fn(&Input) -> u64, bool) = match (args[1].as_str(), opt) {
        ("matmul", false) => (matmul_naive, false),
        ("matmul", true) => (matmul_opt, false),
        ("wordcount", false) => (wordcount_naive, true),
        ("wordcount", true) => (wordcount_opt, true),
        ("json", false) => (json_naive, true),
        ("json", true) => (json_opt, true),
        ("nbody", false) => (nbody_naive, false),
        ("nbody", true) => (nbody_opt, false),
        ("nqueen", false) => (extra::nqueen_naive, false),
        ("nqueen", true) => (extra::nqueen_opt, false),
        ("bintree", false) => (extra::bintree_naive, false),
        ("bintree", true) => (extra::bintree_opt, false),
        ("kmer", false) => (extra::kmer_naive, false),
        ("kmer", true) => (extra::kmer_opt, false),
        ("sieve", false) => (extra::sieve_naive, false),
        ("sieve", true) => (extra::sieve_opt, false),
        ("sort", false) => (extra::sort_naive, false),
        ("sort", true) => (extra::sort_opt, false),
        ("lcs", false) => (extra::lcs_naive, false),
        ("lcs", true) => (extra::lcs_opt, false),
        ("bfs", false) => (extra::bfs_naive, false),
        ("bfs", true) => (extra::bfs_opt, false),
        _ => {
            eprintln!("unknown workload");
            std::process::exit(2);
        }
    };
    let input = if file {
        Input { data: std::fs::read(&args[3]).expect("read input"), n: 0 }
    } else {
        Input { data: Vec::new(), n: args[3].parse().expect("size") }
    };
    let reps: usize = args[4].parse().expect("reps");
    let out = kernel(&input); // warm-up
    for _ in 0..reps {
        let t0 = Instant::now();
        let o = kernel(&input);
        println!("ns={}", t0.elapsed().as_nanos());
        assert_eq!(o, out, "unstable output");
    }
    println!("out={out:016x}");
}
