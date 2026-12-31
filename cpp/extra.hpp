// Second set of kernels. Included by bench.cpp, after its helpers. Input is a size n.
#include <limits>
#include <memory>
#include <unordered_map>

using u32 = uint32_t;
struct Rng {
    u64 s;
    u32 next() { s = s * 6364136223846793005ULL + 1442695040888963407ULL; return u32(s >> 33); }
};
constexpr u32 NIL = std::numeric_limits<u32>::max();

// ---- nqueen ----
static u64 queens(std::vector<u64> &cols, size_t row, size_t n) {
    if (row == n) return 1;
    u64 found = 0;
    for (size_t c = 0; c < n; c++) {
        bool ok = true;
        for (size_t r = 0; r < row && ok; r++) {
            u64 q = cols[r], d = q > c ? q - c : c - q;
            ok = d != 0 && d != row - r;
        }
        if (ok) { cols[row] = c; found += queens(cols, row + 1, n); }
    }
    return found;
}
static u64 nqueen_naive(const Input &in) { std::vector<u64> cols(in.n); return queens(cols, 0, in.n); }
static u64 queen_bits(u32 full, u32 cols, u32 l, u32 r) {
    if (cols == full) return 1;
    u64 found = 0;
    u32 open = full & ~(cols | l | r);
    while (open) {
        u32 b = open & (0u - open);
        open ^= b;
        found += queen_bits(full, cols | b, (l | b) << 1, (r | b) >> 1);
    }
    return found;
}
static u64 nqueen_opt(const Input &in) { return queen_bits((1u << in.n) - 1, 0, 0, 0); }

// ---- bintree ----
constexpr u64 TREES = 4;
struct Node { std::unique_ptr<Node> l, r; u64 v; };
static std::unique_ptr<Node> grow(size_t depth, u64 v) {
    auto t = std::make_unique<Node>();
    t->v = v;
    if (depth) { t->l = grow(depth - 1, 2 * v); t->r = grow(depth - 1, 2 * v + 1); }
    return t;
}
static u64 check(const Node &t) { return mix(t.l ? check(*t.l) : 0, t.v) + (t.r ? check(*t.r) : 0); }
static u64 bintree_naive(const Input &in) {
    u64 h = 0;
    for (u64 i = 1; i <= TREES; i++) h = mix(h, check(*grow(in.n, i)));
    return h;
}
struct Cell { u64 v; u32 l, r; };
static u32 grow_at(std::vector<Cell> &a, size_t depth, u64 v) {
    u32 at = u32(a.size());
    a.push_back({v, NIL, NIL});
    if (depth) {
        u32 l = grow_at(a, depth - 1, 2 * v); a[at].l = l;
        u32 r = grow_at(a, depth - 1, 2 * v + 1); a[at].r = r;
    }
    return at;
}
static u64 check_at(const std::vector<Cell> &a, u32 at) {
    Cell c = a[at];
    return mix(c.l != NIL ? check_at(a, c.l) : 0, c.v) + (c.r != NIL ? check_at(a, c.r) : 0);
}
static u64 bintree_opt(const Input &in) {
    std::vector<Cell> a;
    a.reserve(size_t(2) << in.n);
    u64 h = 0;
    for (u64 i = 1; i <= TREES; i++) { a.clear(); u32 root = grow_at(a, in.n, i); h = mix(h, check_at(a, root)); }
    return h;
}

// ---- kmer ----
constexpr size_t K = 8;
static std::string bases(size_t n) {
    std::string s(n, 0);
    Rng rng{7};
    for (char &c : s) c = "ACGT"[rng.next() & 3];
    return s;
}
static u64 kmer_naive(const Input &in) {
    std::string s = bases(in.n);
    std::unordered_map<std::string, u64> tab;
    for (size_t i = 0; i + K <= in.n; i++) tab[s.substr(i, K)]++;
    u64 sum = 0;
    for (auto &[key, count] : tab) {
        u64 c = 0;
        for (char x : key) c = c * 4 + (x == 'A' ? 0 : x == 'C' ? 1 : x == 'G' ? 2 : 3);
        sum += mix(c, count);
    }
    return sum;
}
static u64 kmer_opt(const Input &in) {
    std::string s = bases(in.n);
    std::vector<u32> tab(1 << 2 * K);
    u64 c = 0, sum = 0;
    for (size_t i = 0; i < in.n; i++) {
        c = (c * 4 + ((s[i] >> 1 ^ s[i] >> 2) & 3)) & 0xffff; // A C G T -> 0 1 2 3
        if (i + 1 >= K) tab[c]++;
    }
    for (u64 k = 0; k < tab.size(); k++) if (tab[k]) sum += mix(k, tab[k]);
    return sum;
}

// ---- sieve ----
static u64 sieve_naive(const Input &in) {
    size_t n = in.n;
    std::vector<uint8_t> comp(n + 1);
    u64 count = 0, sum = 0;
    for (size_t i = 2; i <= n; i++) {
        if (comp[i]) continue;
        count++; sum += i;
        for (size_t j = i * i; j <= n; j += i) comp[j] = 1;
    }
    return mix(count, sum);
}
// Odd numbers only, one cache-sized segment at a time. Byte k of a segment is 2*(lo+k)+1.
static u64 sieve_opt(const Input &in) {
    constexpr size_t SEG = 65536;
    size_t n = in.n, half = (n + 1) / 2, r = 1;
    while (r * r <= n) r++;
    std::vector<uint8_t> small(r + 1), seg(SEG);
    std::vector<size_t> ps, at;
    for (size_t i = 3; i <= r; i += 2) {
        if (small[i]) continue;
        ps.push_back(i); at.push_back(i * i / 2);
        for (size_t j = i * i; j <= r; j += i) small[j] = 1;
    }
    u64 count = 1, sum = 2;
    for (size_t lo = 0; lo < half; lo += SEG) {
        size_t w = std::min(half - lo, SEG);
        std::fill(seg.begin(), seg.end(), 0);
        if (lo == 0) seg[0] = 1; // 1 is not prime
        for (size_t p = 0; p < ps.size(); p++) {
            size_t j = at[p], step = ps[p];
            while (j < w) { seg[j] = 1; j += step; }
            at[p] = j - w;
        }
        for (size_t k = 0; k < w; k++) if (!seg[k]) { count++; sum += 2 * (lo + k) + 1; }
    }
    return mix(count, sum);
}

// ---- sort ----
using Keys = std::vector<u32>;
static Keys keys(size_t n) { Keys v(n); Rng rng{3}; for (u32 &x : v) x = rng.next(); return v; }
static u64 hash_all(const Keys &v) { u64 h = 0; for (u32 x : v) h = mix(h, x); return h; }
static Keys merge_sort(const u32 *v, size_t n) {
    if (n < 2) return Keys(v, v + n);
    size_t m = n / 2, i = 0, j = 0;
    Keys a = merge_sort(v, m), b = merge_sort(v + m, n - m), out;
    out.reserve(n);
    while (i < a.size() && j < b.size()) out.push_back(b[j] < a[i] ? b[j++] : a[i++]);
    while (i < a.size()) out.push_back(a[i++]);
    while (j < b.size()) out.push_back(b[j++]);
    return out;
}
static u64 sort_naive(const Input &in) { Keys v = keys(in.n); return hash_all(merge_sort(v.data(), v.size())); }
static void radix_pass(const u32 *__restrict a, u32 *__restrict b, size_t n, unsigned shift) {
    size_t at[256] = {}, sum = 0;
    for (size_t i = 0; i < n; i++) at[a[i] >> shift & 255]++;
    for (size_t &d : at) { size_t c = d; d = sum; sum += c; }
    for (size_t i = 0; i < n; i++) b[at[a[i] >> shift & 255]++] = a[i];
}
static u64 sort_opt(const Input &in) {
    Keys a = keys(in.n), b(in.n);
    for (unsigned s = 0; s < 32; s += 16) {
        radix_pass(a.data(), b.data(), in.n, s);
        radix_pass(b.data(), a.data(), in.n, s + 8);
    }
    return hash_all(a);
}

// ---- lcs ----
static std::vector<uint8_t> dna(size_t n, u64 seed) {
    std::vector<uint8_t> s(n);
    Rng rng{seed};
    for (auto &c : s) c = rng.next() & 3;
    return s;
}
static u64 lcs_naive(const Input &in) {
    size_t n = in.n;
    auto a = dna(n, 1), b = dna(n, 2);
    std::vector<Keys> t(n + 1, Keys(n + 1));
    for (size_t i = 1; i <= n; i++)
        for (size_t j = 1; j <= n; j++)
            t[i][j] = a[i - 1] == b[j - 1] ? t[i - 1][j - 1] + 1 : std::max(t[i - 1][j], t[i][j - 1]);
    return t[n][n];
}
static u64 lcs_opt(const Input &in) { // one row
    size_t n = in.n;
    auto a = dna(n, 1), b = dna(n, 2);
    Keys row(n);
    for (size_t i = 0; i < n; i++) {
        u32 diag = 0, left = 0;
        uint8_t c = a[i];
        for (size_t j = 0; j < n; j++) {
            u32 up = row[j], best = up > left ? up : left;
            left = c == b[j] ? diag + 1 : best;
            diag = up;
            row[j] = left;
        }
    }
    return row[n - 1];
}

// ---- bfs ----
constexpr size_t DEG = 8;
static u64 bfs_naive(const Input &in) {
    size_t n = in.n;
    std::vector<Keys> adj(n);
    Rng rng{5};
    for (size_t e = 0; e < n * DEG; e++) { u32 u = rng.next() % n, v = rng.next() % n; adj[u].push_back(v); }
    Keys dist(n, NIL), q{0};
    dist[0] = 0;
    for (size_t head = 0; head < q.size(); head++) {
        u32 u = q[head];
        for (u32 v : adj[u]) if (dist[v] == NIL) { dist[v] = dist[u] + 1; q.push_back(v); }
    }
    return hash_all(dist);
}
static u64 bfs_opt(const Input &in) { // edges packed into one array, grouped by source
    size_t n = in.n, m = n * DEG, head = 0, tail = 1;
    Keys us(m), vs(m), to(m), off(n + 2), dist(n, NIL), q(n);
    Rng rng{5};
    for (size_t e = 0; e < m; e++) { us[e] = rng.next() % n; vs[e] = rng.next() % n; off[us[e] + 2]++; }
    for (size_t i = 2; i < n + 2; i++) off[i] += off[i - 1];
    for (size_t e = 0; e < m; e++) to[off[us[e] + 1]++] = vs[e];
    dist[0] = 0;
    while (head < tail) {
        u32 u = q[head++], d = dist[u] + 1;
        for (u32 i = off[u]; i < off[u + 1]; i++) {
            u32 v = to[i];
            if (dist[v] == NIL) { dist[v] = d; q[tail++] = v; }
        }
    }
    return hash_all(dist);
}
