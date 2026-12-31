// C++ port of c/bench.c. Usage: bench <workload> <naive|opt> <input> <reps>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>
#include <string>
#include <string_view>
#include <vector>

using u64 = uint64_t;
struct Input { std::string data; size_t n = 0; };

static u64 mix(u64 h, u64 x) { h = (h ^ x) * 0x100000001b3ULL; return h ^ (h >> 32); }
static u64 bits(double x) { u64 u; std::memcpy(&u, &x, 8); return u; }
static u64 fnv(std::string_view s) {
    u64 h = 0xcbf29ce484222325ULL;
    for (unsigned char c : s) h = (h ^ c) * 0x100000001b3ULL;
    return h;
}
static bool is_space(char c) { return c == ' ' || c == '\n'; }
static bool is_digit(char c) { return c >= '0' && c <= '9'; }
static bool is_alpha(char c) { return c >= 'a' && c <= 'z'; }

// ---- matmul ----
static double elem_a(size_t i, size_t j) { return double((i * 31 + j * 17) % 97) / 97.0; }
static double elem_b(size_t i, size_t j) { return double((i * 13 + j * 29) % 89) / 89.0; }

static u64 matmul_naive(const Input &in) {
    size_t n = in.n;
    std::vector<std::vector<double>> a(n, std::vector<double>(n)), b = a, c = a;
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++) { a[i][j] = elem_a(i, j); b[i][j] = elem_b(i, j); }
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++) {
            double s = 0;
            for (size_t k = 0; k < n; k++) s += a[i][k] * b[k][j];
            c[i][j] = s;
        }
    u64 h = 0;
    for (auto &row : c) for (double x : row) h = mix(h, bits(x));
    return h;
}
static u64 matmul_opt(const Input &in) {
    constexpr size_t BK = 64, BJ = 256;
    size_t n = in.n;
    std::vector<double> a(n * n), b(n * n), c(n * n);
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++) { a[i * n + j] = elem_a(i, j); b[i * n + j] = elem_b(i, j); }
    for (size_t kk = 0; kk < n; kk += BK)
        for (size_t jj = 0; jj < n; jj += BJ) {
            size_t ke = std::min(kk + BK, n), w = std::min(jj + BJ, n) - jj;
            for (size_t i = 0; i < n; i++) {
                double *__restrict cr = &c[i * n + jj];
                for (size_t k = kk; k < ke; k++) {
                    double f = a[i * n + k];
                    const double *__restrict br = &b[k * n + jj];
                    for (size_t j = 0; j < w; j++) cr[j] += f * br[j];
                }
            }
        }
    u64 h = 0;
    for (double x : c) h = mix(h, bits(x));
    return h;
}

// ---- wordcount ----
static u64 wordcount_naive(const Input &in) {
    const std::string &t = in.data;
    std::vector<std::string> ws;
    for (size_t i = 0; i < t.size();) {
        while (i < t.size() && is_space(t[i])) i++;
        size_t s = i;
        while (i < t.size() && !is_space(t[i])) i++;
        if (i > s) ws.push_back(t.substr(s, i - s));
    }
    std::sort(ws.begin(), ws.end());
    u64 sum = 0, uniq = 0;
    for (size_t a = 0; a < ws.size();) {
        size_t b = a + 1;
        while (b < ws.size() && ws[a] == ws[b]) b++;
        sum += mix(fnv(ws[a]), b - a);
        uniq++;
        a = b;
    }
    return sum ^ uniq;
}
struct Slot { u64 hash, off, len, count; };
static u64 wordcount_opt(const Input &in) {
    constexpr size_t SLOTS = 1u << 17;
    const auto *t = reinterpret_cast<const uint8_t *>(in.data.data());
    size_t len = in.data.size(), i = 0;
    std::vector<Slot> tab(SLOTS);
    u64 uniq = 0;
    while (i < len) {
        if (is_space(char(t[i]))) { i++; continue; }
        size_t s = i;
        u64 h = 0xcbf29ce484222325ULL;
        while (i < len && !is_space(char(t[i]))) h = (h ^ t[i++]) * 0x100000001b3ULL;
        size_t w = i - s, at = (h ^ (h >> 32)) & (SLOTS - 1);
        for (;;) {
            Slot &e = tab[at];
            if (e.count == 0) {
                if (++uniq > SLOTS / 4 * 3) { std::fputs("table full\n", stderr); std::exit(1); }
                e = {h, s, w, 1};
                break;
            }
            if (e.hash == h && e.len == w && std::memcmp(t + e.off, t + s, w) == 0) { e.count++; break; }
            at = (at + 1) & (SLOTS - 1);
        }
    }
    u64 sum = 0;
    for (auto &e : tab) if (e.count) sum += mix(e.hash, e.count);
    return sum ^ uniq;
}

// ---- json ----
struct Stats {
    u64 ints = 0, strs = 0, str_sum = 0, objs = 0, arrs = 0, lits = 0;
    u64 hash() const { return mix(mix(mix(mix(mix(mix(0, ints), strs), str_sum), objs), arrs), lits); }
};
struct Tok { char kind; std::string text; };
static u64 json_naive(const Input &in) {
    const std::string &t = in.data;
    std::vector<Tok> ts;
    for (size_t i = 0; i < t.size();) {
        char c = t[i];
        size_t s = i;
        if (c == '"') {
            s = ++i;
            while (t[i] != '"') i += t[i] == '\\' ? 2 : 1;
            ts.push_back({'s', t.substr(s, i - s)});
            i++;
        } else if (c == '-' || is_digit(c)) {
            i++;
            while (i < t.size() && is_digit(t[i])) i++;
            ts.push_back({'n', t.substr(s, i - s)});
        } else if (is_alpha(c)) {
            while (i < t.size() && is_alpha(t[i])) i++;
            ts.push_back({'l', t.substr(s, i - s)});
        } else {
            i++;
            if (c == '{' || c == '[') ts.push_back({c, ""});
        }
    }
    Stats st;
    for (auto &x : ts) {
        switch (x.kind) {
        case 's': st.strs++; st.str_sum += x.text.size() + (x.text.empty() ? 0 : uint8_t(x.text[0])); break;
        case 'n': st.ints += u64(std::stoll(x.text)); break;
        case 'l': st.lits++; break;
        case '{': st.objs++; break;
        default: st.arrs++;
        }
    }
    return st.hash();
}
static u64 json_opt(const Input &in) {
    const auto *t = reinterpret_cast<const uint8_t *>(in.data.data());
    size_t len = in.data.size(), i = 0;
    Stats st;
    while (i < len) {
        uint8_t c = t[i++];
        if (c == '"') {
            size_t s = i;
            while (t[i] != '"') i += t[i] == '\\' ? 2 : 1;
            st.strs++;
            st.str_sum += i - s + (i > s ? t[s] : 0);
            i++;
        } else if (c == '-' || (c >= '0' && c <= '9')) {
            u64 v = c == '-' ? 0 : c - '0';
            while (i < len && t[i] >= '0' && t[i] <= '9') v = v * 10 + (t[i++] - '0');
            st.ints += c == '-' ? 0 - v : v;
        } else if (c >= 'a' && c <= 'z') {
            while (i < len && t[i] >= 'a' && t[i] <= 'z') i++;
            st.lits++;
        } else if (c == '{') st.objs++;
        else if (c == '[') st.arrs++;
    }
    return st.hash();
}

// ---- nbody ----
constexpr int STEPS = 4;
constexpr double DT = 0.01, EPS = 0.01;
struct Vec3 { double x = 0, y = 0, z = 0; };
struct Body { Vec3 p, v; double m; };
static double init(size_t i, size_t k) { return double((i * k) % 1009) / 1009.0; }

static u64 nbody_naive(const Input &in) {
    size_t n = in.n;
    std::vector<Body> b;
    for (size_t i = 0; i < n; i++) b.push_back({{init(i, 7), init(i, 11), init(i, 13)}, {}, init(i, 17) + 0.5});
    std::vector<Vec3> acc(n);
    for (int s = 0; s < STEPS; s++) {
        for (size_t i = 0; i < n; i++) {
            Vec3 a;
            for (size_t j = 0; j < n; j++) {
                double dx = b[j].p.x - b[i].p.x, dy = b[j].p.y - b[i].p.y, dz = b[j].p.z - b[i].p.z;
                double d2 = dx * dx + dy * dy + dz * dz + EPS;
                double f = b[j].m / (d2 * std::sqrt(d2));
                a.x += dx * f; a.y += dy * f; a.z += dz * f;
            }
            acc[i] = a;
        }
        for (size_t i = 0; i < n; i++) {
            Body &q = b[i];
            q.v.x += acc[i].x * DT; q.v.y += acc[i].y * DT; q.v.z += acc[i].z * DT;
            q.p.x += q.v.x * DT; q.p.y += q.v.y * DT; q.p.z += q.v.z * DT;
        }
    }
    u64 h = 0;
    for (auto &q : b) h = mix(mix(mix(h, bits(q.p.x)), bits(q.p.y)), bits(q.p.z));
    return h;
}
static void pull(size_t n, double px, double py, double pz, double m,
                 const double *__restrict x, const double *__restrict y, const double *__restrict z,
                 double *__restrict ax, double *__restrict ay, double *__restrict az) {
    for (size_t j = 0; j < n; j++) {
        double dx = px - x[j], dy = py - y[j], dz = pz - z[j];
        double d2 = dx * dx + dy * dy + dz * dz + EPS;
        double f = m / (d2 * std::sqrt(d2));
        ax[j] += dx * f; ay[j] += dy * f; az[j] += dz * f;
    }
}
static void step(size_t n, double *__restrict p, double *__restrict v, const double *__restrict a) {
    for (size_t i = 0; i < n; i++) { v[i] += a[i] * DT; p[i] += v[i] * DT; }
}
static u64 nbody_opt(const Input &in) {
    size_t n = in.n;
    using V = std::vector<double>;
    // Each buffer starts at its own offset: with equal page offsets, some heap layouts make
    // a whole process run 3.6x slower (see README).
    constexpr size_t PAD = 17;
    V xb(n + PAD), yb(n + 2 * PAD), zb(n + 3 * PAD), axb(n + 4 * PAD), ayb(n + 5 * PAD), azb(n + 6 * PAD);
    V m(n), vx(n), vy(n), vz(n);
    double *x = &xb[PAD], *y = &yb[2 * PAD], *z = &zb[3 * PAD];
    double *ax = &axb[4 * PAD], *ay = &ayb[5 * PAD], *az = &azb[6 * PAD];
    for (size_t i = 0; i < n; i++) {
        x[i] = init(i, 7); y[i] = init(i, 11); z[i] = init(i, 13); m[i] = init(i, 17) + 0.5;
    }
    for (int s = 0; s < STEPS; s++) {
        for (double *a : {ax, ay, az}) std::fill(a, a + n, 0.0);
        for (size_t i = 0; i < n; i++)
            pull(n, x[i], y[i], z[i], m[i], x, y, z, ax, ay, az);
        step(n, x, vx.data(), ax);
        step(n, y, vy.data(), ay);
        step(n, z, vz.data(), az);
    }
    u64 h = 0;
    for (size_t i = 0; i < n; i++) h = mix(mix(mix(h, bits(x[i])), bits(y[i])), bits(z[i]));
    return h;
}

#include "extra.hpp"

// ---- driver ----
int main(int argc, char **argv) {
    struct Kernel { std::string_view name; u64 (*naive)(const Input &), (*opt)(const Input &); bool file; };
    static const Kernel ks[] = {{"matmul", matmul_naive, matmul_opt, false},
                                {"wordcount", wordcount_naive, wordcount_opt, true},
                                {"json", json_naive, json_opt, true},
                                {"nbody", nbody_naive, nbody_opt, false},
        {"nqueen", nqueen_naive, nqueen_opt, false},
        {"bintree", bintree_naive, bintree_opt, false},
        {"kmer", kmer_naive, kmer_opt, false},
        {"sieve", sieve_naive, sieve_opt, false},
        {"sort", sort_naive, sort_opt, false},
        {"lcs", lcs_naive, lcs_opt, false},
        {"bfs", bfs_naive, bfs_opt, false}};
    if (argc != 5) { std::fputs("usage: bench <workload> <naive|opt> <input> <reps>\n", stderr); return 2; }
    for (auto &k : ks) {
        if (k.name != argv[1]) continue;
        auto fn = std::string_view(argv[2]) == "opt" ? k.opt : k.naive;
        Input in;
        if (k.file) {
            std::ifstream f(argv[3], std::ios::binary);
            if (!f) { std::perror(argv[3]); return 1; }
            in.data.assign(std::istreambuf_iterator<char>(f), {});
        } else in.n = std::stoull(argv[3]);
        u64 out = fn(in); // warm-up
        for (int r = std::stoi(argv[4]); r > 0; r--) {
            auto t0 = std::chrono::steady_clock::now();
            u64 o = fn(in);
            auto dt = std::chrono::steady_clock::now() - t0;
            std::printf("ns=%lld\n", (long long)std::chrono::nanoseconds(dt).count());
            if (o != out) { std::fputs("unstable output\n", stderr); return 1; }
        }
        std::printf("out=%016llx\n", (unsigned long long)out);
        return 0;
    }
    std::fputs("unknown workload\n", stderr);
    return 2;
}
